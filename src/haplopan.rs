use crate::util;
use anyhow::Result;
use bio::io::fasta::Reader as FastaReader;
use flate2::read::GzDecoder;
use log::{info, warn};
use rayon::prelude::*;
use rust_htslib::bam::record::{Aux, Cigar, Record};
use rust_htslib::bam::Read as BamRead;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader, Write};
use std::path::{Path, PathBuf};
use std::process::Command;

/// BAM aux tags carried from the input BAM through realignment (methylation + phasing).
const CARRIED_TAGS: [&[u8; 2]; 4] = [b"MM", b"ML", b"HP", b"PS"];

fn encode_base(c: u8) -> Option<u64> {
    match c.to_ascii_uppercase() {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

// Rolling canonical k-mer counts using 2-bit encoding (k ≤ 32).
// canonical = min(forward, reverse_complement) to collapse strand ambiguity.
// Non-ACGT bases reset the rolling window.
pub fn count_kmer_rolling(sequence: &[u8], rollingkmer_list: &[usize]) -> HashMap<u64, i32> {
    let mut counts: HashMap<u64, i32> = HashMap::new();
    for &k in rollingkmer_list {
        assert!(k <= 32, "k={} exceeds maximum supported k of 32", k);
        let mask: u64 = if k == 32 {
            u64::MAX
        } else {
            (1u64 << (2 * k)) - 1
        };
        let rc_shift = 2 * (k - 1);
        let mut fwd: u64 = 0;
        let mut rev: u64 = 0;
        let mut valid: usize = 0;
        for &base in sequence {
            if let Some(b) = encode_base(base) {
                fwd = ((fwd << 2) | b) & mask;
                rev = (rev >> 2) | ((b ^ 3) << rc_shift);
                valid += 1;
            } else {
                fwd = 0;
                rev = 0;
                valid = 0;
            }
            if valid >= k {
                *counts.entry(fwd.min(rev)).or_insert(0) += 1;
            }
        }
    }
    counts
}

/// True when the file name ends in `.gz` (string suffix, not a path component).
pub fn is_gzip_path(path: &Path) -> bool {
    path.to_string_lossy().ends_with(".gz")
}

/// Panel alleles: per-allele canonical k-mer counts and raw sequences.
pub struct Pangenome {
    pub kmers: HashMap<String, HashMap<u64, i32>>,
    pub sequences: HashMap<String, Vec<u8>>,
}

pub fn load_pangenome(pangenome_path: &Path, rollingkmer_list: &[usize]) -> Result<Pangenome> {
    info!("Open Pangenome File: {}", pangenome_path.display());
    let file = File::open(pangenome_path)?;
    let reader: Box<dyn BufRead> = if is_gzip_path(pangenome_path) {
        Box::new(BufReader::new(GzDecoder::new(file)))
    } else {
        Box::new(BufReader::new(file))
    };

    let records = FastaReader::new(reader)
        .records()
        .collect::<std::result::Result<Vec<_>, _>>()?;

    let results: Vec<_> = records
        .par_iter()
        .map(|record| {
            let kmer_count = count_kmer_rolling(record.seq(), rollingkmer_list);
            (record.id().to_string(), record.seq().to_vec(), kmer_count)
        })
        .collect();

    let mut kmers = HashMap::new();
    let mut sequences = HashMap::new();
    for (seq_id, seq, kmer_count) in results {
        sequences.insert(seq_id.clone(), seq);
        kmers.insert(seq_id, kmer_count);
    }

    info!("Pangenome Extraction Completed: {} alleles", kmers.len());
    Ok(Pangenome { kmers, sequences })
}

/// One read exported for realignment: sequence/qualities in the original sequencing
/// orientation (so MM/ML stay valid) plus the carried aux tags in SAM text form.
#[derive(Debug, Clone)]
pub struct ReadEntry {
    pub seq: Vec<u8>,
    pub qual: Vec<u8>,
    pub tags: Vec<String>,
    pub is_primary: bool,
}

fn join_array<T: ToString>(values: impl Iterator<Item = T>) -> String {
    values.map(|v| v.to_string()).collect::<Vec<_>>().join(",")
}

fn format_aux(tag: &[u8], aux: &Aux) -> Option<String> {
    let t = String::from_utf8_lossy(tag);
    let body = match aux {
        Aux::Char(c) => format!("A:{}", *c as char),
        Aux::I8(v) => format!("i:{v}"),
        Aux::U8(v) => format!("i:{v}"),
        Aux::I16(v) => format!("i:{v}"),
        Aux::U16(v) => format!("i:{v}"),
        Aux::I32(v) => format!("i:{v}"),
        Aux::U32(v) => format!("i:{v}"),
        Aux::Float(v) => format!("f:{v}"),
        Aux::Double(v) => format!("f:{v}"),
        Aux::String(s) => format!("Z:{s}"),
        Aux::HexByteArray(s) => format!("H:{s}"),
        Aux::ArrayI8(a) => format!("B:c,{}", join_array(a.iter())),
        Aux::ArrayU8(a) => format!("B:C,{}", join_array(a.iter())),
        Aux::ArrayI16(a) => format!("B:s,{}", join_array(a.iter())),
        Aux::ArrayU16(a) => format!("B:S,{}", join_array(a.iter())),
        Aux::ArrayI32(a) => format!("B:i,{}", join_array(a.iter())),
        Aux::ArrayU32(a) => format!("B:I,{}", join_array(a.iter())),
        Aux::ArrayFloat(a) => format!("B:f,{}", join_array(a.iter())),
    };
    Some(format!("{t}:{body}"))
}

fn reverse_complement(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|b| match b.to_ascii_uppercase() {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            _ => b'N',
        })
        .collect()
}

/// Build a realignment entry from a BAM record. Secondary records, records without a
/// stored sequence and hard-clipped records are rejected: their SEQ is not the full read,
/// so MM/ML offsets would not line up.
pub fn read_entry_from_record(record: &Record) -> Option<ReadEntry> {
    if record.is_secondary() || record.seq_len() == 0 {
        return None;
    }
    if record
        .cigar()
        .iter()
        .any(|c| matches!(c, Cigar::HardClip(_)))
    {
        return None;
    }
    let mut seq = record.seq().as_bytes();
    let mut qual = record.qual().to_vec();
    if record.is_reverse() {
        seq = reverse_complement(&seq);
        qual.reverse();
    }
    let tags = CARRIED_TAGS
        .iter()
        .filter_map(|tag| {
            record
                .aux(&tag[..])
                .ok()
                .and_then(|aux| format_aux(&tag[..], &aux))
        })
        .collect();
    Some(ReadEntry {
        seq,
        qual,
        tags,
        is_primary: !record.is_supplementary(),
    })
}

/// FASTQ record whose header comment holds SAM tags, for `minimap2 -y`.
pub fn format_fastq_entry(read_id: &str, entry: &ReadEntry) -> String {
    let mut header = format!("@{read_id}");
    for tag in &entry.tags {
        header.push('\t');
        header.push_str(tag);
    }
    let qual: String = entry
        .qual
        .iter()
        .map(|&q| (q.min(93) + 33) as char)
        .collect();
    format!(
        "{header}\n{}\n+\n{qual}\n",
        String::from_utf8_lossy(&entry.seq)
    )
}

// Order by template and mate so minimap2 sees interleaved pairs in short-read mode.
type ReadKey = (String, u16);

/// Collect the reads overlapping `locus` (one entry per read, primary preferred) and
/// the sample's counts for k-mers that occur in the panel.
#[allow(clippy::type_complexity)]
pub fn count_kmer_from_read(
    pangenome_kmer_dict: &HashMap<String, HashMap<u64, i32>>,
    read_path: &Path,
    locus: &str,
    rollingkmer_list: &[usize],
) -> Result<(HashMap<u64, i32>, BTreeMap<ReadKey, ReadEntry>)> {
    let read_path_str = read_path.display().to_string();
    if !read_path_str.ends_with(".bam") {
        return Err(anyhow::anyhow!(
            "Unsupported read file format (only BAM is supported): {}",
            read_path_str
        ));
    }
    let pangenome_kmer_set: HashSet<u64> = pangenome_kmer_dict
        .values()
        .flat_map(|kd| kd.keys().copied())
        .collect();
    info!("Pangenome K-mer Set: {:?}", pangenome_kmer_set.len());

    let (chromosome, start, end) = util::split_locus(locus.to_string());
    let mut bam = util::open_bam_file(&read_path_str)?;
    let tid = bam
        .header()
        .tid(chromosome.as_bytes())
        .ok_or_else(|| anyhow::anyhow!("Chromosome {} not found in BAM header", chromosome))?;
    bam.fetch((tid, start as i64, end as i64))?;

    let mut entries: HashMap<ReadKey, ReadEntry> = HashMap::new();
    let mut skipped = 0usize;
    for read in bam.records() {
        let record = read?;
        let Some(entry) = read_entry_from_record(&record) else {
            skipped += 1;
            continue;
        };
        let read_id = String::from_utf8_lossy(record.qname()).into_owned();
        let read_id = (read_id, record.flags() & 0xc0); // SAM READ1 and READ2 bits
        let replace = match entries.get(&read_id) {
            None => true,
            Some(existing) => !existing.is_primary && entry.is_primary,
        };
        if replace {
            entries.insert(read_id, entry);
        }
    }
    if skipped > 0 {
        info!("Skipped {skipped} secondary/hard-clipped/empty records");
    }

    let per_read: Vec<(ReadKey, ReadEntry, HashMap<u64, i32>)> = entries
        .into_par_iter()
        .map(|(id, entry)| {
            let mut kmers = count_kmer_rolling(&entry.seq, rollingkmer_list);
            kmers.retain(|k, _| pangenome_kmer_set.contains(k));
            (id, entry, kmers)
        })
        .collect();

    let mut read_kmer_dict: HashMap<u64, i32> = HashMap::new();
    let mut read_seq_dict = BTreeMap::new();
    for (id, entry, kmers) in per_read {
        if kmers.is_empty() {
            continue;
        }
        for (k, c) in kmers {
            *read_kmer_dict.entry(k).or_insert(0) += c;
        }
        read_seq_dict.insert(id, entry);
    }
    Ok((read_kmer_dict, read_seq_dict))
}

/// Result of choosing `ploidy` panel alleles for the sample.
#[derive(Debug, Clone)]
pub struct Selection {
    /// Chosen alleles, one per copy (an allele repeats when homozygous).
    pub haplotypes: Vec<String>,
    /// Residual ‖remaining‖² / ‖sample‖² after subtracting the chosen alleles.
    pub distance: f64,
    /// Sample k-mer count that corresponds to one allele copy.
    pub copy_depth: f64,
    /// True when `copy_depth` came from shared single-copy k-mers (else panel-mean fallback).
    pub depth_from_shared_kmers: bool,
}

fn median(values: &mut [f64]) -> Option<f64> {
    if values.is_empty() {
        return None;
    }
    values.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let mid = values.len() / 2;
    Some(if values.len().is_multiple_of(2) {
        (values[mid - 1] + values[mid]) / 2.0
    } else {
        values[mid]
    })
}

/// Per-copy k-mer depth: median sample count over k-mers present exactly once in every
/// panel allele (so the sample carries `ploidy` copies of each), divided by `ploidy`.
/// Robust to repeat/paralog k-mers and independent of how long the panel alleles are.
pub fn estimate_copy_depth(
    sample: &HashMap<u64, i32>,
    panel: &HashMap<String, HashMap<u64, i32>>,
    ploidy: usize,
) -> Option<f64> {
    if ploidy == 0 {
        return None;
    }
    let smallest = panel.values().min_by_key(|kd| kd.len())?;
    let mut counts: Vec<f64> = smallest
        .iter()
        .filter(|(k, &c)| c == 1 && panel.values().all(|kd| kd.get(k) == Some(&1)))
        .map(|(k, _)| *sample.get(k).unwrap_or(&0) as f64)
        .collect();
    let m = median(&mut counts)?;
    (m > 0.0).then(|| m / ploidy as f64)
}

/// Greedy dosage-aware selection of `ploidy` alleles. Scores every allele against the
/// union of sample and allele k-mers, so sequence an allele has but the reads lack is
/// penalised (needed to call homozygous deletions).
pub fn select_haplotypes(
    sample: &HashMap<u64, i32>,
    panel: &HashMap<String, HashMap<u64, i32>>,
    ploidy: usize,
) -> Selection {
    let mut names: Vec<&String> = panel.keys().collect();
    names.sort();

    let (copy_depth, depth_from_shared_kmers) = match estimate_copy_depth(sample, panel, ploidy) {
        Some(d) => (d, true),
        None => {
            let sample_total: f64 = sample.values().map(|&c| c as f64).sum();
            let mean_hap_total: f64 = if panel.is_empty() {
                0.0
            } else {
                panel
                    .values()
                    .map(|kd| kd.values().map(|&c| c as f64).sum::<f64>())
                    .sum::<f64>()
                    / panel.len() as f64
            };
            let d = if mean_hap_total == 0.0 || ploidy == 0 || sample_total == 0.0 {
                1.0
            } else {
                sample_total / (ploidy as f64 * mean_hap_total)
            };
            (d, false)
        }
    };

    let mut remaining: HashMap<u64, f64> = sample
        .iter()
        .map(|(&k, &c)| (k, c as f64 / copy_depth))
        .collect();
    let s_norm_sq: f64 = remaining.values().map(|v| v * v).sum();
    let mut rem_sq = s_norm_sq;

    let mut haplotypes = Vec::with_capacity(ploidy);
    for _ in 0..ploidy {
        // ‖r − h‖² = ‖r‖² + Σ_{k∈h} (h_k² − 2 r_k h_k): only the allele's own k-mers vary.
        let best = names
            .par_iter()
            .map(|name| {
                let delta: f64 = panel[*name]
                    .iter()
                    .map(|(k, &h)| {
                        let h = h as f64;
                        h * h - 2.0 * remaining.get(k).copied().unwrap_or(0.0) * h
                    })
                    .sum();
                (*name, rem_sq + delta)
            })
            .collect::<Vec<_>>()
            .into_iter()
            .min_by(|a, b| a.1.partial_cmp(&b.1).unwrap_or(std::cmp::Ordering::Equal));
        let Some((best, _)) = best else { break };
        for (k, &h) in panel[best].iter() {
            let r = remaining.entry(*k).or_insert(0.0);
            let new = *r - h as f64;
            rem_sq += new * new - *r * *r;
            *r = new;
        }
        haplotypes.push(best.clone());
    }

    let distance = if s_norm_sq == 0.0 {
        0.0
    } else {
        rem_sq.max(0.0) / s_norm_sq
    };
    Selection {
        haplotypes,
        distance,
        copy_depth,
        depth_from_shared_kmers,
    }
}

/// K-mers that distinguish each selected allele from the other selected alleles, and how
/// many of them appear in the reads. A selected allele whose specific k-mers are unseen
/// (e.g. a deletion junction) was chosen on dosage alone; its breakpoint is unconfirmed.
#[derive(Debug, Clone)]
pub struct AlleleSupport {
    pub allele: String,
    pub specific_kmers: usize,
    pub observed_kmers: usize,
}

pub fn allele_specific_support(
    selected: &[String],
    panel: &HashMap<String, HashMap<u64, i32>>,
    sample: &HashMap<u64, i32>,
) -> Vec<AlleleSupport> {
    let mut unique: Vec<&String> = Vec::new();
    for s in selected {
        if !unique.contains(&s) {
            unique.push(s);
        }
    }
    if unique.len() < 2 {
        return Vec::new();
    }
    unique
        .iter()
        .map(|allele| {
            let others: Vec<&HashMap<u64, i32>> = unique
                .iter()
                .filter(|o| *o != allele)
                .map(|o| &panel[*o])
                .collect();
            let specific: Vec<&u64> = panel[*allele]
                .keys()
                .filter(|k| others.iter().all(|o| !o.contains_key(*k)))
                .collect();
            AlleleSupport {
                allele: (*allele).clone(),
                specific_kmers: specific.len(),
                observed_kmers: specific
                    .iter()
                    .filter(|k| sample.get(**k).copied().unwrap_or(0) > 0)
                    .count(),
            }
        })
        .collect()
}

/// minimap2 preset for read realignment against the selected alleles.
pub fn minimap2_preset(data_technology: &str) -> Result<&'static str> {
    match data_technology {
        "hifi" => Ok("map-hifi"),
        "nanopore" => Ok("map-ont"),
        "sr" => Ok("sr"),
        other => Err(anyhow::anyhow!(
            "Unsupported data technology '{other}' (expected hifi, nanopore or sr)"
        )),
    }
}

fn run_cmd(mut cmd: Command) -> Result<()> {
    let prog = cmd.get_program().to_string_lossy().into_owned();
    let out = cmd.output()?;
    if !out.status.success() {
        return Err(anyhow::anyhow!(
            "{} failed (exit {}): {}",
            prog,
            out.status,
            String::from_utf8_lossy(&out.stderr).trim()
        ));
    }
    Ok(())
}

// Align `fastq_path` reads against `ref_fa`, producing `{stem}.sorted.bam` + `.bai`.
// `-y` copies the FASTQ header tags (MM/ML/HP/PS) into the alignments.
fn align_and_sort(ref_fa: &Path, fastq_path: &Path, out_stem: &Path, preset: &str) -> Result<()> {
    let sam_path = out_stem.with_extension("sam");
    let unsorted_bam = out_stem.with_extension("bam");
    let sorted_bam = PathBuf::from(format!("{}.sorted.bam", out_stem.display()));
    let threads = rayon::current_num_threads().max(1).to_string();

    let mut minimap2 = Command::new("minimap2");
    minimap2
        .args(["-a", "-x", preset, "-y", "--cs", "-t", &threads])
        .arg(ref_fa)
        .arg(fastq_path)
        .args(["-o", sam_path.to_str().unwrap()]);
    run_cmd(minimap2)?;

    let mut view = Command::new("samtools");
    view.args(["view", "-b"])
        .arg(&sam_path)
        .args(["-o"])
        .arg(&unsorted_bam);
    run_cmd(view)?;

    let mut sort = Command::new("samtools");
    sort.arg("sort")
        .arg(&unsorted_bam)
        .args(["-o"])
        .arg(&sorted_bam);
    run_cmd(sort)?;

    let mut index = Command::new("samtools");
    index.arg("index").arg(&sorted_bam);
    run_cmd(index)?;

    std::fs::remove_file(&sam_path).ok();
    std::fs::remove_file(&unsorted_bam).ok();
    Ok(())
}

fn write_summary(
    path: &Path,
    selection: &Selection,
    support: &[AlleleSupport],
    n_reads: usize,
) -> Result<()> {
    let mut f = std::io::BufWriter::new(File::create(path)?);
    writeln!(f, "#copy_depth\t{:.4}", selection.copy_depth)?;
    writeln!(
        f,
        "#copy_depth_source\t{}",
        if selection.depth_from_shared_kmers {
            "shared_single_copy_kmers"
        } else {
            "panel_mean_fallback"
        }
    )?;
    writeln!(f, "#distance\t{:.6}", selection.distance)?;
    writeln!(f, "#locus_reads\t{n_reads}")?;
    writeln!(f, "allele\tcopies\tspecific_kmers\tobserved_specific_kmers")?;
    let mut seen = Vec::new();
    for h in &selection.haplotypes {
        if seen.contains(&h) {
            continue;
        }
        seen.push(h);
        let copies = selection.haplotypes.iter().filter(|x| *x == h).count();
        let (spec, obs) = support
            .iter()
            .find(|s| &s.allele == h)
            .map(|s| (s.specific_kmers.to_string(), s.observed_kmers.to_string()))
            .unwrap_or_else(|| ("NA".into(), "NA".into()));
        writeln!(f, "{h}\t{copies}\t{spec}\t{obs}")?;
    }
    Ok(())
}

#[allow(clippy::too_many_arguments)]
pub fn start(
    read_path: &Path,
    pangenome_path: &Path,
    locus: &str,
    rollingkmer_list: &[usize],
    output_prefix: &str,
    data_technology: &str,
    sample_id: &str,
    ploidy: usize,
) -> Result<Selection> {
    let preset = minimap2_preset(data_technology)?;
    info!("Loading Pangenome File: {}", pangenome_path.display());
    let pangenome = load_pangenome(pangenome_path, rollingkmer_list)?;
    info!("Counting K-mers from Read File: {}", read_path.display());
    let (read_kmer_dict, read_seq_dict) =
        count_kmer_from_read(&pangenome.kmers, read_path, locus, rollingkmer_list)?;
    info!(
        "K-mer Counting Completed: {} panel k-mers seen in {} reads",
        read_kmer_dict.len(),
        read_seq_dict.len()
    );

    anyhow::ensure!(
        !read_kmer_dict.is_empty(),
        "No informative panel k-mers at {locus}"
    );
    info!("Calculating Best Haplotypes for {sample_id}");
    let selection = select_haplotypes(&read_kmer_dict, &pangenome.kmers, ploidy);
    info!(
        "Selected haplotypes: {:?}, distance: {:.4}, copy depth: {:.2} ({})",
        selection.haplotypes,
        selection.distance,
        selection.copy_depth,
        if selection.depth_from_shared_kmers {
            "shared single-copy k-mers"
        } else {
            "panel-mean fallback: no k-mer is single-copy in every allele"
        }
    );
    if !selection.depth_from_shared_kmers {
        warn!("Copy depth fell back to the panel mean; dosage-based calls are less reliable");
    }

    let support = allele_specific_support(&selection.haplotypes, &pangenome.kmers, &read_kmer_dict);
    for s in &support {
        info!(
            "Allele {}: {} specific k-mers, {} observed in reads",
            s.allele, s.specific_kmers, s.observed_kmers
        );
        if s.specific_kmers > 0 && (s.observed_kmers as f64) < 0.5 * s.specific_kmers as f64 {
            warn!(
                "Allele {}: only {}/{} of its specific k-mers are in the reads; it was chosen on \
                 dosage, and its breakpoint/allele-specific sequence is not supported",
                s.allele, s.observed_kmers, s.specific_kmers
            );
        }
    }
    let summary_path = PathBuf::from(format!("{}.haplopan.tsv", output_prefix));
    write_summary(&summary_path, &selection, &support, read_seq_dict.len())?;

    let mut final_sequences_dict = HashMap::new();
    for h in &selection.haplotypes {
        if let Some(seq) = pangenome.sequences.get(h) {
            final_sequences_dict.insert(h.replace(':', "_"), String::from_utf8_lossy(seq).into());
        }
    }
    info!("Writing Best Haplotypes to File");
    let tmp_fasta_path = PathBuf::from(format!("{}.tmp.ref.fasta", output_prefix));
    util::write_fasta(&final_sequences_dict, &tmp_fasta_path)?;

    // Locus reads, in original orientation with MM/ML/HP/PS in the header for `minimap2 -y`.
    let tmp_fastq_path = PathBuf::from(format!("{}.tmp.fastq", output_prefix));
    {
        let mut fq = std::io::BufWriter::new(File::create(&tmp_fastq_path)?);
        for ((read_id, _), entry) in &read_seq_dict {
            fq.write_all(format_fastq_entry(read_id, entry).as_bytes())?;
        }
    }
    info!(
        "Realigning {} locus reads to selected haplotypes (minimap2 -x {preset})",
        read_seq_dict.len()
    );
    let out_stem = PathBuf::from(format!("{}.tmp", output_prefix));
    align_and_sort(&tmp_fasta_path, &tmp_fastq_path, &out_stem, preset)?;
    std::fs::remove_file(&tmp_fastq_path).ok();

    Ok(selection)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn kmers(range: std::ops::Range<u64>, count: i32) -> HashMap<u64, i32> {
        range.map(|k| (k, count)).collect()
    }

    fn panel(entries: Vec<(&str, HashMap<u64, i32>)>) -> HashMap<String, HashMap<u64, i32>> {
        entries
            .into_iter()
            .map(|(n, k)| (n.to_string(), k))
            .collect()
    }

    // REF = k-mers 0..100; DEL = k-mers 0..60 plus one junction k-mer (1000).
    fn ref_del_panel() -> HashMap<String, HashMap<u64, i32>> {
        let mut del = kmers(0..60, 1);
        del.insert(1000, 1);
        panel(vec![("A_REF", kmers(0..100, 1)), ("B_DEL", del)])
    }

    // ── select_haplotypes tests ──────────────────────────────────────────────

    #[test]
    fn test_select_haplotypes_heterozygous() {
        // hap0=[2,0,1,0], hap1=[0,3,0,1], sample = hap0 + hap1
        let p = panel(vec![
            ("hap0", HashMap::from([(0, 2), (2, 1)])),
            ("hap1", HashMap::from([(1, 3), (3, 1)])),
        ]);
        let sample = HashMap::from([(0, 2), (1, 3), (2, 1), (3, 1)]);
        let sel = select_haplotypes(&sample, &p, 2);
        assert_eq!(sel.haplotypes.len(), 2);
        assert!(sel.haplotypes.contains(&"hap0".to_string()));
        assert!(sel.haplotypes.contains(&"hap1".to_string()));
        assert!(sel.distance < 0.01, "distance {:.4}", sel.distance);
    }

    #[test]
    fn test_select_haplotypes_homozygous() {
        // sample = 2 * hap0 at 10x per copy
        let p = panel(vec![
            ("hap0", kmers(0..50, 1)),
            ("hap1", kmers(100..150, 1)),
        ]);
        let sample = kmers(0..50, 20);
        let sel = select_haplotypes(&sample, &p, 2);
        assert_eq!(sel.haplotypes, vec!["hap0".to_string(), "hap0".to_string()]);
    }

    #[test]
    fn test_select_haplotypes_haploid() {
        let p = panel(vec![
            ("hap0", kmers(0..50, 1)),
            ("hap1", kmers(100..150, 1)),
        ]);
        let sample = kmers(0..50, 10);
        let sel = select_haplotypes(&sample, &p, 1);
        assert_eq!(sel.haplotypes, vec!["hap0".to_string()]);
    }

    #[test]
    fn test_paralog_inflated_kmers_do_not_create_false_deletion() {
        // Normal diploid sample at 10x per copy, but two REF k-mers are also hit by
        // paralogous reads (10x higher). The old panel-mean normalisation called
        // REF + DEL here; depth from shared single-copy k-mers must give REF + REF.
        let mut sample = kmers(0..100, 20);
        sample.insert(0, 200);
        sample.insert(1, 200);
        let sel = select_haplotypes(&sample, &ref_del_panel(), 2);
        assert_eq!(
            sel.haplotypes,
            vec!["A_REF".to_string(), "A_REF".to_string()]
        );
        assert!(
            (sel.copy_depth - 10.0).abs() < 1e-9,
            "copy depth {}",
            sel.copy_depth
        );
    }

    #[test]
    fn test_heterozygous_deletion_without_junction_reads() {
        // Shared region at 2 copies, deleted region at 1 copy, junction k-mer unseen.
        let mut sample = kmers(0..60, 20);
        sample.extend(kmers(60..100, 10));
        let sel = select_haplotypes(&sample, &ref_del_panel(), 2);
        let mut got = sel.haplotypes.clone();
        got.sort();
        assert_eq!(got, vec!["A_REF".to_string(), "B_DEL".to_string()]);
    }

    #[test]
    fn test_homozygous_deletion_penalises_absent_kmers() {
        // Deleted region absent from the reads: REF must pay for its 40 missing k-mers.
        let sample = kmers(0..60, 20);
        let sel = select_haplotypes(&sample, &ref_del_panel(), 2);
        assert_eq!(
            sel.haplotypes,
            vec!["B_DEL".to_string(), "B_DEL".to_string()]
        );
    }

    #[test]
    fn test_estimate_copy_depth_uses_shared_single_copy_kmers() {
        let mut sample = kmers(0..60, 20);
        sample.extend(kmers(60..100, 10));
        sample.insert(0, 500); // outlier must not move the median
        let d = estimate_copy_depth(&sample, &ref_del_panel(), 2).unwrap();
        assert!((d - 10.0).abs() < 1e-9, "got {d}");
    }

    // ── allele-specific support tests ────────────────────────────────────────

    #[test]
    fn test_allele_specific_support_flags_unseen_junction() {
        let mut sample = kmers(0..60, 20);
        sample.extend(kmers(60..100, 10));
        let selected = vec!["A_REF".to_string(), "B_DEL".to_string()];
        let support = allele_specific_support(&selected, &ref_del_panel(), &sample);
        let by_name: HashMap<_, _> = support
            .iter()
            .map(|s| (s.allele.clone(), (s.specific_kmers, s.observed_kmers)))
            .collect();
        assert_eq!(by_name["A_REF"], (40, 40));
        assert_eq!(by_name["B_DEL"], (1, 0));
    }

    // ── read export / realignment helpers ────────────────────────────────────

    #[test]
    fn test_read_entry_restores_original_orientation_and_tags() {
        use rust_htslib::bam::record::{Aux, AuxArray, Cigar, CigarString, Record};
        let mut rec = Record::new();
        let cigar = CigarString(vec![Cigar::Match(4)]);
        rec.set(b"read1", Some(&cigar), b"AACG", &[10, 20, 30, 40]);
        rec.set_reverse();
        rec.push_aux(b"MM", Aux::String("C+m?,0;")).unwrap();
        let ml: AuxArray<u8> = (&[200u8][..]).into();
        rec.push_aux(b"ML", Aux::ArrayU8(ml)).unwrap();
        rec.push_aux(b"HP", Aux::U8(2)).unwrap();
        rec.push_aux(b"PS", Aux::I32(153960000)).unwrap();
        rec.push_aux(b"NM", Aux::U8(0)).unwrap();

        let entry = read_entry_from_record(&rec).expect("entry");
        assert_eq!(entry.seq, b"CGTT".to_vec());
        assert_eq!(entry.qual, vec![40, 30, 20, 10]);
        assert_eq!(
            entry.tags,
            vec![
                "MM:Z:C+m?,0;".to_string(),
                "ML:B:C,200".to_string(),
                "HP:i:2".to_string(),
                "PS:i:153960000".to_string(),
            ]
        );
        let fq = format_fastq_entry("read1", &entry);
        assert_eq!(
            fq,
            "@read1\tMM:Z:C+m?,0;\tML:B:C,200\tHP:i:2\tPS:i:153960000\nCGTT\n+\nI?5+\n"
        );
    }

    #[test]
    fn test_read_entry_skips_hard_clipped_records() {
        use rust_htslib::bam::record::{Cigar, CigarString, Record};
        let mut rec = Record::new();
        let cigar = CigarString(vec![Cigar::HardClip(5), Cigar::Match(4)]);
        rec.set(b"read2", Some(&cigar), b"AACG", &[10, 20, 30, 40]);
        assert!(read_entry_from_record(&rec).is_none());
    }

    #[test]
    fn test_minimap2_preset_follows_technology() {
        assert_eq!(minimap2_preset("hifi").unwrap(), "map-hifi");
        assert_eq!(minimap2_preset("nanopore").unwrap(), "map-ont");
        assert_eq!(minimap2_preset("sr").unwrap(), "sr");
        assert!(minimap2_preset("illumina-ish").is_err());
    }

    #[test]
    fn test_gzip_path_detection_uses_file_suffix() {
        assert!(is_gzip_path(Path::new("panel.fa.gz")));
        assert!(is_gzip_path(Path::new("/x/y/panel.fasta.gz")));
        assert!(!is_gzip_path(Path::new("panel.fa")));
    }

    #[test]
    fn test_load_pangenome_reads_gzipped_fasta() {
        use flate2::write::GzEncoder;
        use std::io::Write;
        let dir = std::env::temp_dir().join(format!("haplopan_gz_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("panel.fa.gz");
        let mut enc = GzEncoder::new(File::create(&path).unwrap(), flate2::Compression::fast());
        enc.write_all(b">a1 desc\nACGTACGTAC\n>a2\nTTTTTGGGGG\n")
            .unwrap();
        enc.finish().unwrap();
        let pan = load_pangenome(&path, &[5]).unwrap();
        assert_eq!(pan.sequences.len(), 2);
        assert_eq!(pan.sequences["a1"], b"ACGTACGTAC".to_vec());
        assert!(!pan.kmers["a2"].is_empty());
        std::fs::remove_dir_all(&dir).ok();
    }

    // ── count_kmer_rolling tests ─────────────────────────────────────────────

    #[test]
    fn test_count_kmer_rolling_canonical() {
        // "ACG" and its reverse complement "CGT" must map to the same canonical u64 key.
        // fwd("ACG")=6, rev("ACG")=27 → canonical=6
        // fwd("CGT")=27, rev("CGT")=6 → canonical=6
        let counts_acg = count_kmer_rolling(b"ACG", &[3]);
        let counts_cgt = count_kmer_rolling(b"CGT", &[3]);
        assert_eq!(counts_acg.len(), 1);
        assert_eq!(counts_cgt.len(), 1);
        let key_acg = *counts_acg.keys().next().unwrap();
        let key_cgt = *counts_cgt.keys().next().unwrap();
        assert_eq!(key_acg, key_cgt, "ACG and RC CGT must share canonical key");
    }

    #[test]
    fn test_count_kmer_rolling_counts() {
        // "AAAA" with k=2: three overlapping AA 2-mers.
        // AA encodes fwd=0, RC(AA)=TT=0b1111=15 → canonical=min(0,15)=0.
        let counts = count_kmer_rolling(b"AAAA", &[2]);
        assert_eq!(counts.len(), 1);
        let (&key, &count) = counts.iter().next().unwrap();
        assert_eq!(key, 0u64, "canonical of AA should be 0");
        assert_eq!(count, 3, "AAAA has 3 overlapping 2-mers");
    }

    #[test]
    fn test_count_kmer_rolling_n_resets_window() {
        // "ACNGT" with k=2: the N resets the window, so CG is never emitted.
        // "ACGT"  with k=2: AC, CG, GT are all emitted (3 total k-mer instances).
        let counts_n = count_kmer_rolling(b"ACNGT", &[2]);
        let counts_full = count_kmer_rolling(b"ACGT", &[2]);
        let total_n: i32 = counts_n.values().sum();
        let total_full: i32 = counts_full.values().sum();
        assert!(total_n < total_full, "N should reduce k-mer count");
    }
}

#[cfg(test)]
mod regression {
    use super::*;
    use rust_htslib::bam::{self, header::HeaderRecord, record::CigarString};

    #[test]
    fn paired_reads_and_unsupported_calls() -> Result<()> {
        let dir = std::env::temp_dir().join(format!("haplopan_pair_{}", std::process::id()));
        std::fs::create_dir_all(&dir)?;
        let bam = dir.join("reads.bam");
        let panel = dir.join("panel.fa");
        let prefix = dir.join("out");
        let prefix = prefix.to_str().unwrap();
        let mut header = bam::Header::new();
        header.push_record(
            HeaderRecord::new(b"SQ")
                .push_tag(b"SN", "chr1")
                .push_tag(b"LN", 1000),
        );
        {
            let mut writer = bam::Writer::from_path(&bam, &header, bam::Format::Bam)?;
            for (pos, flags, seq) in [(10, 2113, b"CCCC"), (20, 65, b"AAAA"), (30, 129, b"CCCC")] {
                let mut rec = Record::new();
                rec.set(
                    b"pair",
                    Some(&CigarString(vec![Cigar::Match(4)])),
                    seq,
                    &[30; 4],
                );
                rec.set_tid(0);
                rec.set_pos(pos);
                rec.set_flags(flags);
                writer.write(&rec)?;
            }
        }
        bam::index::build(&bam, None, bam::index::Type::Bai, 1)?;
        std::fs::write(&panel, ">a\nAAAA\n>b\nCCCC\n")?;
        let pan = load_pangenome(&panel, &[4])?;
        let (counts, reads) = count_kmer_from_read(&pan.kmers, &bam, "chr1:1-100", &[4])?;
        assert_eq!(reads.len(), 2);
        assert_eq!(counts, count_kmer_rolling(b"AAAANCCCC", &[4]));
        std::fs::write(&panel, ">c\nACGT\n")?;
        for locus in ["chr1:500-600", "chr1:1-100"] {
            let err = start(&bam, &panel, locus, &[4], prefix, "sr", "sample", 2).unwrap_err();
            assert!(err.to_string().contains("No informative"));
            assert!(!dir.join("out.haplopan.tsv").exists());
        }
        std::fs::remove_dir_all(dir)?;
        Ok(())
    }
}
