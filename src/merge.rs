use crate::asm;
use crate::util;
use anyhow::{bail, Context, Result as AnyhowResult};
use bio::io::fasta::Reader as FastaReader;
use log::{info, warn};
use rust_htslib::bcf::{self, record::GenotypeAllele, Read};
use std::collections::{HashMap, HashSet};
use std::fs::{self, File};
use std::io::{BufRead, BufReader, Write};
use std::ops::Deref;
use std::path::{Path, PathBuf};

/// Minimum shared reads required before a boundary is allowed to *flip* the
/// phase. Below this, the previous phase is carried forward rather than flipped
/// on weak/noisy evidence — a major switch-error source on large loci.
const MIN_PHASE_SUPPORT: usize = 2;

#[derive(Debug, Clone)]
// `hap_index` and `read_names` are parsed from the FASTA header but nothing reads them yet.
struct ParsedHaplotype {
    #[allow(dead_code)]
    hap_index: usize,
    chromosome: String,
    ref_start: usize,
    ref_end: usize,
    sequence: String,
    path: Vec<String>,
    #[allow(dead_code)]
    read_names: HashSet<String>,
}

#[derive(Debug, Clone)]
struct Segment {
    // Set from the chunk order but nothing reads it yet.
    #[allow(dead_code)]
    index: usize,
    prefix: String,
    ref_start: usize,
    ref_end: usize,
    haplotypes: HashMap<usize, ParsedHaplotype>,
}

/// One genomic chunk in merge order; `segment` is `None` when assembly was skipped or failed.
#[derive(Debug, Clone)]
struct MergeChunk {
    chrom: String,
    ref_start: usize,
    ref_end: usize,
    segment: Option<Segment>,
}

#[derive(Debug, Clone)]
struct MethylRow {
    chrom: String,
    ref_start: usize,
    ref_end: usize,
    mod_rate: f32,
    asm_start: usize,
    asm_end: usize,
    motif: String,
    coverage: usize,
}

/// Plan overlapping sub-loci the same way as `haplograph haplograph` in `main.rs`.
pub fn plan_locus_chunks(
    chromosome: &str,
    locus_start: usize,
    locus_end: usize,
    maximal_locus_size: usize,
) -> AnyhowResult<Vec<(String, usize, usize)>> {
    let locus_len = locus_end.saturating_sub(locus_start);
    if locus_len == 0 {
        bail!("Empty locus interval");
    }
    if maximal_locus_size == 0 {
        bail!("maximal_locus_size must be greater than 0");
    }
    if locus_len <= maximal_locus_size {
        return Ok(vec![(chromosome.to_string(), locus_start, locus_end)]);
    }
    // Sub-loci abut (no overlap); cross-sub-locus phasing uses reads shared by
    // name between adjacent sub-loci, not a shared reference interval.
    let mut chunks = Vec::new();
    let mut start_pos = locus_start;
    while start_pos < locus_end {
        let end_pos = (start_pos + maximal_locus_size).min(locus_end);
        chunks.push((chromosome.to_string(), start_pos, end_pos));
        start_pos = end_pos;
    }
    Ok(chunks)
}

fn parse_fasta_header(header: &str) -> AnyhowResult<(String, usize, usize, usize, Vec<String>)> {
    let parts: Vec<&str> = header.split('\t').collect();
    let id_part = parts.first().context("Missing FASTA header id")?;
    let path = if parts.len() >= 3 {
        parts[2].split('|').map(|s| s.to_string()).collect()
    } else {
        Vec::new()
    };

    let mut id_fields = id_part.split('.');
    let coord_part = id_fields
        .next()
        .context("Missing coordinate field in FASTA header")?;
    let hap_index = id_fields
        .next()
        .context("Missing haplotype index in FASTA header")?
        .parse::<usize>()?;

    let mut coord_split = coord_part.split(':');
    let chromosome = coord_split
        .next()
        .context("Missing chromosome in FASTA header")?
        .to_string();
    let span = coord_split.next().context("Missing span in FASTA header")?;
    let mut span_split = span.split('-');
    let ref_start = span_split
        .next()
        .context("Missing start in FASTA header")?
        .parse::<usize>()?;
    let ref_end = span_split
        .next()
        .context("Missing end in FASTA header")?
        .parse::<usize>()?;

    Ok((chromosome, ref_start, ref_end, hap_index, path))
}

fn path_read_names(node_info: &HashMap<String, asm::NodeInfo>, path: &[String]) -> HashSet<String> {
    let mut reads = HashSet::new();
    for node in path {
        if node_info.contains_key(node) {
            reads.extend(asm::get_read_name_list(node_info, node.clone()));
        }
    }
    reads
}

/// The read→haplotype partition the sub-locus assembly produced: for each
/// haplotype, the reads on nodes UNIQUE to its path (heterozygous, allele-specific).
///
/// A homozygous window is a single node shared by every haplotype path, and its
/// read set contains all reads crossing it — counting reads over *all* path nodes
/// would make every haplotype's set nearly identical, so phasing could not tell
/// identity from flip. Only unique (het) nodes carry phasing signal, so restrict
/// to those. Uses the entire sub-locus, so every read the assembly phased is
/// included (no edge window / reach needed).
fn discriminative_hap_reads(
    haplotypes: &HashMap<usize, ParsedHaplotype>,
    node_info: &HashMap<String, asm::NodeInfo>,
) -> HashMap<usize, HashSet<String>> {
    // Nodes each haplotype traverses across the whole sub-locus.
    let per_hap_nodes: HashMap<usize, HashSet<String>> = haplotypes
        .iter()
        .map(|(hap, parsed)| {
            (
                *hap,
                parsed.path.iter().cloned().collect::<HashSet<String>>(),
            )
        })
        .collect();

    let mut out = HashMap::new();
    for (hap, nodes) in &per_hap_nodes {
        let mut reads = HashSet::new();
        for node in nodes {
            // Skip nodes also traversed by another haplotype (homozygous/shared) —
            // they carry both haplotypes' reads and cannot phase.
            let shared = per_hap_nodes
                .iter()
                .any(|(other, other_nodes)| other != hap && other_nodes.contains(node));
            if shared {
                continue;
            }
            // `get_read_name_list` unwraps, so guard on membership: a path node
            // missing from this segment's GFA must not panic the (wgs) merge.
            if node_info.contains_key(node) {
                reads.extend(asm::get_read_name_list(node_info, node.clone()));
            }
        }
        out.insert(*hap, reads);
    }
    out
}

fn load_chromosome_reference(reference_fa: &str, chromosome: &str) -> AnyhowResult<String> {
    let (_, chr_seqs) = util::get_ref_seq_from_chromosome(&reference_fa.to_string(), chromosome);
    let ref_record = chr_seqs
        .first()
        .with_context(|| format!("Chromosome {chromosome} not found in reference"))?;
    Ok(String::from_utf8_lossy(ref_record.seq()).to_string())
}

fn reference_slice(full_ref: &str, start: usize, end: usize) -> String {
    let end = end.min(full_ref.len());
    let start = start.min(end);
    full_ref[start..end].to_string()
}

fn try_load_segment(prefix: &str, index: usize) -> Option<Segment> {
    let fasta_path = PathBuf::from(format!("{prefix}.fasta"));
    if !fasta_path.exists() {
        return None;
    }
    match load_segment(prefix, index) {
        Ok(segment) => Some(segment),
        Err(err) => {
            warn!("Failed to load segment {prefix}: {err}");
            None
        }
    }
}

fn discover_all_segments(output_prefix: &str, max_scan: usize) -> Vec<Segment> {
    let mut segments = Vec::new();
    for index in 0..max_scan {
        let prefix = format!("{output_prefix}_{index}");
        if let Some(segment) = try_load_segment(&prefix, index) {
            segments.push(segment);
        }
    }
    segments
}

fn build_merge_plan(output_prefix: &str, planned: &[(String, usize, usize)]) -> Vec<MergeChunk> {
    let max_scan = planned.len().saturating_add(32);
    let loaded_by_coords: HashMap<(usize, usize), Segment> =
        discover_all_segments(output_prefix, max_scan)
            .into_iter()
            .map(|segment| ((segment.ref_start, segment.ref_end), segment))
            .collect();

    planned
        .iter()
        .map(|(chrom, start, end)| {
            let segment = loaded_by_coords.get(&(*start, *end)).cloned();
            if segment.is_none() {
                warn!(
                    "No assembly for {chrom}:{start}-{end}; both haplotypes will use reference in merged FASTA"
                );
            }
            MergeChunk {
                chrom: chrom.clone(),
                ref_start: *start,
                ref_end: *end,
                segment,
            }
        })
        .collect()
}

fn load_segment(prefix: &str, index: usize) -> AnyhowResult<Segment> {
    let fasta_path = PathBuf::from(format!("{prefix}.fasta"));
    let gfa_path = PathBuf::from(format!("{prefix}.gfa"));
    let node_info = if gfa_path.exists() {
        asm::load_graph(&gfa_path)
            .with_context(|| format!("Failed to load GFA for segment {prefix}"))?
            .0
    } else {
        warn!("Missing GFA for segment {prefix}; read-based phasing will be limited");
        HashMap::new()
    };

    let reader = FastaReader::from_file(&fasta_path)
        .with_context(|| format!("Failed to open {fasta_path:?}"))?;
    let mut haplotypes = HashMap::new();
    let mut ref_start = usize::MAX;
    let mut ref_end = 0usize;

    for record in reader.records() {
        let record = record.with_context(|| format!("Failed to read FASTA from {fasta_path:?}"))?;
        // The assembler writes a TAB-separated header `{coord}.{hap}\tSupports:N\t{path}`,
        // but `record.id()` returns only the first whitespace-delimited token (the coord),
        // dropping the path. Reconstruct the full header from id + desc so the node path is
        // recovered — without it `hap.path` is empty and boundary phasing sees no reads.
        let header = match record.desc() {
            Some(desc) => format!("{}\t{}", record.id(), desc),
            None => record.id().to_string(),
        };
        let (chromosome, start, end, hap_index, path) = parse_fasta_header(&header)?;
        ref_start = ref_start.min(start);
        ref_end = ref_end.max(end);
        let read_names = path_read_names(&node_info, &path);
        haplotypes.insert(
            hap_index,
            ParsedHaplotype {
                hap_index,
                chromosome,
                ref_start: start,
                ref_end: end,
                sequence: String::from_utf8_lossy(record.seq()).to_string(),
                path,
                read_names,
            },
        );
    }

    if haplotypes.is_empty() {
        bail!("No haplotype records found in {fasta_path:?}");
    }

    Ok(Segment {
        index,
        prefix: prefix.to_string(),
        ref_start,
        ref_end,
        haplotypes,
    })
}

/// Map global haplotype indices (from segment 0) to local hap indices in `right`
/// by linking the two sub-loci's read→haplotype partitions.
///
/// Each sub-locus's assembly already phases its reads into two sets over all of
/// its hets. A read crossing the junction appears in both sub-loci under the same
/// name, phased independently on each side, so intersecting the per-haplotype
/// read sets reveals which `left` local hap corresponds to which `right` local
/// hap. No reference overlap and no edge window are needed — non-crossing reads
/// are simply absent from the other sub-locus and contribute nothing.
fn match_haplotypes_by_shared_reads(
    left: &Segment,
    right: &Segment,
    left_gfa: &HashMap<String, asm::NodeInfo>,
    right_gfa: &HashMap<String, asm::NodeInfo>,
    number_of_haplotypes: usize,
) -> AnyhowResult<Vec<usize>> {
    let left_reads = discriminative_hap_reads(&left.haplotypes, left_gfa);
    let right_reads = discriminative_hap_reads(&right.haplotypes, right_gfa);

    let empty = HashSet::new();

    let permutations: Vec<Vec<usize>> = match number_of_haplotypes {
        1 => vec![vec![0]],
        2 => vec![vec![0, 1], vec![1, 0]],
        n => bail!("merge currently supports 1 or 2 haplotypes, got {n}"),
    };

    let score_of = |perm: &[usize]| -> usize {
        (0..number_of_haplotypes)
            .map(|left_local| {
                left_reads
                    .get(&left_local)
                    .unwrap_or(&empty)
                    .intersection(right_reads.get(&perm[left_local]).unwrap_or(&empty))
                    .count()
            })
            .sum()
    };

    // Identity is the first permutation and the default. A non-identity mapping is
    // adopted only when it is *strictly* better supported, so a single spuriously
    // shared read cannot flip the phase. When no reads are shared (best_score == 0)
    // the identity map is returned; composed against the running global map by the
    // caller, this carries the previous phase forward rather than resetting it.
    let identity = permutations[0].clone();
    let identity_score = score_of(&identity);
    let mut best_mapping = identity.clone();
    let mut best_score = identity_score;
    for perm in permutations.iter().skip(1) {
        let score = score_of(perm);
        if score > best_score {
            best_score = score;
            best_mapping = perm.clone();
        }
    }

    // Only trust a *flip* when it is backed by enough shared reads; otherwise
    // carry the previous phase forward (identity) rather than switching on noise.
    if best_mapping != identity && best_score < MIN_PHASE_SUPPORT {
        best_mapping = identity.clone();
        best_score = identity_score;
    }

    info!(
        "Phasing {} -> {} at boundary {}:{} (shared-read score={}, flipped={})",
        left.prefix,
        right.prefix,
        left.haplotypes
            .values()
            .next()
            .map(|h| h.chromosome.as_str())
            .unwrap_or("?"),
        left.ref_end,
        best_score,
        best_mapping != identity
    );
    Ok(best_mapping)
}

/// Compose an accumulated `global -> left-local` map with a pairwise
/// `left-local -> right-local` map to yield `global -> right-local`.
///
/// `match_haplotypes_by_shared_reads` returns the pairwise map between two *adjacent*
/// segments, keyed by the left segment's local indices. Without composing it
/// through the running global map, a phase flip at one boundary is silently
/// dropped for every downstream segment — the dominant switch-error source on
/// large loci. An out-of-range pairwise entry falls back to identity.
fn compose_phase_mapping(
    prev_global_to_local: &[usize],
    pairwise_left_to_right: &[usize],
) -> Vec<usize> {
    prev_global_to_local
        .iter()
        .map(|&left_local| {
            pairwise_left_to_right
                .get(left_local)
                .copied()
                .unwrap_or(left_local)
        })
        .collect()
}

fn ref_coord_to_asm_offset(hap: &ParsedHaplotype, ref_pos: usize) -> usize {
    if ref_pos <= hap.ref_start {
        return 0;
    }
    if ref_pos >= hap.ref_end {
        return hap.sequence.len();
    }
    let ref_span = hap.ref_end.saturating_sub(hap.ref_start).max(1);
    ((ref_pos - hap.ref_start) * hap.sequence.len()) / ref_span
}

#[cfg(test)]
fn stitch_haplotype_pair(
    left: &ParsedHaplotype,
    right: &ParsedHaplotype,
    overlap_start: usize,
    overlap_end: usize,
) -> String {
    let trim_left = ref_coord_to_asm_offset(left, overlap_start);
    let skip_right = ref_coord_to_asm_offset(right, overlap_end);
    let mut stitched = left.sequence[..trim_left.min(left.sequence.len())].to_string();
    if skip_right < right.sequence.len() {
        stitched.push_str(&right.sequence[skip_right..]);
    }
    stitched
}

fn build_global_to_local_maps(
    merge_chunks: &[MergeChunk],
    number_of_haplotypes: usize,
) -> AnyhowResult<Vec<Vec<usize>>> {
    let mut global_to_local = vec![(0..number_of_haplotypes).collect::<Vec<_>>()];
    // Adjacent pairs share a GFA (the right of pair i is the left of pair i+1);
    // cache the last-loaded right GFA to avoid reloading each GFA twice.
    let mut cached_left: Option<(String, HashMap<String, asm::NodeInfo>)> = None;
    for idx in 1..merge_chunks.len() {
        let left = merge_chunks[idx - 1].segment.as_ref();
        let right = merge_chunks[idx].segment.as_ref();
        let mapping = match (left, right) {
            (Some(left_seg), Some(right_seg))
                if !left_seg.prefix.is_empty() && !right_seg.prefix.is_empty() =>
            {
                let left_gfa_path = PathBuf::from(format!("{}.gfa", left_seg.prefix));
                let right_gfa_path = PathBuf::from(format!("{}.gfa", right_seg.prefix));
                if left_gfa_path.exists() && right_gfa_path.exists() {
                    let left_gfa = match cached_left.take() {
                        Some((prefix, gfa)) if prefix == left_seg.prefix => gfa,
                        _ => asm::load_graph(&left_gfa_path)?.0,
                    };
                    let right_gfa = asm::load_graph(&right_gfa_path)?.0;
                    let mapping = match_haplotypes_by_shared_reads(
                        left_seg,
                        right_seg,
                        &left_gfa,
                        &right_gfa,
                        number_of_haplotypes,
                    )?;
                    cached_left = Some((right_seg.prefix.clone(), right_gfa));
                    mapping
                } else {
                    cached_left = None;
                    (0..number_of_haplotypes).collect()
                }
            }
            _ => {
                cached_left = None;
                (0..number_of_haplotypes).collect()
            }
        };
        // `mapping` is pairwise (segment[idx-1]-local -> segment[idx]-local).
        // Compose it through the running global map so phase flips accumulate
        // instead of being reset at every boundary.
        let prev = global_to_local
            .last()
            .expect("global_to_local seeded with the identity map")
            .clone();
        global_to_local.push(compose_phase_mapping(&prev, &mapping));
    }
    Ok(global_to_local)
}

fn haplotype_for_chunk(
    chunk: &MergeChunk,
    global_hap: usize,
    local_hap: usize,
    full_ref: &str,
) -> ParsedHaplotype {
    if let Some(segment) = &chunk.segment {
        if let Some(hap) = segment.haplotypes.get(&local_hap) {
            return hap.clone();
        }
        warn!(
            "Missing haplotype {local_hap} in {}; using reference for haplotype {global_hap}",
            segment.prefix
        );
    }
    ParsedHaplotype {
        hap_index: local_hap,
        chromosome: chunk.chrom.clone(),
        ref_start: chunk.ref_start,
        ref_end: chunk.ref_end,
        sequence: reference_slice(full_ref, chunk.ref_start, chunk.ref_end),
        path: Vec::new(),
        read_names: HashSet::new(),
    }
}

fn append_reference_gap(buffer: &mut Vec<u8>, full_ref: &str, gap_start: usize, gap_end: usize) {
    if gap_start < gap_end {
        buffer.extend_from_slice(reference_slice(full_ref, gap_start, gap_end).as_bytes());
    }
}

fn stitch_fasta(
    merge_chunks: &[MergeChunk],
    global_to_local: &[Vec<usize>],
    number_of_haplotypes: usize,
    full_ref: &str,
    locus_start: usize,
    locus_end: usize,
) -> AnyhowResult<HashMap<String, String>> {
    if merge_chunks.is_empty() {
        bail!("No merge chunks to stitch");
    }

    let mut output = HashMap::new();
    // `global_hap` indexes a different row of `global_to_local` for each chunk, so it cannot
    // be turned into an iterator over one row as needless_range_loop suggests.
    #[allow(clippy::needless_range_loop)]
    for global_hap in 0..number_of_haplotypes {
        // Accumulate the stitched haplotype into a single growable byte buffer.
        // Each chunk truncates the overlap tail then appends its own suffix, which
        // is O(chunk length) instead of cloning the whole accumulated sequence
        // (previously O(total length) per chunk → quadratic in locus length).
        let mut buffer: Vec<u8> = Vec::new();
        let mut tracked_ref_start = locus_start;
        let mut tracked_ref_end = locus_start;

        if merge_chunks[0].ref_start > locus_start {
            append_reference_gap(
                &mut buffer,
                full_ref,
                locus_start,
                merge_chunks[0].ref_start,
            );
        }

        for (chunk_idx, chunk) in merge_chunks.iter().enumerate() {
            let local_hap = global_to_local[chunk_idx][global_hap];
            let hap = haplotype_for_chunk(chunk, global_hap, local_hap, full_ref);

            if chunk_idx == 0 {
                buffer.extend_from_slice(hap.sequence.as_bytes());
                tracked_ref_start = chunk.ref_start;
                tracked_ref_end = chunk.ref_end;
                continue;
            }

            let prev_end = merge_chunks[chunk_idx - 1].ref_end;
            if chunk.ref_start > prev_end {
                append_reference_gap(&mut buffer, full_ref, prev_end, chunk.ref_start);
            }

            let overlap_end = prev_end.min(chunk.ref_end);

            // Cut both sides at the SAME reference coordinate (`overlap_end`) so the
            // overlap is emitted exactly once — the left chunk keeps it, the right
            // chunk starts just after. Using different coordinates for the two sides
            // (overlap_start for the left, overlap_end for the right) silently
            // deleted the whole overlap region, dropping variants → low recall.
            // `overlap_end` matches the VCF/methyl dedup cut at `prev.ref_end`.
            let cut = overlap_end;
            let trim_left = if cut <= tracked_ref_start {
                0
            } else if cut >= tracked_ref_end {
                buffer.len()
            } else {
                let ref_span = tracked_ref_end.saturating_sub(tracked_ref_start).max(1);
                ((cut - tracked_ref_start) * buffer.len()) / ref_span
            };
            let skip_right = ref_coord_to_asm_offset(&hap, cut);

            buffer.truncate(trim_left.min(buffer.len()));
            let right_bytes = hap.sequence.as_bytes();
            if skip_right < right_bytes.len() {
                buffer.extend_from_slice(&right_bytes[skip_right..]);
            }
            tracked_ref_end = chunk.ref_end;
        }

        if let Some(last_chunk) = merge_chunks.last() {
            if last_chunk.ref_end < locus_end {
                append_reference_gap(&mut buffer, full_ref, last_chunk.ref_end, locus_end);
            }
        }

        let header = format!(
            "{}:{}-{}.{global_hap}",
            merge_chunks[0].chrom, locus_start, locus_end
        );
        output.insert(header, String::from_utf8(buffer).unwrap_or_default());
    }
    Ok(output)
}

fn load_methyl_bed(path: &Path) -> AnyhowResult<Vec<MethylRow>> {
    if !path.exists() {
        return Ok(Vec::new());
    }
    let file = File::open(path).with_context(|| format!("Failed to open methyl bed {path:?}"))?;
    let reader = BufReader::new(file);
    let mut rows = Vec::new();
    for line in reader.lines() {
        let line = line?;
        if line.starts_with('#') {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() < 8 {
            continue;
        }
        rows.push(MethylRow {
            chrom: fields[0].to_string(),
            ref_start: fields[1].parse()?,
            ref_end: fields[2].parse()?,
            mod_rate: fields[3].parse()?,
            asm_start: fields[4].parse()?,
            asm_end: fields[5].parse()?,
            motif: fields[6].to_string(),
            coverage: fields[7].parse()?,
        });
    }
    Ok(rows)
}

fn write_methyl_bed(path: &Path, haplotype_index: usize, rows: &[MethylRow]) -> AnyhowResult<()> {
    let mut file = File::create(path)?;
    writeln!(file, "##fileformat=BED")?;
    writeln!(file, "##haplotype={}", haplotype_index + 1)?;
    writeln!(
        file,
        "#CHROM\tRef_start\tRef_end\tMod_rate\tAsm_start\tAsm_end\tMotif\tCoverage"
    )?;
    for row in rows {
        writeln!(
            file,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            row.chrom,
            row.ref_start,
            row.ref_end,
            row.mod_rate,
            row.asm_start,
            row.asm_end,
            row.motif,
            row.coverage
        )?;
    }
    Ok(())
}

fn merge_methyl_beds(
    merge_chunks: &[MergeChunk],
    global_to_local: &[Vec<usize>],
    stitched_sequences: &HashMap<String, String>,
    number_of_haplotypes: usize,
    output_prefix: &str,
) -> AnyhowResult<()> {
    // `global_hap` indexes a different row of `global_to_local` for each chunk, so it cannot
    // be turned into an iterator over one row as needless_range_loop suggests.
    #[allow(clippy::needless_range_loop)]
    for global_hap in 0..number_of_haplotypes {
        let mut merged_rows = Vec::new();
        let mut asm_offset = 0usize;
        let mut prev_assembly_end: Option<usize> = None;
        for (chunk_idx, chunk) in merge_chunks.iter().enumerate() {
            let segment = match &chunk.segment {
                Some(segment) => segment,
                None => continue,
            };
            let local_hap = global_to_local[chunk_idx][global_hap];
            let bed_path = PathBuf::from(format!("{}.Hap.{}.bed", segment.prefix, local_hap));
            let mut rows = load_methyl_bed(&bed_path)?;
            let ref_min = prev_assembly_end.unwrap_or(chunk.ref_start);
            rows.retain(|row| row.ref_start >= ref_min);
            for row in rows.iter_mut() {
                row.asm_start += asm_offset;
                row.asm_end += asm_offset;
            }
            if chunk_idx + 1 < merge_chunks.len() {
                let overlap_end = chunk.ref_end;
                let overlap_start = merge_chunks[chunk_idx + 1].ref_start;
                let unique_len = overlap_end.saturating_sub(overlap_start);
                asm_offset += unique_len;
            } else if let Some(seq) = stitched_sequences.values().next() {
                asm_offset = seq.len();
            }
            merged_rows.extend(rows);
            prev_assembly_end = Some(chunk.ref_end);
        }
        merged_rows.sort_by_key(|row| row.ref_start);
        let bed_path = PathBuf::from(format!("{output_prefix}.Hap.{global_hap}.bed"));
        write_methyl_bed(&bed_path, global_hap, &merged_rows)?;
        info!(
            "Wrote merged methylation BED for haplotype {} ({} sites)",
            global_hap,
            merged_rows.len()
        );
    }
    Ok(())
}

fn swap_genotype_haplotypes(record: &mut bcf::Record, number_of_haplotypes: usize) {
    if number_of_haplotypes < 2 {
        return;
    }
    let genotypes = match record.genotypes() {
        Ok(g) => g,
        Err(_) => return,
    };
    let gt = genotypes.get(0);
    let alleles = gt.deref().clone();
    if alleles.len() < 2 {
        return;
    }
    // Swap only the allele indices. The phase flag belongs to the position: htslib
    // writes the separator before allele i from allele i's flag, so swapping whole
    // `GenotypeAllele`s would move the first allele's (always unphased) flag into the
    // second slot and turn every `1|0` into `0/1`.
    let mut indices: Vec<Option<i32>> = alleles
        .iter()
        .map(|a| a.index().map(|i| i as i32))
        .collect();
    indices.swap(0, 1);
    let swapped: Vec<GenotypeAllele> = alleles
        .iter()
        .zip(indices)
        .map(|(orig, idx)| {
            let phased = matches!(
                orig,
                GenotypeAllele::Phased(_) | GenotypeAllele::PhasedMissing
            );
            match (phased, idx) {
                (true, Some(i)) => GenotypeAllele::Phased(i),
                (false, Some(i)) => GenotypeAllele::Unphased(i),
                (true, None) => GenotypeAllele::PhasedMissing,
                (false, None) => GenotypeAllele::UnphasedMissing,
            }
        })
        .collect();
    let _ = record.push_genotypes(&swapped);
}

fn merge_vcf_files(
    merge_chunks: &[MergeChunk],
    global_to_local: &[Vec<usize>],
    number_of_haplotypes: usize,
    sample_id: &str,
    output_prefix: &str,
    vcf_kind: &str,
) -> AnyhowResult<Vec<usize>> {
    let template_prefix = merge_chunks
        .iter()
        .find_map(|chunk| chunk.segment.as_ref().map(|segment| segment.prefix.clone()))
        .with_context(|| format!("No {vcf_kind} template segment found for merge"))?;
    let template_path = format!("{template_prefix}.{vcf_kind}.vcf.gz");
    let template_reader = bcf::Reader::from_path(&template_path)
        .with_context(|| format!("Failed to open template VCF {template_path}"))?;
    // `from_template` already copies the template's sample column (the per-segment
    // VCFs carry `sample_id`), so only add the sample if it isn't there yet —
    // otherwise htslib rejects the duplicate ("Duplicated sample name").
    let template_has_sample = template_reader
        .header()
        .samples()
        .contains(&sample_id.as_bytes());
    let mut header = bcf::Header::from_template(template_reader.header());
    if !template_has_sample {
        header.push_sample(sample_id.as_bytes());
    }

    let output_path = format!("{output_prefix}.{vcf_kind}.vcf.gz");
    let mut writer = bcf::Writer::from_path(&output_path, &header, false, bcf::Format::Vcf)
        .with_context(|| format!("Failed to create merged VCF {output_path}"))?;

    let mut seen_positions: HashSet<(String, i64, String)> = HashSet::new();
    let mut prev_assembly_end: Option<usize> = None;
    // Records emitted per planned sub-locus (0 = contributed nothing to the merge).
    let mut emitted_per_chunk = vec![0usize; merge_chunks.len()];

    for (chunk_idx, chunk) in merge_chunks.iter().enumerate() {
        let segment = match &chunk.segment {
            Some(segment) => segment,
            None => continue,
        };
        let vcf_path = format!("{}.{}.vcf.gz", segment.prefix, vcf_kind);
        if !Path::new(&vcf_path).exists() {
            warn!("Missing {vcf_path}; skipping in merge");
            continue;
        }
        let mut reader = bcf::Reader::from_path(&vcf_path)
            .with_context(|| format!("Failed to open {vcf_path}"))?;
        let local_to_global: HashMap<usize, usize> = global_to_local[chunk_idx]
            .iter()
            .enumerate()
            .map(|(global_hap, local_hap)| (*local_hap, global_hap))
            .collect();
        let flip = chunk_idx > 0
            && number_of_haplotypes == 2
            && local_to_global.get(&0) == Some(&1)
            && local_to_global.get(&1) == Some(&0);

        let ref_min = prev_assembly_end.unwrap_or(chunk.ref_start);

        for record_result in reader.records() {
            let mut record = record_result?;
            let chrom = match record.rid() {
                Some(rid) => String::from_utf8_lossy(record.header().rid2name(rid).unwrap_or(b"?"))
                    .to_string(),
                None => "?".to_string(),
            };
            let pos = record.pos() + 1;
            if (pos as usize) < ref_min {
                continue;
            }
            let ref_allele = record
                .alleles()
                .first()
                .map(|allele| String::from_utf8_lossy(allele).to_string())
                .unwrap_or_default();
            let key = (chrom.clone(), pos, ref_allele.clone());
            if seen_positions.contains(&key) {
                continue;
            }
            seen_positions.insert(key);

            if flip {
                swap_genotype_haplotypes(&mut record, number_of_haplotypes);
            }
            writer.write(&record)?;
            emitted_per_chunk[chunk_idx] += 1;
        }
        prev_assembly_end = Some(chunk.ref_end);
    }

    info!("Wrote merged {vcf_kind} VCF: {output_path}");
    Ok(emitted_per_chunk)
}

/// Emit a prominent summary of which planned sub-loci contributed variants.
///
/// Whole sub-loci can silently drop out of the merged output — skipped for low
/// depth, caught-and-skipped after an assembly failure, or assembled but calling
/// nothing. Each dropout removes every variant in a ~sub-locus-sized window and
/// caps recall, yet only surfaces as scattered `warn!`s. This turns that into one
/// actionable report so a recall cliff is obvious.
fn report_merge_completeness(merge_chunks: &[MergeChunk], germline_emitted: &[usize]) {
    let total = merge_chunks.len();
    let mut dead: Vec<String> = Vec::new();
    for (idx, chunk) in merge_chunks.iter().enumerate() {
        if germline_emitted.get(idx).copied().unwrap_or(0) > 0 {
            continue;
        }
        let reason = if chunk.segment.is_none() {
            "no assembly (skipped for low depth or failed)"
        } else {
            "assembled but no germline variants called"
        };
        dead.push(format!(
            "  {}:{}-{} ({reason})",
            chunk.chrom, chunk.ref_start, chunk.ref_end
        ));
    }

    let contributing = total - dead.len();
    if dead.is_empty() {
        info!("Merge completeness: all {total} sub-loci contributed germline variants");
        return;
    }
    warn!(
        "Merge completeness: {contributing}/{total} sub-loci contributed germline variants. \
         {} sub-loci produced NO germline calls (this directly caps recall):\n{}\n\
         To diagnose one, re-run just that sub-locus with `--verbose` and check its mean depth \
         (see `--min-mean-depth`, default 2.0) and assembly logs.",
        dead.len(),
        dead.join("\n")
    );
}

/// Stitch per-window haplograph outputs into full-length FASTA, VCF, and methylation BED files.
///
/// Expects segment outputs named `{output_prefix}_0`, `{output_prefix}_1`, … each with
/// `.fasta`, `.gfa`, `.germline.vcf.gz`, `.somatic.vcf.gz`, and `.Hap.N.bed` files.
pub fn start(
    output_prefix: &str,
    locus: &str,
    number_of_haplotypes: usize,
    sample_id: &str,
    reference_fa: &str,
    maximal_locus_size: usize,
) -> AnyhowResult<()> {
    let (chromosome, locus_start, locus_end) = util::split_locus(locus.to_string());
    let planned = plan_locus_chunks(&chromosome, locus_start, locus_end, maximal_locus_size)?;
    info!(
        "Merging {} planned sub-loci for locus {}:{}-{}",
        planned.len(),
        chromosome,
        locus_start,
        locus_end
    );

    let merge_chunks = build_merge_plan(output_prefix, &planned);
    let assembled_count = merge_chunks
        .iter()
        .filter(|chunk| chunk.segment.is_some())
        .count();
    info!(
        "Found assembly for {assembled_count}/{} planned sub-loci",
        merge_chunks.len()
    );
    if assembled_count == 0 {
        bail!("No segment assemblies found under prefix {output_prefix}_*");
    }

    let full_ref = load_chromosome_reference(reference_fa, &chromosome)?;
    let global_to_local = build_global_to_local_maps(&merge_chunks, number_of_haplotypes)?;
    let stitched_haplotypes = stitch_fasta(
        &merge_chunks,
        &global_to_local,
        number_of_haplotypes,
        &full_ref,
        locus_start,
        locus_end,
    )?;
    let fasta_path = PathBuf::from(format!("{output_prefix}.fasta"));
    util::write_fasta(&stitched_haplotypes, &fasta_path)?;
    info!(
        "Wrote merged haplotype FASTA: {} ({} records)",
        fasta_path.display(),
        stitched_haplotypes.len()
    );

    merge_methyl_beds(
        &merge_chunks,
        &global_to_local,
        &stitched_haplotypes,
        number_of_haplotypes,
        output_prefix,
    )?;

    let germline_emitted = merge_vcf_files(
        &merge_chunks,
        &global_to_local,
        number_of_haplotypes,
        sample_id,
        output_prefix,
        "germline",
    )?;
    merge_vcf_files(
        &merge_chunks,
        &global_to_local,
        number_of_haplotypes,
        sample_id,
        output_prefix,
        "somatic",
    )?;

    // Report before cleanup so a silent per-sub-locus recall cliff is visible.
    report_merge_completeness(&merge_chunks, &germline_emitted);

    remove_segment_tmp_files(output_prefix)?;

    Ok(())
}

/// Per-segment artifact extensions produced by the assemble/call pipeline.
const SEGMENT_TMP_EXTENSIONS: &[&str] = &[
    ".gfa",
    ".fasta",
    ".fa",
    ".bed",
    ".vcf",
    ".vcf.gz",
    ".vcf.gz.tbi",
    ".vcf.gz.csi",
];

/// True for a segment artifact *file name* `{base}_*.{ext}` (not the merged
/// `{base}.*` outputs). `base` is the file-name portion of the output prefix;
/// directory scoping is handled by the caller (which only scans the prefix's
/// own directory), so matching here is purely on the basename.
fn is_segment_tmp_artifact(file_name: &str, prefix_base: &str) -> bool {
    let tag = format!("{prefix_base}_");
    if !file_name.starts_with(&tag) {
        return false;
    }
    SEGMENT_TMP_EXTENSIONS
        .iter()
        .any(|ext| file_name.ends_with(ext))
}

/// Delete per-segment intermediates (`{output_prefix}_0.gfa`, …) after merge,
/// keeping only the merged `{output_prefix}.*` outputs. Scans the prefix's own
/// directory (so a prefix like `out/run_` is handled, not just bare CWD names)
/// and matches on the basename.
pub fn remove_segment_tmp_files(output_prefix: &str) -> AnyhowResult<()> {
    let prefix_path = Path::new(output_prefix);
    let dir = match prefix_path.parent() {
        Some(parent) if !parent.as_os_str().is_empty() => parent.to_path_buf(),
        _ => std::env::current_dir().context("Failed to get current directory")?,
    };
    let prefix_base = prefix_path
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or(output_prefix);

    let mut removed = 0usize;
    for entry in fs::read_dir(&dir).with_context(|| format!("Failed to read {}", dir.display()))? {
        let entry = entry?;
        let path = entry.path();
        if !path.is_file() {
            continue;
        }
        let Some(name) = path.file_name().and_then(|s| s.to_str()) else {
            continue;
        };
        if !is_segment_tmp_artifact(name, prefix_base) {
            continue;
        }
        fs::remove_file(&path)
            .with_context(|| format!("Failed to remove tmp file {}", path.display()))?;
        removed += 1;
    }
    if removed > 0 {
        info!(
            "Removed {removed} segment tmp file(s) matching {prefix_base}_* in {}",
            dir.display()
        );
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Write one record per input genotype, swapping haplotypes before writing, and
    /// return the GT strings as they appear in the VCF text.
    fn swapped_gt_strings(genotypes: &[Vec<bcf::record::GenotypeAllele>]) -> Vec<String> {
        let dir = std::env::temp_dir().join(format!("merge_swap_gt_{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let path = dir.join("swap.vcf");
        let mut header = bcf::Header::new();
        header.push_record(b"##contig=<ID=chrX,length=1000>");
        header.push_record(b"##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">");
        header.push_sample(b"S");
        {
            let mut writer =
                bcf::Writer::from_path(&path, &header, true, bcf::Format::Vcf).unwrap();
            for (i, gt) in genotypes.iter().enumerate() {
                let mut record = writer.empty_record();
                record.set_rid(Some(0));
                record.set_pos(10 + i as i64);
                record.set_alleles(&[b"A", b"C", b"G"]).unwrap();
                record.push_genotypes(gt).unwrap();
                swap_genotype_haplotypes(&mut record, 2);
                writer.write(&record).unwrap();
            }
        }
        let text = fs::read_to_string(&path).unwrap();
        fs::remove_dir_all(&dir).ok();
        text.lines()
            .filter(|l| !l.starts_with('#'))
            .map(|l| l.rsplit('\t').next().unwrap().to_string())
            .collect()
    }

    #[test]
    fn swap_genotype_haplotypes_keeps_phase() {
        use bcf::record::GenotypeAllele::{Phased, Unphased};
        let got = swapped_gt_strings(&[
            vec![Unphased(1), Phased(0)],   // 1|0
            vec![Unphased(0), Phased(1)],   // 0|1
            vec![Unphased(1), Phased(1)],   // 1|1
            vec![Unphased(1), Phased(2)],   // 1|2
            vec![Unphased(0), Unphased(1)], // 0/1 (unphased input stays unphased)
        ]);
        assert_eq!(got, vec!["0|1", "1|0", "1|1", "2|1", "1/0"]);
    }

    #[test]
    fn is_segment_tmp_artifact_matches_segment_not_merged_outputs() {
        // `prefix_base` is the file-name portion of the output prefix; the caller
        // scopes to the right directory, so matching is on the basename only.
        let base = "out";
        // Segment intermediates → removed.
        assert!(is_segment_tmp_artifact("out_0.gfa", base));
        assert!(is_segment_tmp_artifact("out_0.fasta", base));
        assert!(is_segment_tmp_artifact("out_1.germline.vcf.gz", base));
        assert!(is_segment_tmp_artifact("out_1.germline.vcf.gz.tbi", base));
        assert!(is_segment_tmp_artifact("out_1.germline.vcf.gz.csi", base));
        assert!(is_segment_tmp_artifact("out_0.Hap.0.bed", base));
        // Nested adaptive-subdivide artifacts → also removed by the top-level `out_` tag.
        assert!(is_segment_tmp_artifact("out_3_0.gfa", base));
        // Merged outputs (`out.*`) → kept.
        assert!(!is_segment_tmp_artifact("out.fasta", base));
        assert!(!is_segment_tmp_artifact("out.germline.vcf.gz", base));
        assert!(!is_segment_tmp_artifact("out.germline.vcf.gz.csi", base));
        assert!(!is_segment_tmp_artifact("out.Hap.0.bed", base));
        // A different prefix is untouched.
        assert!(!is_segment_tmp_artifact("other_0.gfa", base));
    }

    #[test]
    fn parse_fasta_header_extracts_coords_and_path() {
        let header = "chr6:1000-2000.1\tSupports:42\tH.chr6:1000-1100.0|H.chr6:1100-1200.0";
        let (chrom, start, end, hap, path) = parse_fasta_header(header).unwrap();
        assert_eq!(chrom, "chr6");
        assert_eq!(start, 1000);
        assert_eq!(end, 2000);
        assert_eq!(hap, 1);
        assert_eq!(path.len(), 2);
    }

    #[test]
    fn fasta_header_roundtrip_recovers_path_through_bio_reader() {
        // Regression: the bio FASTA reader splits the header at the first
        // whitespace (the TAB), so `record.id()` alone drops the path. Reading
        // the assembler's real header format must recover the node path via
        // `id + desc` — otherwise boundary phasing sees an empty path.
        use std::io::Write as _;
        let fpath = std::env::temp_dir().join("haplograph_merge_header_roundtrip_test.fasta");
        {
            let mut f = File::create(&fpath).unwrap();
            writeln!(
                f,
                ">chr1:100-300.0\tSupports:5\tH.chr1:100-200.0|H.chr1:200-300.0"
            )
            .unwrap();
            writeln!(f, "ACGTACGT").unwrap();
        }

        let reader = FastaReader::from_file(&fpath).unwrap();
        let mut recovered: Vec<String> = Vec::new();
        for record in reader.records() {
            let record = record.unwrap();
            let header = match record.desc() {
                Some(desc) => format!("{}\t{}", record.id(), desc),
                None => record.id().to_string(),
            };
            let (_c, _s, _e, _h, path) = parse_fasta_header(&header).unwrap();
            recovered = path;
        }
        let _ = std::fs::remove_file(&fpath);

        assert_eq!(
            recovered,
            vec![
                "H.chr1:100-200.0".to_string(),
                "H.chr1:200-300.0".to_string()
            ],
            "node path must survive a bio FASTA read/parse round-trip"
        );
    }

    #[test]
    fn stitch_haplotype_pair_trims_overlap() {
        let left = ParsedHaplotype {
            hap_index: 0,
            chromosome: "chr1".to_string(),
            ref_start: 1000,
            ref_end: 2000,
            sequence: "A".repeat(1000),
            path: Vec::new(),
            read_names: HashSet::new(),
        };
        let right = ParsedHaplotype {
            hap_index: 0,
            chromosome: "chr1".to_string(),
            ref_start: 1500,
            ref_end: 2500,
            sequence: "C".repeat(1000),
            path: Vec::new(),
            read_names: HashSet::new(),
        };
        let stitched = stitch_haplotype_pair(&left, &right, 1500, 2000);
        assert_eq!(stitched.len(), 1000);
        assert_eq!(stitched.matches('A').count(), 500);
        assert_eq!(stitched.matches('C').count(), 500);
    }

    #[test]
    fn stitch_fasta_preserves_overlap_region() {
        // Two assembled chunks that overlap by 50 bp. The stitched haplotype must
        // span the full locus with no deleted bases; the old code dropped the
        // overlap (length would be 350 instead of 400).
        let full_ref = "N".repeat(600);
        let seg = |prefix: &str, start: usize, end: usize, base: &str| {
            let len = end - start;
            MergeChunk {
                chrom: "chr1".to_string(),
                ref_start: start,
                ref_end: end,
                segment: Some(Segment {
                    index: 0,
                    prefix: prefix.to_string(),
                    ref_start: start,
                    ref_end: end,
                    haplotypes: HashMap::from([(
                        0,
                        ParsedHaplotype {
                            hap_index: 0,
                            chromosome: "chr1".to_string(),
                            ref_start: start,
                            ref_end: end,
                            sequence: base.repeat(len),
                            path: Vec::new(),
                            read_names: HashSet::new(),
                        },
                    )]),
                }),
            }
        };
        let merge_chunks = vec![seg("s0", 100, 300, "G"), seg("s1", 250, 500, "C")];
        let global_to_local = vec![vec![0], vec![0]];
        let stitched =
            stitch_fasta(&merge_chunks, &global_to_local, 1, &full_ref, 100, 500).unwrap();
        let seq = stitched.values().next().unwrap();
        assert_eq!(seq.len(), 400, "full [100,500) span must be preserved");
        // Left owns the overlap up to overlap_end (300): 200 G's then 200 C's.
        assert_eq!(seq.matches('G').count(), 200);
        assert_eq!(seq.matches('C').count(), 200);
    }

    #[test]
    fn stitch_fasta_uses_reference_for_missing_chunk() {
        let full_ref = "A".repeat(1000);
        let merge_chunks = vec![
            MergeChunk {
                chrom: "chr1".to_string(),
                ref_start: 100,
                ref_end: 300,
                segment: Some(Segment {
                    index: 0,
                    prefix: "s0".to_string(),
                    ref_start: 100,
                    ref_end: 300,
                    haplotypes: HashMap::from([(
                        0,
                        ParsedHaplotype {
                            hap_index: 0,
                            chromosome: "chr1".to_string(),
                            ref_start: 100,
                            ref_end: 300,
                            sequence: "G".repeat(200),
                            path: Vec::new(),
                            read_names: HashSet::new(),
                        },
                    )]),
                }),
            },
            MergeChunk {
                chrom: "chr1".to_string(),
                ref_start: 500,
                ref_end: 700,
                segment: None,
            },
        ];
        let global_to_local = vec![vec![0], vec![0]];
        let stitched =
            stitch_fasta(&merge_chunks, &global_to_local, 1, &full_ref, 100, 700).unwrap();
        let seq = stitched.values().next().unwrap();
        // 200 bp assembly + 200 bp gap ref + 200 bp missing-chunk ref
        assert_eq!(seq.len(), 600);
        assert!(seq.starts_with('G'));
        assert!(seq.ends_with('A'));
    }

    #[test]
    fn compose_phase_mapping_carries_flip_forward() {
        // Chain of three segments. Boundary 0->1 flips; boundary 1->2 keeps
        // local order. Global haplotype 0 must track the *same* physical
        // haplotype across all three segments.
        let g0 = vec![0, 1]; // segment 0 seeds the global order (identity)
        let pair_0_1 = vec![1, 0]; // flip
        let pair_1_2 = vec![0, 1]; // local identity

        let g1 = compose_phase_mapping(&g0, &pair_0_1);
        assert_eq!(g1, vec![1, 0], "flip at first boundary must be recorded");

        let g2 = compose_phase_mapping(&g1, &pair_1_2);
        // Global 0 -> seg1-local 1 -> seg2-local 1 (the flip must persist).
        // The pre-fix code stored pair_1_2 verbatim ([0,1]) here — a switch error.
        assert_eq!(g2, vec![1, 0], "flip must persist downstream, not reset");
    }

    #[test]
    fn match_haplotypes_at_boundary_phases_abutting_subloci() {
        // Two sub-loci that ABUT at ref 200 (zero overlap). A read crossing the
        // junction lands in left's right-edge node (100-200) and right's left-edge
        // node (200-300) under the same name, linking the phase with no overlap.
        let seg =
            |prefix: &str, s: usize, e: usize, node0: &str, node1: &str, r0: &str, r1: &str| {
                Segment {
                    index: 0,
                    prefix: prefix.to_string(),
                    ref_start: s,
                    ref_end: e,
                    haplotypes: HashMap::from([
                        (
                            0,
                            ParsedHaplotype {
                                hap_index: 0,
                                chromosome: "chr1".to_string(),
                                ref_start: s,
                                ref_end: e,
                                sequence: String::new(),
                                path: vec![node0.to_string()],
                                read_names: asm::parse_read_names(r0),
                            },
                        ),
                        (
                            1,
                            ParsedHaplotype {
                                hap_index: 1,
                                chromosome: "chr1".to_string(),
                                ref_start: s,
                                ref_end: e,
                                sequence: String::new(),
                                path: vec![node1.to_string()],
                                read_names: asm::parse_read_names(r1),
                            },
                        ),
                    ]),
                }
            };
        let node = |id: &str, reads: &str| {
            (
                id.to_string(),
                asm::NodeInfo {
                    seq: String::new(),
                    cigar: String::new(),
                    support_reads: 2,
                    allele_frequency: "0.5".to_string(),
                    read_names: reads.to_string(),
                    read_names_set: asm::parse_read_names(reads),
                    methyl_info: HashMap::new(),
                },
            )
        };

        // Crossing reads rA,rB belong to LEFT hap0 and RIGHT hap1 → expect a flip.
        let left = seg(
            "left",
            0,
            200,
            "H.chr1:100-200.0",
            "H.chr1:100-200.1",
            "rA,rB",
            "rC",
        );
        let right = seg(
            "right",
            200,
            400,
            "H.chr1:200-300.0",
            "H.chr1:200-300.1",
            "rZ",
            "rA,rB",
        );
        let left_gfa = HashMap::from([
            node("H.chr1:100-200.0", "rA,rB"),
            node("H.chr1:100-200.1", "rC"),
        ]);
        let right_gfa = HashMap::from([
            node("H.chr1:200-300.0", "rZ"),
            node("H.chr1:200-300.1", "rA,rB"),
        ]);

        let mapping =
            match_haplotypes_by_shared_reads(&left, &right, &left_gfa, &right_gfa, 2).unwrap();
        assert_eq!(
            mapping,
            vec![1, 0],
            "boundary-spanning reads must link phase at zero overlap"
        );
    }

    #[test]
    fn match_haplotypes_ignores_shared_homozygous_nodes() {
        // Each sub-locus edge has a HOMOZYGOUS node shared by both haplotype paths
        // (carrying all reads) plus a heterozygous node per haplotype. Phasing must
        // discriminate via the het nodes and ignore the shared node — otherwise the
        // shared reads swamp the signal, identity/flip tie, and it never flips.
        let node = |id: &str, reads: &str| {
            (
                id.to_string(),
                asm::NodeInfo {
                    seq: String::new(),
                    cigar: String::new(),
                    support_reads: 2,
                    allele_frequency: "0.5".to_string(),
                    read_names: reads.to_string(),
                    read_names_set: asm::parse_read_names(reads),
                    methyl_info: HashMap::new(),
                },
            )
        };
        let hap = |s: usize, e: usize, nodes: &[&str]| ParsedHaplotype {
            hap_index: 0,
            chromosome: "chr1".to_string(),
            ref_start: s,
            ref_end: e,
            sequence: String::new(),
            path: nodes.iter().map(|n| n.to_string()).collect(),
            read_names: HashSet::new(),
        };

        // Left [0,200): shared homo node 0-100, het nodes 100-200 (.0 hap0, .1 hap1).
        let left = Segment {
            index: 0,
            prefix: "left".to_string(),
            ref_start: 0,
            ref_end: 200,
            haplotypes: HashMap::from([
                (0, hap(0, 200, &["H.chr1:0-100.0", "H.chr1:100-200.0"])),
                (1, hap(0, 200, &["H.chr1:0-100.0", "H.chr1:100-200.1"])),
            ]),
        };
        // Right [200,400): het nodes 200-300, shared homo node 300-400.
        let right = Segment {
            index: 1,
            prefix: "right".to_string(),
            ref_start: 200,
            ref_end: 400,
            haplotypes: HashMap::from([
                (0, hap(200, 400, &["H.chr1:200-300.0", "H.chr1:300-400.0"])),
                (1, hap(200, 400, &["H.chr1:200-300.1", "H.chr1:300-400.0"])),
            ]),
        };
        // Crossing reads rA1,rA2 are left-hap0 but right-hap1 → expect a FLIP.
        let left_gfa = HashMap::from([
            node("H.chr1:0-100.0", "rA1,rA2,rB1"), // shared homozygous: all reads
            node("H.chr1:100-200.0", "rA1,rA2"),
            node("H.chr1:100-200.1", "rB1"),
        ]);
        let right_gfa = HashMap::from([
            node("H.chr1:200-300.0", "rB1"),
            node("H.chr1:200-300.1", "rA1,rA2"),
            node("H.chr1:300-400.0", "rA1,rA2,rB1"), // shared homozygous: all reads
        ]);

        // reach 150 pulls the shared homozygous nodes into the edge windows too,
        // so the test only passes if they are correctly excluded.
        let mapping =
            match_haplotypes_by_shared_reads(&left, &right, &left_gfa, &right_gfa, 2).unwrap();
        assert_eq!(
            mapping,
            vec![1, 0],
            "must phase via het nodes despite shared homozygous reads"
        );
    }

    #[test]
    fn match_haplotypes_does_not_flip_on_weak_evidence() {
        // A single shared read supports a flip but is below MIN_PHASE_SUPPORT,
        // so the boundary must stay identity (carry phase forward) not flip.
        let make_seg = |prefix: &str, node0: &str, node1: &str, r0: &str, r1: &str| Segment {
            index: 0,
            prefix: prefix.to_string(),
            ref_start: 1000,
            ref_end: 2000,
            haplotypes: HashMap::from([
                (
                    0,
                    ParsedHaplotype {
                        hap_index: 0,
                        chromosome: "chr1".to_string(),
                        ref_start: 1000,
                        ref_end: 2000,
                        sequence: String::new(),
                        path: vec![node0.to_string()],
                        read_names: asm::parse_read_names(r0),
                    },
                ),
                (
                    1,
                    ParsedHaplotype {
                        hap_index: 1,
                        chromosome: "chr1".to_string(),
                        ref_start: 1000,
                        ref_end: 2000,
                        sequence: String::new(),
                        path: vec![node1.to_string()],
                        read_names: asm::parse_read_names(r1),
                    },
                ),
            ]),
        };
        let node_info = |node: &str, reads: &str| {
            (
                node.to_string(),
                asm::NodeInfo {
                    seq: String::new(),
                    cigar: String::new(),
                    support_reads: 1,
                    allele_frequency: "0.5".to_string(),
                    read_names: reads.to_string(),
                    read_names_set: asm::parse_read_names(reads),
                    methyl_info: HashMap::new(),
                },
            )
        };

        // Only one read (r1) is shared, and it points toward a flip.
        let left = make_seg(
            "left",
            "H.chr1:1500-1600.0",
            "H.chr1:1500-1600.1",
            "r1",
            "r3",
        );
        let right = make_seg(
            "right",
            "H.chr1:1500-1600.0",
            "H.chr1:1500-1600.1",
            "r9",
            "r1",
        );
        let left_gfa = HashMap::from([
            node_info("H.chr1:1500-1600.0", "r1"),
            node_info("H.chr1:1500-1600.1", "r3"),
        ]);
        let right_gfa = HashMap::from([
            node_info("H.chr1:1500-1600.0", "r9"),
            node_info("H.chr1:1500-1600.1", "r1"),
        ]);

        let mapping =
            match_haplotypes_by_shared_reads(&left, &right, &left_gfa, &right_gfa, 2).unwrap();
        assert_eq!(
            mapping,
            vec![0, 1],
            "one shared read must not flip the phase"
        );
    }

    #[test]
    fn compose_phase_mapping_identity_boundary_preserves_global() {
        // An unphased (identity) boundary must carry the accumulated phase
        // forward rather than resetting to raw local order.
        let g_prev = vec![1, 0];
        let unphased = vec![0, 1];
        assert_eq!(compose_phase_mapping(&g_prev, &unphased), vec![1, 0]);
    }

    #[test]
    fn match_haplotypes_prefers_read_overlap() {
        let left = Segment {
            index: 0,
            prefix: "left".to_string(),
            ref_start: 1000,
            ref_end: 2000,
            haplotypes: HashMap::from([
                (
                    0,
                    ParsedHaplotype {
                        hap_index: 0,
                        chromosome: "chr1".to_string(),
                        ref_start: 1000,
                        ref_end: 2000,
                        sequence: String::new(),
                        path: vec!["H.chr1:1500-1600.0".to_string()],
                        read_names: HashSet::from(["r1".to_string(), "r2".to_string()]),
                    },
                ),
                (
                    1,
                    ParsedHaplotype {
                        hap_index: 1,
                        chromosome: "chr1".to_string(),
                        ref_start: 1000,
                        ref_end: 2000,
                        sequence: String::new(),
                        path: vec!["H.chr1:1500-1600.1".to_string()],
                        read_names: HashSet::from(["r3".to_string()]),
                    },
                ),
            ]),
        };
        let right = Segment {
            index: 1,
            prefix: "right".to_string(),
            ref_start: 1500,
            ref_end: 2500,
            haplotypes: HashMap::from([
                (
                    0,
                    ParsedHaplotype {
                        hap_index: 0,
                        chromosome: "chr1".to_string(),
                        ref_start: 1500,
                        ref_end: 2500,
                        sequence: String::new(),
                        path: vec!["H.chr1:1500-1600.0".to_string()],
                        read_names: HashSet::from(["r9".to_string()]),
                    },
                ),
                (
                    1,
                    ParsedHaplotype {
                        hap_index: 1,
                        chromosome: "chr1".to_string(),
                        ref_start: 1500,
                        ref_end: 2500,
                        sequence: String::new(),
                        path: vec!["H.chr1:1500-1600.1".to_string()],
                        read_names: HashSet::from(["r1".to_string(), "r2".to_string()]),
                    },
                ),
            ]),
        };

        let left_gfa = HashMap::from([
            (
                "H.chr1:1500-1600.0".to_string(),
                asm::NodeInfo {
                    seq: String::new(),
                    cigar: String::new(),
                    support_reads: 2,
                    allele_frequency: "0.5".to_string(),
                    read_names: "r1,r2".to_string(),
                    read_names_set: asm::parse_read_names("r1,r2"),
                    methyl_info: HashMap::new(),
                },
            ),
            (
                "H.chr1:1500-1600.1".to_string(),
                asm::NodeInfo {
                    seq: String::new(),
                    cigar: String::new(),
                    support_reads: 1,
                    allele_frequency: "0.5".to_string(),
                    read_names: "r3".to_string(),
                    read_names_set: asm::parse_read_names("r3"),
                    methyl_info: HashMap::new(),
                },
            ),
        ]);
        let right_gfa = HashMap::from([
            (
                "H.chr1:1500-1600.0".to_string(),
                asm::NodeInfo {
                    seq: String::new(),
                    cigar: String::new(),
                    support_reads: 1,
                    allele_frequency: "0.5".to_string(),
                    read_names: "r9".to_string(),
                    read_names_set: asm::parse_read_names("r9"),
                    methyl_info: HashMap::new(),
                },
            ),
            (
                "H.chr1:1500-1600.1".to_string(),
                asm::NodeInfo {
                    seq: String::new(),
                    cigar: String::new(),
                    support_reads: 2,
                    allele_frequency: "0.5".to_string(),
                    read_names: "r1,r2".to_string(),
                    read_names_set: asm::parse_read_names("r1,r2"),
                    methyl_info: HashMap::new(),
                },
            ),
        ]);

        let mapping =
            match_haplotypes_by_shared_reads(&left, &right, &left_gfa, &right_gfa, 2).unwrap();
        assert_eq!(mapping, vec![1, 0]);
    }
}
