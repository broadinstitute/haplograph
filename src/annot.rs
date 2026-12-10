//! Immuannot-style gene annotation of assemblies by exon alignment
//! (`haplograph dev-tools annot`).
//!
//! In segmental-duplication haplotypes (KIR gene expansions, RCCX / C4 modules, HLA-DRB
//! copies, class I fragment duplications) whole-gene alignments merge or skip copies.
//! Here each exon is aligned on its own and the hits are chained back into genes, so
//! every copy is called, including partial ones.
//!
//! 1. Templates: exon sequences per gene copy from annotated assemblies (Immuannot GTF,
//!    GFF3, or an annotation TSV with columns Contig Tool Category Spos Epos Info Strand
//!    Phase Attribute Gene Sample) plus their FASTA. Several haplotypes per gene give
//!    several allele templates; every gene that may be present should have templates,
//!    since paralogs compete for each locus.
//! 2. Alignment: embedded minimap2, all exon templates -> each assembly, secondaries kept
//!    (an exon is expected at every paralog / duplicate copy).
//! 3. Chaining: per gene, contig and strand, exon hits are chained in transcript order
//!    with template-derived exon spacing; chains are taken best-first, so tandem copies
//!    come out separately. Overlapping chains of different genes compete on score
//!    (aligned matches minus edits minus unaligned exon bases).
//! 4. Output: `{prefix}.annot.tsv` (same layout as the Immuannot annotation table, read by
//!    `scripts/hap_structure_plot.py`), `{prefix}.gtf`, `{prefix}.copies.tsv` (one row per
//!    copy: status, identity, hybrid exons, competitors) and `{prefix}.paf` (exon hits).
//!
//! Copy status: `gene` (complete), `partial` (< min_exon_frac of the exons), `hybrid`
//! (more than max_hybrid_exons exons best matched by another gene: a fusion gene or a
//! paralog without templates) and `low_identity` (< min_gene_identity to every template).

use anyhow::{anyhow, bail, Context, Result};
use flate2::read::MultiGzDecoder;
use log::{info, warn};
use minimap2::{Aligner, Strand};
use rayon::prelude::*;
use regex::Regex;
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};

pub const TOOL: &str = "exon_align";
const SEP: char = '|'; // template query names: gene|exon|template|pad_left|pad_right
const ANNOT_HEADER: &str =
    "Contig\tTool\tCategory\tSpos\tEpos\tInfo\tStrand\tPhase\tAttribute\tGene\tSample";

// --------------------------------------------------------------------------- //
// Options                                                                      //
// --------------------------------------------------------------------------- //

/// How the Sample column is filled for assembly contigs.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SampleFrom {
    /// Prefix before the first '#' (PanSN `HG002#1#ctg` -> `HG002`), else the file name.
    PanSN,
    /// The assembly file name without its FASTA extension.
    File,
}

impl std::str::FromStr for SampleFrom {
    type Err = anyhow::Error;
    fn from_str(s: &str) -> Result<Self> {
        match s.to_ascii_lowercase().as_str() {
            "pansn" => Ok(SampleFrom::PanSN),
            "file" => Ok(SampleFrom::File),
            _ => bail!("--sample-from must be 'pansn' or 'file', got '{s}'"),
        }
    }
}

/// Template construction options.
#[derive(Clone, Debug)]
pub struct TemplateParams {
    /// Restrict to these genes (allele suffix `*...` ignored).
    pub genes: Option<Vec<String>>,
    /// Annotation feature holding the exons: "exon" (Immuannot) or "CDS".
    pub feature: String,
    /// Exons shorter than this are padded with flanking sequence so minimap2 can seed them.
    pub min_query_len: i64,
    /// At most this many distinct allele templates per gene.
    pub max_templates_per_gene: usize,
    /// Exons shorter than this are left out.
    pub min_exon_len: i64,
}

impl Default for TemplateParams {
    fn default() -> Self {
        Self {
            genes: None,
            feature: "exon".into(),
            min_query_len: 50,
            max_templates_per_gene: 30,
            min_exon_len: 1,
        }
    }
}

/// Alignment, chaining and copy-calling options.
#[derive(Clone, Debug)]
pub struct AnnotParams {
    /// Minimum identity of an exon hit (matches / alignment block).
    pub min_identity: f64,
    /// Minimum fraction of the exon (and of the padded query) that must align.
    pub min_coverage: f64,
    /// Copies with fewer than this fraction of the gene's exons are "partial".
    pub min_exon_frac: f64,
    /// Copies below this identity to their best templates are "low_identity".
    pub min_gene_identity: f64,
    /// Copies with more exons than this best matched by another gene are "hybrid".
    pub max_hybrid_exons: Option<usize>,
    /// Consecutive exons may be at most slack x template distance + extra_gap apart.
    pub slack: f64,
    pub extra_gap: f64,
    /// Copies of different genes conflict above this shared fraction of exonic bases.
    pub max_overlap: f64,
    /// minimap2 -N: secondary hits kept per exon.
    pub max_hits: i32,
    pub sample_from: SampleFrom,
}

impl Default for AnnotParams {
    fn default() -> Self {
        Self {
            min_identity: 0.85,
            min_coverage: 0.8,
            min_exon_frac: 0.5,
            min_gene_identity: 0.93,
            max_hybrid_exons: Some(1),
            slack: 1.5,
            extra_gap: 3000.0,
            max_overlap: 0.3,
            max_hits: 5000,
            sample_from: SampleFrom::PanSN,
        }
    }
}

/// Everything `dev-tools annot` needs.
pub struct AnnotJob {
    /// Assemblies to annotate (may be empty: then only templates are built).
    pub assemblies: Vec<PathBuf>,
    /// Prebuilt template FASTA (`<fasta>.tsv` next to it).
    pub templates: Option<PathBuf>,
    /// Annotations to build templates from, and the FASTA(s) holding their contigs.
    pub annotations: Vec<PathBuf>,
    pub annotation_fastas: Vec<PathBuf>,
    /// Reuse an exon PAF (with cg:Z) instead of aligning.
    pub paf: Option<PathBuf>,
    pub output_prefix: String,
    pub template_params: TemplateParams,
    pub params: AnnotParams,
}

// --------------------------------------------------------------------------- //
// I/O helpers                                                                  //
// --------------------------------------------------------------------------- //

fn open_text(path: &Path) -> Result<Box<dyn BufRead>> {
    let f = File::open(path).with_context(|| format!("cannot open {}", path.display()))?;
    if path.extension().is_some_and(|e| e == "gz") {
        Ok(Box::new(BufReader::new(MultiGzDecoder::new(f))))
    } else {
        Ok(Box::new(BufReader::new(f)))
    }
}

fn create(path: &str) -> Result<BufWriter<File>> {
    if let Some(dir) = Path::new(path).parent() {
        if !dir.as_os_str().is_empty() {
            std::fs::create_dir_all(dir)?;
        }
    }
    Ok(BufWriter::new(
        File::create(path).with_context(|| format!("cannot write {path}"))?,
    ))
}

/// FASTA records in file order (name = first word of the header). `keep`: only these.
pub fn read_fasta(path: &Path, keep: Option<&HashSet<String>>) -> Result<Vec<(String, Vec<u8>)>> {
    let mut out: Vec<(String, Vec<u8>)> = Vec::new();
    let mut cur: Option<(String, Vec<u8>)> = None;
    for line in open_text(path)?.lines() {
        let line = line?;
        if let Some(h) = line.strip_prefix('>') {
            if let Some(rec) = cur.take() {
                out.push(rec);
            }
            let name = h.split_whitespace().next().unwrap_or("").to_string();
            if keep.is_none_or(|k| k.contains(&name)) {
                cur = Some((name, Vec::new()));
            }
        } else if let Some((_, seq)) = cur.as_mut() {
            seq.extend_from_slice(line.trim_end().as_bytes());
        }
    }
    if let Some(rec) = cur.take() {
        out.push(rec);
    }
    Ok(out)
}

fn fasta_names(path: &Path) -> Result<Vec<String>> {
    let mut out = Vec::new();
    for line in open_text(path)?.lines() {
        let line = line?;
        if let Some(h) = line.strip_prefix('>') {
            out.push(h.split_whitespace().next().unwrap_or("").to_string());
        }
    }
    Ok(out)
}

pub fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|&c| match c {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            b'N' => b'N',
            b'a' => b't',
            b'c' => b'g',
            b'g' => b'c',
            b't' => b'a',
            b'n' => b'n',
            x => x,
        })
        .collect()
}

/// File name without the given extension pattern.
fn file_stem(path: &Path, ext: &Regex) -> String {
    let base = path
        .file_name()
        .map(|s| s.to_string_lossy().to_string())
        .unwrap_or_default();
    ext.replace(&base, "").to_string()
}

/// Python-like float text (1.0 rather than 1) so tables match the Python tool.
fn pyf(x: f64) -> String {
    if x.is_finite() && x == x.trunc() {
        format!("{x:.1}")
    } else {
        format!("{x}")
    }
}

fn round_to(x: f64, digits: i32) -> f64 {
    let m = 10f64.powi(digits);
    (x * m).round() / m
}

// --------------------------------------------------------------------------- //
// Annotation input                                                             //
// --------------------------------------------------------------------------- //

/// One row of the Immuannot-like annotation table.
#[derive(Clone, Debug, Default)]
pub struct AnnotRow {
    pub contig: String,
    pub tool: String,
    pub category: String,
    pub spos: i64,
    pub epos: i64,
    pub info: String,
    pub strand: String,
    pub phase: String,
    pub attribute: String,
    pub gene: String,
    pub sample: String,
}

impl AnnotRow {
    fn base_gene(&self) -> &str {
        self.gene.split('*').next().unwrap_or("")
    }
}

/// Values of GTF (`key "v";`) / GFF3 (`key=v;`) attributes.
struct AttrParser {
    res: HashMap<&'static str, Regex>,
}

impl AttrParser {
    fn new() -> Self {
        let keys = [
            "gene_name",
            "gene",
            "Name",
            "product",
            "transcript_id",
            "Parent",
            "gene_id",
            "exon_number",
            "ID",
        ];
        let res = keys
            .iter()
            .map(|k| {
                let re = Regex::new(&format!(
                    r#"(?:^|;)\s*{}[ =]"?([^";]+)"?"#,
                    regex::escape(k)
                ))
                .expect("attribute regex");
                (*k, re)
            })
            .collect();
        Self { res }
    }

    fn get(&self, attr: &str, key: &str) -> Option<String> {
        self.res[key]
            .captures(attr)
            .map(|c| c.get(1).unwrap().as_str().to_string())
    }
}

/// Read an Immuannot GTF, a GFF3, or an annotation TSV (a header line with a `Contig`
/// column, e.g. a pandas DataFrame saved with to_csv(sep="\t"); CSV-style quoting of
/// the Attribute column is handled). Gene = gene_name / gene / Name / product; Sample =
/// PanSN prefix of the contig or the file name (a TSV's own Sample column wins).
pub fn read_annotation(path: &Path) -> Result<Vec<AnnotRow>> {
    let ap = AttrParser::new();
    let ext = Regex::new(r"\.(gtf|gff3?|tsv|txt)(\.gz)?$").unwrap();
    let stem = file_stem(path, &ext);
    let sample_of = |contig: &str| -> String {
        if contig.contains('#') {
            contig.split('#').next().unwrap().to_string()
        } else {
            stem.clone()
        }
    };
    let first = open_text(path)?
        .lines()
        .map_while(|l| l.ok())
        .find(|l| !l.starts_with('#') && !l.trim().is_empty())
        .unwrap_or_default();
    if first.split('\t').any(|c| c.trim_matches('"') == "Contig") {
        return read_annotation_table(path, &sample_of);
    }
    let mut rows = Vec::new();
    for line in open_text(path)?.lines() {
        let line = line?;
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 9 {
            continue;
        }
        let attribute = f[8].to_string();
        let gene = ["gene_name", "gene", "Name", "product"]
            .iter()
            .find_map(|k| ap.get(&attribute, k))
            .unwrap_or_default();
        rows.push(AnnotRow {
            contig: f[0].into(),
            tool: f[1].into(),
            category: f[2].into(),
            spos: f[3].parse().context("bad start")?,
            epos: f[4].parse().context("bad end")?,
            info: f[5].into(),
            strand: f[6].into(),
            phase: f[7].into(),
            sample: sample_of(f[0]),
            attribute,
            gene,
        });
    }
    Ok(rows)
}

/// Annotation table with a header (Contig, Tool, Category, Spos, Epos, Info, Strand,
/// Phase, Attribute, Gene, Sample; extra columns such as a pandas index are ignored).
fn read_annotation_table(path: &Path, sample_of: &dyn Fn(&str) -> String) -> Result<Vec<AnnotRow>> {
    let mut rd = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .flexible(true)
        .comment(Some(b'#'))
        .from_reader(open_text(path)?);
    let header: HashMap<String, usize> = rd
        .headers()?
        .iter()
        .enumerate()
        .map(|(j, c)| (c.to_string(), j))
        .collect();
    for need in ["Contig", "Category", "Spos", "Epos", "Strand", "Gene"] {
        if !header.contains_key(need) {
            bail!(
                "{}: annotation table has no '{need}' column",
                path.display()
            );
        }
    }
    let mut rows = Vec::new();
    for rec in rd.records() {
        let rec = rec?;
        let col = |name: &str| header.get(name).and_then(|&j| rec.get(j)).unwrap_or("");
        let contig = col("Contig").to_string();
        let sample = match col("Sample") {
            "" => sample_of(&contig),
            s => s.to_string(),
        };
        rows.push(AnnotRow {
            tool: col("Tool").into(),
            category: col("Category").into(),
            spos: col("Spos").parse().context("bad Spos")?,
            epos: col("Epos").parse().context("bad Epos")?,
            info: col("Info").into(),
            strand: col("Strand").into(),
            phase: col("Phase").into(),
            attribute: col("Attribute").into(),
            gene: col("Gene").into(),
            contig,
            sample,
        });
    }
    Ok(rows)
}

// --------------------------------------------------------------------------- //
// 1. Exon templates                                                            //
// --------------------------------------------------------------------------- //

#[derive(Clone, Debug)]
struct Transcript {
    gene: String,
    sample: String,
    contig: String,
    strand: String,
    copy: String,
    tid: String,
    exons: Vec<(i64, i64)>,
    numbers: Vec<Option<i64>>,
}

/// Per gene copy, its exon intervals in transcript order (the transcript with most
/// exons when a copy has several).
fn transcript_exons(rows: &[AnnotRow], feature: &str) -> Vec<Transcript> {
    let ap = AttrParser::new();
    // GFF3: CDS/exon Parent = mRNA ID, whose Parent is the gene copy
    let tx_gene: HashMap<String, Option<String>> = rows
        .iter()
        .filter(|r| r.category == "mRNA" || r.category == "transcript")
        .filter_map(|r| {
            ap.get(&r.attribute, "ID")
                .map(|id| (id, ap.get(&r.attribute, "Parent")))
        })
        .collect();

    let mut order: Vec<(String, String)> = Vec::new();
    let mut groups: HashMap<(String, String), Vec<&AnnotRow>> = HashMap::new();
    let mut copy_of: HashMap<(String, String), String> = HashMap::new();
    for r in rows.iter().filter(|r| r.category == feature) {
        let a = &r.attribute;
        let tid = ap
            .get(a, "transcript_id")
            .or_else(|| ap.get(a, "Parent"))
            .or_else(|| ap.get(a, "gene_id"))
            .unwrap_or_default();
        let key = (
            format!("{}:{}:{}", r.sample, r.contig, tid),
            r.base_gene().to_string(),
        );
        if !groups.contains_key(&key) {
            order.push(key.clone());
            let copy = ap.get(a, "gene_id").or_else(|| {
                let parent = ap.get(a, "Parent");
                match parent.as_ref().and_then(|p| tx_gene.get(p)) {
                    Some(g) => g.clone(),
                    None => parent,
                }
            });
            copy_of.insert(key.clone(), copy.unwrap_or_default());
        }
        groups.entry(key).or_default().push(r);
    }

    let mut best_order: Vec<(String, String, String, String)> = Vec::new();
    let mut best: HashMap<(String, String, String, String), Transcript> = HashMap::new();
    for key in order {
        let mut g = groups.remove(&key).unwrap();
        let strand = g[0].strand.clone();
        if strand == "-" {
            g.sort_by(|a, b| b.spos.cmp(&a.spos));
        } else {
            g.sort_by(|a, b| a.spos.cmp(&b.spos));
        }
        let numbers = g
            .iter()
            .map(|r| {
                ap.get(&r.attribute, "exon_number")
                    .filter(|n| !n.is_empty() && n.chars().all(|c| c.is_ascii_digit()))
                    .and_then(|n| n.parse().ok())
            })
            .collect();
        let t = Transcript {
            gene: key.1.clone(),
            sample: g[0].sample.clone(),
            contig: g[0].contig.clone(),
            strand,
            copy: copy_of[&key].clone(),
            tid: key.0.clone(),
            exons: g.iter().map(|r| (r.spos, r.epos)).collect(),
            numbers,
        };
        let bkey = (
            t.sample.clone(),
            t.contig.clone(),
            t.gene.clone(),
            if t.copy.is_empty() {
                t.tid.clone()
            } else {
                t.copy.clone()
            },
        );
        match best.get(&bkey) {
            None => {
                best_order.push(bkey.clone());
                best.insert(bkey, t);
            }
            Some(prev) if t.exons.len() > prev.exons.len() => {
                best.insert(bkey, t);
            }
            _ => {}
        }
    }
    best_order
        .into_iter()
        .map(|k| best.remove(&k).unwrap())
        .collect()
}

/// One exon template (a row of `<templates.fa>.tsv`).
#[derive(Clone, Debug)]
pub struct TemplateExon {
    pub query: String,
    pub gene: String,
    pub exon: i64,
    pub template: String,
    pub source: String,
    pub strand: String,
    pub start: i64,
    pub end: i64,
    pub exon_len: i64,
    pub pad_left: i64,
    pub pad_right: i64,
}

const TEMPLATE_HEADER: &str =
    "query\tgene\texon\ttemplate\tsource\tstrand\tstart\tend\texon_len\tpad_left\tpad_right";

/// Write one FASTA record per exon per template gene copy (transcript orientation) to
/// `out_fa`, and the template table to `<out_fa>.tsv`.
pub fn build_exon_templates(
    rows: &[AnnotRow],
    fastas: &[PathBuf],
    out_fa: &str,
    tp: &TemplateParams,
) -> Result<Vec<TemplateExon>> {
    let keep: Option<HashSet<String>> = tp.genes.as_ref().map(|g| {
        g.iter()
            .map(|x| x.split('*').next().unwrap().to_string())
            .collect()
    });
    let rows: Vec<AnnotRow> = rows
        .iter()
        .filter(|r| keep.as_ref().is_none_or(|k| k.contains(r.base_gene())))
        .cloned()
        .collect();
    let txs = transcript_exons(&rows, &tp.feature);
    if txs.is_empty() {
        bail!("No '{}' rows found for the requested genes.", tp.feature);
    }

    let need: HashSet<String> = txs.iter().map(|t| t.contig.clone()).collect();
    let mut seqs: HashMap<String, Vec<u8>> = HashMap::new();
    for p in fastas {
        let missing: HashSet<String> = need
            .difference(&seqs.keys().cloned().collect())
            .cloned()
            .collect();
        if missing.is_empty() {
            break;
        }
        for (n, s) in read_fasta(p, Some(&missing))? {
            seqs.insert(n, s.to_ascii_uppercase());
        }
    }
    let missing: Vec<&String> = need.iter().filter(|c| !seqs.contains_key(*c)).collect();
    if !missing.is_empty() {
        warn!(
            "{} annotated contigs not found in the FASTA(s), e.g. {:?}; their genes are skipped.",
            missing.len(),
            &missing[..missing.len().min(3)]
        );
    }

    let mut records: Vec<(String, Vec<u8>)> = Vec::new();
    let mut meta: Vec<TemplateExon> = Vec::new();
    let mut seen: HashMap<String, HashSet<Vec<Vec<u8>>>> = HashMap::new();
    let mut n_by_gene: HashMap<String, usize> = HashMap::new();
    for (k, t) in txs.iter().enumerate() {
        let Some(seq) = seqs.get(&t.contig) else {
            continue;
        };
        let len = seq.len() as i64;
        let rev = t.strand == "-";
        let exon_seqs: Vec<Vec<u8>> = t
            .exons
            .iter()
            .map(|&(s, e)| {
                let (a, b) = (
                    ((s - 1).max(0) as usize).min(seq.len()),
                    (e.max(0) as usize).min(seq.len()),
                );
                let x = if a < b {
                    seq[a..b].to_vec()
                } else {
                    Vec::new()
                };
                if rev {
                    revcomp(&x)
                } else {
                    x
                }
            })
            .collect();
        if exon_seqs.iter().any(|x| x.is_empty()) {
            continue;
        }
        let n_gene = n_by_gene.entry(t.gene.clone()).or_default();
        let seen_gene = seen.entry(t.gene.clone()).or_default();
        if seen_gene.contains(&exon_seqs) || *n_gene >= tp.max_templates_per_gene {
            continue;
        }
        seen_gene.insert(exon_seqs);
        *n_gene += 1;
        let nums: Vec<i64> = if t.numbers.iter().all(|n| n.is_some()) {
            t.numbers.iter().map(|n| n.unwrap()).collect()
        } else {
            (1..=t.exons.len() as i64).collect()
        };
        let tid = format!("T{k}");
        for (&(s, e), &num) in t.exons.iter().zip(&nums) {
            let l = e - s + 1;
            if l < tp.min_exon_len {
                continue;
            }
            let pad = ((tp.min_query_len - l + 1) / 2).max(0);
            let (lo, hi) = ((s - pad).max(1), (e + pad).min(len));
            let mut q = seq[(lo - 1) as usize..hi as usize].to_vec();
            let (mut pl, mut pr) = (s - lo, hi - e);
            if rev {
                q = revcomp(&q);
                std::mem::swap(&mut pl, &mut pr);
            }
            let name = format!("{}{SEP}{num}{SEP}{tid}{SEP}{pl}{SEP}{pr}", t.gene);
            meta.push(TemplateExon {
                query: name.clone(),
                gene: t.gene.clone(),
                exon: num,
                template: tid.clone(),
                source: format!("{}:{}:{}", t.sample, t.contig, t.exons[0].0),
                strand: t.strand.clone(),
                start: s,
                end: e,
                exon_len: l,
                pad_left: pl,
                pad_right: pr,
            });
            records.push((name, q));
        }
    }

    let mut fa = create(out_fa)?;
    for (n, q) in &records {
        writeln!(fa, ">{n}")?;
        fa.write_all(q)?;
        writeln!(fa)?;
    }
    let mut tsv = create(&format!("{out_fa}.tsv"))?;
    writeln!(tsv, "{TEMPLATE_HEADER}")?;
    for m in &meta {
        writeln!(
            tsv,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            m.query,
            m.gene,
            m.exon,
            m.template,
            m.source,
            m.strand,
            m.start,
            m.end,
            m.exon_len,
            m.pad_left,
            m.pad_right
        )?;
    }
    let genes: HashSet<&String> = meta.iter().map(|m| &m.gene).collect();
    let tmpls: HashSet<&String> = meta.iter().map(|m| &m.template).collect();
    info!(
        "Wrote {} exon templates for {} genes ({} gene copies) to {out_fa}",
        records.len(),
        genes.len(),
        tmpls.len()
    );
    Ok(meta)
}

/// Template table written next to a template FASTA (`<fasta>.tsv`, or the .tsv itself).
pub fn load_templates(path: &Path) -> Result<Vec<TemplateExon>> {
    let p = path.to_string_lossy();
    let tsv = if p.ends_with(".tsv") {
        p.to_string()
    } else {
        format!("{p}.tsv")
    };
    let mut out = Vec::new();
    let mut col: HashMap<String, usize> = HashMap::new();
    for (i, line) in open_text(Path::new(&tsv))?.lines().enumerate() {
        let line = line?;
        let f: Vec<&str> = line.split('\t').collect();
        if i == 0 {
            col = f
                .iter()
                .enumerate()
                .map(|(j, c)| (c.to_string(), j))
                .collect();
            continue;
        }
        let g = |k: &str| -> Result<&str> {
            col.get(k)
                .and_then(|&j| f.get(j).copied())
                .ok_or_else(|| anyhow!("{tsv}: missing column {k}"))
        };
        let n = |k: &str| -> Result<i64> { Ok(g(k)?.parse()?) };
        out.push(TemplateExon {
            query: g("query")?.into(),
            gene: g("gene")?.into(),
            exon: n("exon")?,
            template: g("template")?.into(),
            source: g("source")?.into(),
            strand: g("strand")?.into(),
            start: n("start")?,
            end: n("end")?,
            exon_len: n("exon_len")?,
            pad_left: n("pad_left")?,
            pad_right: n("pad_right")?,
        });
    }
    Ok(out)
}

/// Per gene: exon numbers, exon lengths (max over templates), the largest template
/// distance between any two exons (intron-span limit) and the template span.
#[derive(Clone, Debug)]
struct GeneModel {
    exons: Vec<i64>,
    exon_len: HashMap<i64, i64>,
    dist: HashMap<(i64, i64), i64>,
    span: i64,
}

fn gene_models(meta: &[TemplateExon]) -> HashMap<String, GeneModel> {
    let mut by_gene: HashMap<&str, HashMap<&str, Vec<&TemplateExon>>> = HashMap::new();
    for m in meta {
        by_gene
            .entry(&m.gene)
            .or_default()
            .entry(&m.template)
            .or_default()
            .push(m);
    }
    let mut models = HashMap::new();
    for (gene, tmpls) in by_gene {
        let mut exon_len: HashMap<i64, i64> = HashMap::new();
        let mut dist: HashMap<(i64, i64), i64> = HashMap::new();
        let mut span = 0;
        for t in tmpls.values() {
            let mut t = t.clone();
            t.sort_by_key(|m| m.exon);
            let plus = t[0].strand != "-";
            for m in &t {
                let e = exon_len.entry(m.exon).or_insert(m.exon_len);
                *e = (*e).max(m.exon_len);
            }
            for a in 0..t.len() {
                for b in a + 1..t.len() {
                    let gap = if plus {
                        t[b].start - t[a].end
                    } else {
                        t[a].start - t[b].end
                    };
                    let d = dist.entry((t[a].exon, t[b].exon)).or_insert(0);
                    *d = (*d).max(gap);
                }
            }
            let lo = t.iter().map(|m| m.start).min().unwrap();
            let hi = t.iter().map(|m| m.end).max().unwrap();
            span = span.max(hi - lo);
        }
        let mut exons: Vec<i64> = exon_len.keys().copied().collect();
        exons.sort();
        models.insert(
            gene.to_string(),
            GeneModel {
                exons,
                exon_len,
                dist,
                span,
            },
        );
    }
    models
}

// --------------------------------------------------------------------------- //
// 2. Alignment                                                                 //
// --------------------------------------------------------------------------- //

/// One alignment of an exon template, as in a PAF line with cg:Z.
#[derive(Clone, Debug)]
pub struct RawHit {
    pub qname: String,
    pub qlen: i64,
    pub qs: i64,
    pub qe: i64,
    pub plus: bool,
    pub tname: String,
    pub tlen: i64,
    pub ts: i64,
    pub te: i64,
    pub matches: i64,
    pub block: i64,
    pub mapq: u32,
    pub primary: bool,
    pub cigar: Option<Vec<(u32, char)>>,
}

impl RawHit {
    fn paf_line(&self) -> String {
        let cg = self
            .cigar
            .as_ref()
            .map(|c| {
                c.iter()
                    .map(|(n, op)| format!("{n}{op}"))
                    .collect::<String>()
            })
            .unwrap_or_default();
        format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\ttp:A:{}\tcg:Z:{}",
            self.qname,
            self.qlen,
            self.qs,
            self.qe,
            if self.plus { '+' } else { '-' },
            self.tname,
            self.tlen,
            self.ts,
            self.te,
            self.matches,
            self.block,
            self.mapq,
            if self.primary { 'P' } else { 'S' },
            cg
        )
    }
}

fn parse_cigar(s: &str) -> Option<Vec<(u32, char)>> {
    let mut out = Vec::new();
    let mut n: u32 = 0;
    for c in s.chars() {
        if let Some(d) = c.to_digit(10) {
            n = n * 10 + d;
        } else {
            out.push((n, c));
            n = 0;
        }
    }
    Some(out)
}

/// Read exon hits from a PAF written by minimap2 -c (or by this tool).
pub fn read_paf(path: &Path) -> Result<Vec<RawHit>> {
    let mut out = Vec::new();
    for line in open_text(path)?.lines() {
        let line = line?;
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 12 {
            continue;
        }
        let n = |i: usize| -> Result<i64> { Ok(f[i].parse()?) };
        out.push(RawHit {
            qname: f[0].into(),
            qlen: n(1)?,
            qs: n(2)?,
            qe: n(3)?,
            plus: f[4] == "+",
            tname: f[5].into(),
            tlen: n(6)?,
            ts: n(7)?,
            te: n(8)?,
            matches: n(9)?,
            block: n(10)?,
            mapq: f[11].parse().unwrap_or(0),
            primary: !f[12..].contains(&"tp:A:S"),
            cigar: f[12..]
                .iter()
                .find_map(|x| x.strip_prefix("cg:Z:"))
                .and_then(parse_cigar),
        });
    }
    Ok(out)
}

/// Align every exon template to one assembly with the embedded minimap2, keeping all
/// secondary hits. Small k/w so ~50 bp exons seed; repetitive-minimizer filtering off
/// (a multigene family's exons are repetitive by design).
pub fn align_exons(
    queries: &[(String, Vec<u8>)],
    assembly: &Path,
    max_hits: i32,
) -> Result<Vec<RawHit>> {
    let mut b = Aligner::builder();
    b.idxopt.k = 15;
    b.idxopt.w = 5;
    b.mapopt.a = 2;
    b.mapopt.b = 4;
    b.mapopt.q = 4;
    b.mapopt.q2 = 24;
    b.mapopt.e = 2;
    b.mapopt.e2 = 1;
    b.mapopt.min_dp_max = 40;
    b.mapopt.min_chain_score = 20;
    b.mapopt.min_cnt = 2;
    b.mapopt.bw = 500;
    b.mapopt.best_n = max_hits;
    b.mapopt.pri_ratio = 0.2;
    b.mapopt.mid_occ = 1_000_000;
    let aligner = b
        .with_index_threads(rayon::current_num_threads())
        .with_cigar()
        .with_index(assembly, None)
        .map_err(|e| anyhow!("minimap2 index of {}: {e}", assembly.display()))?;
    const OPS: &[u8] = b"MIDNSHP=X";
    let hits: Vec<Vec<RawHit>> = queries
        .par_iter()
        .map(|(name, seq)| -> Result<Vec<RawHit>> {
            let maps = aligner
                .map(seq, false, false, None, None, Some(name.as_bytes()))
                .map_err(|e| anyhow!("minimap2 failed on {name}: {e}"))?;
            Ok(maps
                .into_iter()
                .map(|m| RawHit {
                    qname: name.clone(),
                    qlen: seq.len() as i64,
                    qs: m.query_start as i64,
                    qe: m.query_end as i64,
                    plus: m.strand == Strand::Forward,
                    tname: m
                        .target_name
                        .as_ref()
                        .map(|s| s.to_string())
                        .unwrap_or_default(),
                    tlen: m.target_len as i64,
                    ts: m.target_start as i64,
                    te: m.target_end as i64,
                    matches: m.match_len as i64,
                    block: m.block_len as i64,
                    mapq: m.mapq,
                    primary: m.is_primary,
                    cigar: m.alignment.and_then(|a| a.cigar).map(|c| {
                        c.into_iter()
                            .map(|(n, op)| (n, *OPS.get(op as usize).unwrap_or(&b'?') as char))
                            .collect()
                    }),
                })
                .collect())
        })
        .collect::<Result<_>>()?;
    Ok(hits.into_iter().flatten().collect())
}

/// Target interval [x, y) aligned to query interval [a, b) (forward query coordinates),
/// clipped to the aligned part; None if they don't overlap.
fn project(
    cigar: &[(u32, char)],
    plus: bool,
    qs: i64,
    qe: i64,
    ts: i64,
    a: i64,
    b: i64,
) -> Option<(i64, i64)> {
    let (a, b) = (a.max(qs), b.min(qe));
    if a >= b {
        return None;
    }
    let mut t = ts;
    let mut q = if plus { qs } else { qe };
    let (mut lo, mut hi) = (None, None);
    for &(n, op) in cigar {
        let n = n as i64;
        match op {
            'M' | '=' | 'X' => {
                let (i0, i1) = if plus {
                    (a.max(q) - q, b.min(q + n) - q - 1) // query q+i in [a, b)
                } else {
                    ((q - b).max(0), (q - a - 1).min(n - 1)) // query q-1-i in [a, b)
                };
                let (i0, i1) = (i0.max(0), i1.min(n - 1));
                if i0 <= i1 {
                    lo.get_or_insert(t + i0);
                    hi = Some(t + i1 + 1);
                }
                t += n;
                q += if plus { n } else { -n };
            }
            'I' => q += if plus { n } else { -n },
            'D' | 'N' => t += n,
            _ => {}
        }
    }
    lo.zip(hi)
}

/// One exon hit with the exon's own target interval (pads removed).
#[derive(Clone, Debug)]
pub struct ExonHit {
    pub contig: String,
    pub start: i64,
    pub end: i64,
    pub plus: bool,
    pub gene: String,
    pub exon: i64,
    pub template: String,
    pub matches: i64,
    pub block: i64,
    pub identity: f64,
    pub score: f64,
    pub sample: String,
}

/// Filter raw alignments to exon hits: identity, query and exon coverage; score =
/// matches - 2 x edits - 2 x unaligned query bases.
fn to_exon_hits(
    raw: &[RawHit],
    p: &AnnotParams,
    sample_of: &HashMap<String, String>,
) -> Vec<ExonHit> {
    raw.par_iter()
        .filter_map(|r| {
            let cov = (r.qe - r.qs) as f64 / r.qlen as f64;
            let ident = if r.block > 0 {
                r.matches as f64 / r.block as f64
            } else {
                0.0
            };
            if cov < p.min_coverage || ident < p.min_identity {
                return None;
            }
            let mut parts = r.qname.rsplitn(5, SEP);
            let pr: i64 = parts.next()?.parse().ok()?;
            let pl: i64 = parts.next()?.parse().ok()?;
            let template = parts.next()?.to_string();
            let exon: i64 = parts.next()?.parse().ok()?;
            let gene = parts.next()?.to_string();
            let (xs, xe) = if pl > 0 || pr > 0 {
                project(r.cigar.as_ref()?, r.plus, r.qs, r.qe, r.ts, pl, r.qlen - pr)?
            } else {
                (r.ts, r.te)
            };
            let ex_len = r.qlen - pl - pr;
            let ex_cov = (r.qe.min(r.qlen - pr) - r.qs.max(pl)) as f64 / ex_len as f64;
            if ex_cov < p.min_coverage {
                return None;
            }
            let edits = r.block - r.matches;
            let score = (r.matches - 2 * edits - 2 * (r.qlen - (r.qe - r.qs))) as f64;
            let sample = sample_of
                .get(&r.tname)
                .cloned()
                .unwrap_or_else(|| r.tname.split('#').next().unwrap_or("").to_string());
            Some(ExonHit {
                contig: r.tname.clone(),
                start: xs,
                end: xe,
                plus: r.plus,
                gene,
                exon,
                template,
                matches: r.matches,
                block: r.block,
                identity: ident,
                score,
                sample,
            })
        })
        .collect()
}

// --------------------------------------------------------------------------- //
// 3. Chaining exon hits into gene copies                                       //
// --------------------------------------------------------------------------- //

/// (contig, gene, exon, plus strand)
type ExonLocus<'a> = (&'a str, &'a str, i64, bool);

/// Per gene / exon / contig / strand keep the best-scoring hit at each locus.
fn dedup_hits(hits: Vec<ExonHit>) -> Vec<ExonHit> {
    let mut idx: Vec<usize> = (0..hits.len()).collect();
    idx.sort_by(|&a, &b| hits[b].score.total_cmp(&hits[a].score));
    let mut taken: HashMap<ExonLocus, Vec<(i64, i64)>> = HashMap::new();
    let mut keep = Vec::new();
    for i in idx {
        let h = &hits[i];
        let t = taken
            .entry((h.contig.as_str(), h.gene.as_str(), h.exon, h.plus))
            .or_default();
        let (s, e) = (h.start, h.end);
        if t.iter()
            .any(|&(ts, te)| (e.min(te) - s.max(ts)) as f64 > 0.5 * (e - s).min(te - ts) as f64)
        {
            continue;
        }
        t.push((s, e));
        keep.push(i);
    }
    let mut hits: Vec<Option<ExonHit>> = hits.into_iter().map(Some).collect();
    keep.into_iter().map(|i| hits[i].take().unwrap()).collect()
}

#[derive(Clone, Debug)]
struct Chain {
    contig: String,
    gene: String,
    plus: bool,
    start: i64,
    end: i64,
    score: f64,
    hits: Vec<usize>,
    n_exons: usize,
    n_model: usize,
}

/// Best-first exon chains for one gene on one contig + strand (`ids` index `hits`).
///
/// Chain score = sum of hit scores - bases of the gene's exons not in the chain.
/// Consecutive hits must follow transcript order and sit no further apart than
/// slack x the template distance between those exons + extra_gap, which is what keeps
/// tandem duplicates apart.
fn chains_one(
    hits: &[ExonHit],
    ids: &[usize],
    m: &GeneModel,
    p: &AnnotParams,
    min_exons: usize,
) -> Vec<Chain> {
    let n_ex = m.exons.len();
    let pos: HashMap<i64, usize> = m.exons.iter().enumerate().map(|(i, &x)| (x, i)).collect();
    let mut cum = vec![0.0; n_ex + 1];
    for (i, x) in m.exons.iter().enumerate() {
        cum[i + 1] = cum[i] + m.exon_len[x] as f64;
    }
    let total = cum[n_ex];
    let mut gapmax = vec![vec![-1.0; n_ex]; n_ex];
    let mut between = vec![vec![0.0; n_ex]; n_ex];
    for a in 0..n_ex {
        for b in a + 1..n_ex {
            let d = *m.dist.get(&(m.exons[a], m.exons[b])).unwrap_or(&m.span) as f64;
            gapmax[a][b] = p.slack * d + p.extra_gap;
            between[a][b] = cum[b] - cum[a + 1];
        }
    }

    let mut ids = ids.to_vec();
    ids.sort_by_key(|&i| (hits[i].start, hits[i].end));
    let n = ids.len();
    let plus = hits[ids[0]].plus;
    let s: Vec<i64> = ids.iter().map(|&i| hits[i].start).collect();
    let e: Vec<i64> = ids.iter().map(|&i| hits[i].end).collect();
    let px: Vec<usize> = ids.iter().map(|&i| pos[&hits[i].exon]).collect();
    let sc: Vec<f64> = ids.iter().map(|&i| hits[i].score).collect();
    let lead: Vec<f64> = px
        .iter()
        .map(|&k| if plus { cum[k] } else { total - cum[k + 1] })
        .collect();
    let trail: Vec<f64> = px
        .iter()
        .map(|&k| if plus { total - cum[k + 1] } else { cum[k] })
        .collect();
    // feasibility / skip penalty of the transition i -> j (i before j on the contig)
    let link = |i: usize, j: usize| -> Option<f64> {
        let gap = (s[j] - e[i]) as f64;
        if gap < -10.0 {
            return None;
        }
        let (a, b) = if plus { (px[i], px[j]) } else { (px[j], px[i]) };
        if a >= b || gap > gapmax[a][b] {
            return None;
        }
        Some(between[a][b])
    };

    let mut alive = vec![true; n];
    let mut chains = Vec::new();
    while alive.iter().any(|&x| x) {
        let mut f = vec![f64::NEG_INFINITY; n];
        let mut back = vec![usize::MAX; n];
        for j in 0..n {
            if !alive[j] {
                continue;
            }
            f[j] = sc[j] - lead[j];
            let mut best: Option<(f64, usize)> = None;
            for i in 0..j {
                if !alive[i] {
                    continue;
                }
                if let Some(pen) = link(i, j) {
                    let v = f[i] - pen + sc[j];
                    if best.is_none_or(|(bv, _)| v > bv) {
                        best = Some((v, i));
                    }
                }
            }
            if let Some((v, i)) = best {
                if v > f[j] {
                    f[j] = v;
                    back[j] = i;
                }
            }
        }
        let mut end = usize::MAX;
        let mut fin = f64::NEG_INFINITY;
        for j in 0..n {
            if alive[j] && (end == usize::MAX || f[j] - trail[j] > fin) {
                fin = f[j] - trail[j];
                end = j;
            }
        }
        let mut path = vec![end];
        while back[*path.last().unwrap()] != usize::MAX {
            path.push(back[*path.last().unwrap()]);
        }
        path.reverse();
        // retire this chain's hits and any other hit of this gene inside its exons
        for k in 0..n {
            if alive[k]
                && path
                    .iter()
                    .any(|&q| k == q || e[k].min(e[q]) - s[k].max(s[q]) > 0)
            {
                alive[k] = false;
            }
        }
        if path.len() < min_exons {
            continue;
        }
        let h0 = &hits[ids[path[0]]];
        chains.push(Chain {
            contig: h0.contig.clone(),
            gene: h0.gene.clone(),
            plus,
            start: path.iter().map(|&q| s[q]).min().unwrap(),
            end: path.iter().map(|&q| e[q]).max().unwrap(),
            score: fin,
            hits: path.iter().map(|&q| ids[q]).collect(),
            n_exons: path.len(),
            n_model: n_ex,
        });
    }
    chains
}

/// One called gene copy (a row of `{prefix}.copies.tsv`).
#[derive(Clone, Debug)]
pub struct GeneCopy {
    pub copy_id: String,
    pub sample: String,
    pub contig: String,
    pub gene: String,
    pub start: i64,
    pub end: i64,
    pub plus: bool,
    pub n_exons: usize,
    pub n_model: usize,
    pub status: &'static str,
    pub complete: bool,
    pub identity: f64,
    pub score: f64,
    pub exons: String,
    pub hybrid_exons: String,
    pub competitors: String,
}

/// One aligned exon of a called copy.
#[derive(Clone, Debug)]
pub struct CopyExon {
    pub copy_id: String,
    pub contig: String,
    pub gene: String,
    pub exon: i64,
    pub start: i64,
    pub end: i64,
    pub plus: bool,
    pub identity: f64,
    pub template: String,
    pub sample: String,
}

/// Chain exon hits into gene copies and resolve paralogs competing for one locus.
pub fn call_gene_copies(
    hits: Vec<ExonHit>,
    meta: &[TemplateExon],
    p: &AnnotParams,
) -> (Vec<GeneCopy>, Vec<CopyExon>) {
    let models = gene_models(meta);
    let h = dedup_hits(
        hits.into_iter()
            .filter(|x| models.contains_key(&x.gene))
            .collect(),
    );

    let mut order: Vec<(&str, &str, bool)> = Vec::new();
    let mut groups: HashMap<(&str, &str, bool), Vec<usize>> = HashMap::new();
    for (i, x) in h.iter().enumerate() {
        let key = (x.contig.as_str(), x.gene.as_str(), x.plus);
        groups
            .entry(key)
            .or_insert_with(|| {
                order.push(key);
                Vec::new()
            })
            .push(i);
    }
    let mut chains: Vec<Chain> = order
        .par_iter()
        .flat_map_iter(|key| {
            let m = &models[key.1];
            chains_one(&h, &groups[key], m, p, m.exons.len().min(2))
        })
        .collect();

    // paralog competition, best first
    chains.sort_by(|a, b| b.score.total_cmp(&a.score));
    let mut competitors: Vec<Vec<String>> = vec![Vec::new(); chains.len()];
    let mut accepted: HashMap<&str, Vec<usize>> = HashMap::new();
    let mut out: Vec<usize> = Vec::new();
    let ivs =
        |c: &Chain| -> Vec<(i64, i64)> { c.hits.iter().map(|&i| (h[i].start, h[i].end)).collect() };
    for ci in 0..chains.len() {
        let c = &chains[ci];
        let iv = ivs(c);
        let bases: i64 = iv.iter().map(|(s, e)| e - s).sum();
        let mut clash = None;
        for &c2i in accepted.get(c.contig.as_str()).into_iter().flatten() {
            let c2 = &chains[c2i];
            if c2.end < c.start || c.end < c2.start {
                continue;
            }
            let iv2 = ivs(c2);
            let ov: i64 = iv
                .iter()
                .flat_map(|&(s, e)| {
                    iv2.iter()
                        .map(move |&(s2, e2)| (e.min(e2) - s.max(s2)).max(0))
                })
                .sum();
            let b2: i64 = iv2.iter().map(|(s, e)| e - s).sum();
            if ov as f64 > p.max_overlap * bases.min(b2) as f64 {
                clash = Some(c2i);
                break;
            }
        }
        match clash {
            Some(c2i) => competitors[c2i].push(format!("{}:{:.0}", c.gene, c.score)),
            None => {
                accepted.entry(c.contig.as_str()).or_default().push(ci);
                out.push(ci);
            }
        }
    }

    // per-exon best gene among all hits at that locus -> hybrid / fusion hint
    let mut by_contig: HashMap<&str, Vec<usize>> = HashMap::new();
    for (i, x) in h.iter().enumerate() {
        by_contig.entry(x.contig.as_str()).or_default().push(i);
    }
    for v in by_contig.values_mut() {
        v.sort_by_key(|&i| h[i].start);
    }
    out.sort_by(|&a, &b| {
        (chains[a].contig.as_str(), chains[a].start)
            .cmp(&(chains[b].contig.as_str(), chains[b].start))
    });

    let mut copies = Vec::new();
    let mut exon_rows = Vec::new();
    for (k, &ci) in out.iter().enumerate() {
        let c = &chains[ci];
        let copy_id = format!("XG{:06}", k + 1);
        let mut sel = c.hits.clone();
        sel.sort_by_key(|&i| h[i].start);
        let ident = sel.iter().map(|&i| h[i].matches).sum::<i64>() as f64
            / sel.iter().map(|&i| h[i].block).sum::<i64>() as f64;
        let mut other = Vec::new();
        for &i in &sel {
            let r = &h[i];
            let hc = &by_contig[r.contig.as_str()];
            let i0 = hc.partition_point(|&j| h[j].start < r.start - 5000);
            let i1 = hc.partition_point(|&j| h[j].start < r.end);
            let mut best: Option<&ExonHit> = None;
            for &j in &hc[i0..i1] {
                let x = &h[j];
                if x.end > r.start
                    && x.plus == r.plus
                    && best.is_none_or(|b| x.identity > b.identity)
                {
                    best = Some(x);
                }
            }
            if let Some(b) = best {
                if b.gene != c.gene && b.identity > r.identity + 0.005 {
                    other.push(format!("e{}:{}", r.exon, b.gene));
                }
            }
            exon_rows.push(CopyExon {
                copy_id: copy_id.clone(),
                contig: c.contig.clone(),
                gene: c.gene.clone(),
                exon: r.exon,
                start: r.start,
                end: r.end,
                plus: c.plus,
                identity: round_to(r.identity, 4),
                template: r.template.clone(),
                sample: r.sample.clone(),
            });
        }
        let complete = c.n_exons as f64 >= (p.min_exon_frac * c.n_model as f64).ceil().max(1.0);
        let hybrid = p.max_hybrid_exons.is_some_and(|mx| other.len() > mx);
        let status = if ident < p.min_gene_identity {
            "low_identity"
        } else if hybrid {
            "hybrid"
        } else if complete {
            "gene"
        } else {
            "partial"
        };
        copies.push(GeneCopy {
            copy_id,
            sample: h[sel[0]].sample.clone(),
            contig: c.contig.clone(),
            gene: c.gene.clone(),
            start: c.start,
            end: c.end,
            plus: c.plus,
            n_exons: c.n_exons,
            n_model: c.n_model,
            status,
            complete,
            identity: round_to(ident, 4),
            score: round_to(c.score, 1),
            exons: sel
                .iter()
                .map(|&i| h[i].exon.to_string())
                .collect::<Vec<_>>()
                .join(","),
            hybrid_exons: other.join(";"),
            competitors: competitors[ci].join(";"),
        });
    }
    (copies, exon_rows)
}

// --------------------------------------------------------------------------- //
// 4. Output                                                                    //
// --------------------------------------------------------------------------- //

fn strand_char(plus: bool) -> &'static str {
    if plus {
        "+"
    } else {
        "-"
    }
}

/// Copies + exons -> Immuannot-like rows (1-based inclusive). Category: the copy status
/// (gene / partial / hybrid / low_identity) and one "exon" row per aligned exon.
pub fn copies_to_annotation(copies: &[GeneCopy], exons: &[CopyExon]) -> Vec<AnnotRow> {
    let mut rows = Vec::with_capacity(copies.len() + exons.len());
    for c in copies {
        let mut attr = format!(
            "gene_id \"{}\"; gene_name \"{}\"; exons \"{}/{}\"; identity {}; score {}",
            c.copy_id,
            c.gene,
            c.n_exons,
            c.n_model,
            pyf(c.identity),
            pyf(c.score)
        );
        if !c.hybrid_exons.is_empty() {
            attr.push_str(&format!("; hybrid_exons \"{}\"", c.hybrid_exons));
        }
        rows.push(AnnotRow {
            contig: c.contig.clone(),
            tool: TOOL.into(),
            category: c.status.into(),
            spos: c.start + 1,
            epos: c.end,
            info: ".".into(),
            strand: strand_char(c.plus).into(),
            phase: ".".into(),
            attribute: attr,
            gene: c.gene.clone(),
            sample: c.sample.clone(),
        });
    }
    for e in exons {
        rows.push(AnnotRow {
            contig: e.contig.clone(),
            tool: TOOL.into(),
            category: "exon".into(),
            spos: e.start + 1,
            epos: e.end,
            info: ".".into(),
            strand: strand_char(e.plus).into(),
            phase: ".".into(),
            attribute: format!(
                "gene_id \"{}\"; gene_name \"{}\"; exon_number \"{}\"; identity {}; template \"{}\"",
                e.copy_id,
                e.gene,
                e.exon,
                pyf(e.identity),
                e.template
            ),
            gene: e.gene.clone(),
            sample: e.sample.clone(),
        });
    }
    rows.sort_by(|a, b| {
        (&a.sample, &a.contig, a.spos, &a.category).cmp(&(
            &b.sample,
            &b.contig,
            b.spos,
            &b.category,
        ))
    });
    rows
}

fn write_outputs(prefix: &str, rows: &[AnnotRow], copies: &[GeneCopy]) -> Result<()> {
    let mut tsv = create(&format!("{prefix}.annot.tsv"))?;
    let mut gtf = create(&format!("{prefix}.gtf"))?;
    writeln!(tsv, "{ANNOT_HEADER}")?;
    for r in rows {
        let nine = format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            r.contig, r.tool, r.category, r.spos, r.epos, r.info, r.strand, r.phase, r.attribute
        );
        writeln!(tsv, "{nine}\t{}\t{}", r.gene, r.sample)?;
        writeln!(gtf, "{nine}")?;
    }
    let mut ct = create(&format!("{prefix}.copies.tsv"))?;
    writeln!(
        ct,
        "copy_id\tsample\tcontig\tgene\tstart\tend\tstrand\tn_exons\tn_model\tstatus\tcomplete\t\
         identity\tscore\texons\thybrid_exons\tcompetitors"
    )?;
    for c in copies {
        writeln!(
            ct,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            c.copy_id,
            c.sample,
            c.contig,
            c.gene,
            c.start,
            c.end,
            strand_char(c.plus),
            c.n_exons,
            c.n_model,
            c.status,
            if c.complete { "True" } else { "False" },
            pyf(c.identity),
            pyf(c.score),
            c.exons,
            c.hybrid_exons,
            c.competitors
        )?;
    }
    Ok(())
}

/// {contig: sample} for the assemblies.
fn sample_map(assemblies: &[PathBuf], how: SampleFrom) -> Result<HashMap<String, String>> {
    let ext = Regex::new(r"\.(fa|fasta|fna)(\.gz)?$").unwrap();
    let mut out = HashMap::new();
    for p in assemblies {
        let stem = file_stem(p, &ext);
        for c in fasta_names(p)? {
            let s = match how {
                SampleFrom::File => stem.clone(),
                SampleFrom::PanSN if c.contains('#') => c.split('#').next().unwrap().to_string(),
                SampleFrom::PanSN => stem.clone(),
            };
            out.insert(c, s);
        }
    }
    Ok(out)
}

/// Annotate assemblies by exon alignment; returns (annotation rows, gene copies).
pub fn annotate(
    assemblies: &[PathBuf],
    queries: &[(String, Vec<u8>)],
    meta: &[TemplateExon],
    paf: Option<&Path>,
    out_prefix: &str,
    p: &AnnotParams,
) -> Result<(Vec<AnnotRow>, Vec<GeneCopy>)> {
    let raw = match paf {
        Some(path) => {
            info!("Reading exon hits from {}", path.display());
            read_paf(path)?
        }
        None => {
            let mut raw = Vec::new();
            let mut w = create(&format!("{out_prefix}.paf"))?;
            for asm in assemblies {
                info!(
                    "Aligning {} exon templates to {}",
                    queries.len(),
                    asm.display()
                );
                let hits = align_exons(queries, asm, p.max_hits)?;
                for x in &hits {
                    writeln!(w, "{}", x.paf_line())?;
                }
                raw.extend(hits);
            }
            raw
        }
    };
    let smap = sample_map(assemblies, p.sample_from)?;
    let hits = to_exon_hits(&raw, p, &smap);
    let n_hits = hits.len();
    let (copies, exons) = call_gene_copies(hits, meta, p);
    let rows = copies_to_annotation(&copies, &exons);
    let count = |s: &str| copies.iter().filter(|c| c.status == s).count();
    let contigs: HashSet<&String> = copies.iter().map(|c| &c.contig).collect();
    info!(
        "{} gene copies (+{} partial, {} hybrid, {} low-identity) on {} contigs from {} exon hits",
        count("gene"),
        count("partial"),
        count("hybrid"),
        count("low_identity"),
        contigs.len(),
        n_hits
    );
    write_outputs(out_prefix, &rows, &copies)?;
    Ok((rows, copies))
}

/// `dev-tools annot`: build templates if annotations are given, then annotate.
pub fn start(job: &AnnotJob) -> Result<()> {
    let (tmpl_fa, meta) = if let Some(t) = &job.templates {
        let mut meta = load_templates(t)?;
        if let Some(g) = &job.template_params.genes {
            let keep: HashSet<&str> = g.iter().map(|x| x.split('*').next().unwrap()).collect();
            meta.retain(|m| keep.contains(m.gene.as_str()));
        }
        (t.clone(), meta)
    } else if !job.annotations.is_empty() {
        if job.annotation_fastas.is_empty() {
            bail!(
                "--annotation needs --annotation-fasta (the FASTA holding the annotated contigs)"
            );
        }
        let mut rows = Vec::new();
        for a in &job.annotations {
            rows.extend(read_annotation(a)?);
        }
        let out_fa = format!("{}.templates.fa", job.output_prefix);
        let meta =
            build_exon_templates(&rows, &job.annotation_fastas, &out_fa, &job.template_params)?;
        (PathBuf::from(out_fa), meta)
    } else {
        bail!("give --templates, or --annotation with --annotation-fasta");
    };
    if job.assemblies.is_empty() {
        info!("No --assembly given: templates only.");
        return Ok(());
    }
    let wanted: HashSet<String> = meta.iter().map(|m| m.query.clone()).collect();
    let queries = read_fasta(&tmpl_fa, Some(&wanted))?;
    if queries.is_empty() {
        bail!("no template sequences in {}", tmpl_fa.display());
    }
    annotate(
        &job.assemblies,
        &queries,
        &meta,
        job.paf.as_deref(),
        &job.output_prefix,
        &job.params,
    )?;
    info!(
        "Wrote {p}.annot.tsv, {p}.gtf, {p}.copies.tsv; plot with scripts/hap_structure_plot.py \
         (plot_gene_structure(pd.read_csv('{p}.annot.tsv', sep='\\t'), ..., feature=('gene',)))",
        p = job.output_prefix
    );
    Ok(())
}

// --------------------------------------------------------------------------- //
// Tests                                                                        //
// --------------------------------------------------------------------------- //
#[cfg(test)]
mod tests {
    use super::*;
    use rand::rngs::StdRng;
    use rand::{Rng, SeedableRng};

    fn rand_seq(rng: &mut StdRng, n: usize) -> Vec<u8> {
        (0..n).map(|_| b"ACGT"[rng.random_range(0..4)]).collect()
    }

    /// per-base reference implementation of `project`
    fn project_naive(
        cig: &[(u32, char)],
        plus: bool,
        qs: i64,
        qe: i64,
        ts: i64,
        a: i64,
        b: i64,
    ) -> Option<(i64, i64)> {
        let (a, b) = (a.max(qs), b.min(qe));
        if a >= b {
            return None;
        }
        let (mut t, mut q) = (ts, if plus { qs } else { qe });
        let (mut lo, mut hi) = (None, None);
        for &(n, op) in cig {
            for _ in 0..n {
                match op {
                    'M' | '=' | 'X' => {
                        let qp = if plus { q } else { q - 1 };
                        if a <= qp && qp < b {
                            lo.get_or_insert(t);
                            hi = Some(t + 1);
                        }
                        t += 1;
                        q += if plus { 1 } else { -1 };
                    }
                    'I' => q += if plus { 1 } else { -1 },
                    'D' => t += 1,
                    _ => {}
                }
            }
        }
        lo.zip(hi)
    }

    #[test]
    fn test_project_matches_naive() {
        let cig = parse_cigar("10=2I5X3D20=1I4=").unwrap();
        let ql: i64 = 10 + 2 + 5 + 20 + 1 + 4;
        for plus in [true, false] {
            for a in 0..ql {
                for b in a + 1..=ql {
                    assert_eq!(
                        project(&cig, plus, 0, ql, 100, a, b),
                        project_naive(&cig, plus, 0, ql, 100, a, b),
                        "plus={plus} a={a} b={b}"
                    );
                }
            }
        }
    }

    #[test]
    fn test_attr_parser() {
        let ap = AttrParser::new();
        let gtf = r#"gene_id "IAG1"; transcript_id "IAT1"; gene_name "HLA-A"; exon_number "3";"#;
        assert_eq!(ap.get(gtf, "gene_name").as_deref(), Some("HLA-A"));
        assert_eq!(ap.get(gtf, "exon_number").as_deref(), Some("3"));
        assert_eq!(ap.get(gtf, "gene"), None);
        let gff = "ID=cds-1;Parent=rna-CHM13#0-HLA-A_tr1;product=HLA-A";
        assert_eq!(
            ap.get(gff, "Parent").as_deref(),
            Some("rna-CHM13#0-HLA-A_tr1")
        );
        assert_eq!(ap.get(gff, "product").as_deref(), Some("HLA-A"));
    }

    #[test]
    fn test_read_pandas_quoted_table() {
        let dir = std::env::temp_dir().join(format!("hg_annot_tsv_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join("a.tsv");
        std::fs::write(
            &p,
            "\tContig\tTool\tCategory\tSpos\tEpos\tInfo\tStrand\tPhase\tAttribute\tGene\tSample\n\
             0\tHG1#1#c\tIPD\texon\t10\t20\t.\t-\t.\t\"gene_id \"\"G1\"\"; exon_number \"\"2\"\";\"\tC4A\tHG1\n",
        )
        .unwrap();
        let rows = read_annotation(&p).unwrap();
        assert_eq!(rows.len(), 1);
        let ap = AttrParser::new();
        assert_eq!(
            ap.get(&rows[0].attribute, "exon_number").as_deref(),
            Some("2")
        );
        assert_eq!(
            (rows[0].spos, rows[0].epos, rows[0].gene.as_str()),
            (10, 20, "C4A")
        );
        std::fs::remove_dir_all(&dir).ok();
    }

    fn hit(start: i64, exon: i64, score: f64) -> ExonHit {
        ExonHit {
            contig: "c".into(),
            start,
            end: start + 100,
            plus: true,
            gene: "G".into(),
            exon,
            template: "T0".into(),
            matches: 100,
            block: 100,
            identity: 1.0,
            score,
            sample: "s".into(),
        }
    }

    #[test]
    fn test_tandem_copies_chain_separately() {
        // gene: 3 exons of 100 bp, 1 kb apart; two tandem copies 10 kb apart
        let model = GeneModel {
            exons: vec![1, 2, 3],
            exon_len: [(1, 100), (2, 100), (3, 100)].into_iter().collect(),
            dist: [((1, 2), 900), ((2, 3), 900), ((1, 3), 2000)]
                .into_iter()
                .collect(),
            span: 2300,
        };
        let mut hits = Vec::new();
        for off in [0, 10_000] {
            for x in 1..=3 {
                hits.push(hit(off + (x - 1) * 1000, x, 100.0));
            }
        }
        let ids: Vec<usize> = (0..hits.len()).collect();
        let chains = chains_one(&hits, &ids, &model, &AnnotParams::default(), 2);
        assert_eq!(chains.len(), 2);
        assert!(chains.iter().all(|c| c.n_exons == 3));
        let mut starts: Vec<i64> = chains.iter().map(|c| c.start).collect();
        starts.sort();
        assert_eq!(starts, vec![0, 10_000]);
    }

    #[test]
    fn test_end_to_end_duplicated_gene() {
        let dir = std::env::temp_dir().join(format!("hg_annot_test_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let mut rng = StdRng::seed_from_u64(7);
        // reference assembly: gene G (+ strand) with 3 exons of 120 bp, introns 800 bp
        let flank = rand_seq(&mut rng, 3000);
        let exons: Vec<Vec<u8>> = (0..3).map(|_| rand_seq(&mut rng, 120)).collect();
        let introns: Vec<Vec<u8>> = (0..2).map(|_| rand_seq(&mut rng, 800)).collect();
        let mut gene = Vec::new();
        let mut coords = Vec::new();
        for i in 0..3 {
            let s = flank.len() + gene.len() + 1;
            gene.extend_from_slice(&exons[i]);
            coords.push((s, s + 119));
            if i < 2 {
                gene.extend_from_slice(&introns[i]);
            }
        }
        let mut refseq = flank.clone();
        refseq.extend_from_slice(&gene);
        refseq.extend(rand_seq(&mut rng, 3000));
        let ref_fa = dir.join("ref.fa");
        std::fs::write(
            &ref_fa,
            [b">ref#1#c\n".to_vec(), refseq.clone(), b"\n".to_vec()].concat(),
        )
        .unwrap();
        let gtf = dir.join("ref.gtf");
        let mut g = String::new();
        for (i, (s, e)) in coords.iter().enumerate() {
            g += &format!(
                "ref#1#c\tt\texon\t{s}\t{e}\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t1\"; gene_name \"G\"; exon_number \"{}\";\n",
                i + 1
            );
        }
        std::fs::write(&gtf, g).unwrap();

        // query assembly: a tandem duplication of G (second copy on - strand)
        let mut asm = rand_seq(&mut rng, 2000);
        asm.extend_from_slice(&gene);
        asm.extend(rand_seq(&mut rng, 5000));
        asm.extend(revcomp(&gene));
        asm.extend(rand_seq(&mut rng, 2000));
        let asm_fa = dir.join("asm.fa");
        std::fs::write(
            &asm_fa,
            [b">q#1#c\n".to_vec(), asm, b"\n".to_vec()].concat(),
        )
        .unwrap();

        let prefix = dir.join("out").to_string_lossy().to_string();
        let job = AnnotJob {
            assemblies: vec![asm_fa],
            templates: None,
            annotations: vec![gtf],
            annotation_fastas: vec![ref_fa],
            paf: None,
            output_prefix: prefix.clone(),
            template_params: TemplateParams::default(),
            params: AnnotParams::default(),
        };
        start(&job).unwrap();
        let copies = std::fs::read_to_string(format!("{prefix}.copies.tsv")).unwrap();
        let rows: Vec<&str> = copies.lines().skip(1).collect();
        assert_eq!(rows.len(), 2, "{copies}");
        assert!(rows
            .iter()
            .all(|r| r.contains("\tG\t") && r.contains("\tgene\t")));
        assert!(
            rows.iter().any(|r| r.contains("\t+\t")) && rows.iter().any(|r| r.contains("\t-\t"))
        );
        std::fs::remove_dir_all(&dir).ok();
    }
}
