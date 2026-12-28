"""
Immuannot-style gene annotation of assemblies by exon alignment, then the gene-structure /
frequency figure of hap_structure_plot.py.

Why exons: in segmental-duplication haplotypes (KIR gene expansions, RCCX / C4 modules,
HLA-DRB copies, class I fragment duplications) whole-gene alignments merge or skip copies.
Aligning each exon on its own and chaining the hits back into genes calls every copy,
including partial ones.

Pipeline
    1. build_exon_templates : exon sequences per gene from annotated assemblies
                              (Immuannot GTF, a GFF3, or the annotation DataFrame you
                              already have) + their FASTA. Several haplotypes per gene
                              give several allele templates; use templates for every
                              gene that may be present (paralogs compete for each locus).
    2. align_exons          : minimap2, exon templates -> new assemblies, all hits kept.
    3. call_gene_copies     : per gene and contig, exon hits are chained in transcript
                              order with template-derived intron spacing; chains are
                              taken best-first, so tandem copies come out separately.
                              Overlapping chains of different genes compete on score
                              (aligned matches minus edits minus unaligned exon bases).
    4. annotate_assemblies_by_exons wraps 1-3 and returns the same table layout as the
       Immuannot annotation (Contig Tool Category Spos Epos Info Strand Phase Attribute
       Gene Sample), so it goes straight into hap_structure_plot.
    5. plot_exon_structure  : 4 + hap_structure_plot.plot_gene_structure in one call.

Example (notebook)
    import exon_structure_annot as xa
    tmpl = xa.build_exon_templates(annot_df, {"HG002": "HG002.mhc.fa", ...},
                                   out_fa="mhc_exons.fa")             # or a GTF path list
    annot = xa.annotate_assemblies_by_exons(["segdup_asm.fa"], "mhc_exons.fa",
                                            out_prefix="exon_annot/segdup")
    xa.plot_exon_structure(["segdup_asm.fa"], "mhc_exons.fa", "C4_RCCX",
                           genes=["C4A", "C4B", "CYP21A2", "TNXB"], hap_number=10,
                           out_dir="figs", gene_table="hla_kir_gene_classes.tsv")

Command line
    python exon_structure_annot.py templates --annot a.gtf b.gtf --fasta a.fa b.fa -o exons.fa
    python exon_structure_annot.py annotate  --templates exons.fa --asm x.fa y.fa -o out/x
    python exon_structure_annot.py plot      --templates exons.fa --asm x.fa -o figs/C4 \\
                                             --genes C4A C4B CYP21A2 --hap-number 10

Outputs of annotate: <prefix>.annot.tsv (plotting input), <prefix>.gtf,
<prefix>.copies.tsv (one row per gene copy: status gene / partial / low_identity, exons
found, identity, score, hybrid_exons = exons that best match another gene, competitors =
paralog chains that lost this locus),
<prefix>.paf (raw exon hits).
"""
from __future__ import annotations

import argparse
import gzip
import os
import re
import subprocess
import sys
from collections import defaultdict

import numpy as np
import pandas as pd

ANNOT_COLUMNS = ["Contig", "Tool", "Category", "Spos", "Epos", "Info", "Strand", "Phase",
                 "Attribute", "Gene", "Sample"]
TOOL = "exon_align"
SEP = "|"   # template query names: gene|exon_index|template_id|pad_left|pad_right
_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


# --------------------------------------------------------------------------- #
# FASTA / annotation I/O                                                       #
# --------------------------------------------------------------------------- #
def _open(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def read_fasta(path, keep=None):
    """{name: sequence} (name = first word of the header). `keep`: only these names."""
    seqs, name, buf = {}, None, []
    with _open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None and (keep is None or name in keep):
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            elif keep is None or name in keep:
                buf.append(line.strip())
    if name is not None and (keep is None or name in keep):
        seqs[name] = "".join(buf)
    return seqs


def fasta_names(path):
    with _open(path) as fh:
        return [ln[1:].split()[0] for ln in fh if ln.startswith(">")]


def revcomp(s):
    return s.translate(_COMP)[::-1]


def _attr(attr, key):
    """Value of `key` in a GTF ('key "v";') or GFF3 ('key=v;') attribute string."""
    m = re.search(rf'(?:^|;)\s*{re.escape(key)}[ =]"?([^";]+)"?', str(attr))
    return m.group(1) if m else None


def read_annotation(path, sample=None):
    """Immuannot GTF / GFF3 -> the annotation table layout (Contig, Tool, Category, Spos,
    Epos, Info, Strand, Phase, Attribute, Gene, Sample). Gene = gene_name / gene / Name
    (with template_allele kept in Attribute). Sample defaults to the PanSN prefix of
    the contig ('HG002#1#ctg' -> 'HG002') or else the file name."""
    rows = []
    with _open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            rows.append(f[:9])
    d = pd.DataFrame(rows, columns=ANNOT_COLUMNS[:9])
    d["Spos"] = d["Spos"].astype(int)
    d["Epos"] = d["Epos"].astype(int)
    gene = None
    for key in ("gene_name", "gene", "Name", "product"):
        v = d["Attribute"].map(lambda a, k=key: _attr(a, k))
        gene = v if gene is None else gene.fillna(v)
    d["Gene"] = gene.fillna("")
    if sample is None:
        stem = re.sub(r"\.(gtf|gff3?)(\.gz)?$", "", os.path.basename(str(path)))
        d["Sample"] = [c.split("#")[0] if "#" in c else stem for c in d["Contig"]]
    else:
        d["Sample"] = sample
    return d


def _as_annotation(annotations):
    if isinstance(annotations, pd.DataFrame):
        return annotations
    if isinstance(annotations, (str, os.PathLike)):
        annotations = [annotations]
    return pd.concat([read_annotation(p) for p in annotations], ignore_index=True)


# --------------------------------------------------------------------------- #
# 1. Exon templates                                                            #
# --------------------------------------------------------------------------- #
def _transcript_exons(d, feature):
    """Per (Sample, Contig, gene copy): exon intervals in transcript order.
    Uses the transcript with most exons when a gene has several."""
    ex = d[d["Category"] == feature].copy()
    if ex.empty:
        return []
    # GFF3: CDS/exon Parent = mRNA ID, whose Parent is the gene copy
    tx = d[d["Category"].isin(["mRNA", "transcript"])]
    tx_gene = {i: p for i, p in zip(tx["Attribute"].map(lambda a: _attr(a, "ID")),
                                     tx["Attribute"].map(lambda a: _attr(a, "Parent"))) if i}
    ex["copy"] = ex["Attribute"].map(lambda a: _attr(a, "gene_id") or
                                     tx_gene.get(_attr(a, "Parent"), _attr(a, "Parent")) or "")
    tid = ex["Attribute"].map(lambda a: _attr(a, "transcript_id") or _attr(a, "Parent")
                              or _attr(a, "gene_id") or "")
    ex["tid"] = ex["Sample"].astype(str) + ":" + ex["Contig"].astype(str) + ":" + tid
    ex["gene"] = ex["Gene"].astype(str).str.split("*").str[0]
    out = []
    for (tid, gene), g in ex.groupby(["tid", "gene"], sort=False):
        strand = g["Strand"].iloc[0]
        g = g.sort_values("Spos", ascending=(strand != "-"))
        num = g["Attribute"].map(lambda a: _attr(a, "exon_number"))
        out.append(dict(tid=tid, gene=gene, sample=g["Sample"].iloc[0], copy=g["copy"].iloc[0],
                        contig=g["Contig"].iloc[0], strand=strand,
                        exons=list(zip(g["Spos"].astype(int), g["Epos"].astype(int))),
                        numbers=[int(n) if n and str(n).isdigit() else None for n in num]))
    # several transcripts of one gene copy (GFF3 RefSeq): keep the one with most exons
    best = {}
    for t in out:
        key = (t["sample"], t["contig"], t["gene"], t["copy"] or t["tid"])
        if key not in best or len(t["exons"]) > len(best[key]["exons"]):
            best[key] = t
    return list(best.values())


def build_exon_templates(annotations, fastas, out_fa, genes=None, feature="exon",
                         min_query_len=50, max_templates_per_gene=30, min_exon_len=1):
    """Write one FASTA record per exon per template gene copy, in transcript orientation.

    annotations : Immuannot GTF / GFF3 path(s), or a DataFrame in the annotation layout
                  (Contig, Category, Spos, Epos, Strand, Attribute, Gene, Sample).
    fastas      : FASTA path, list of paths, or {Sample: path}; contigs are looked up by
                  name in all of them.
    feature     : "exon" (Immuannot, with UTRs) or "CDS" (coding part only; use for GFF3
                  that has no exon rows).
    genes       : restrict to these gene names (allele suffix '*...' ignored).
    min_query_len : exons shorter than this are padded with flanking (intronic) sequence
                  so minimap2 can seed them; the pad is projected out after alignment.
    max_templates_per_gene : keep at most this many distinct allele templates per gene
                  (identical exon sets are collapsed first).

    Exon numbers come from the annotation's exon_number when every exon has one (IMGT
    numbering, consistent across alleles), else from order along the transcript.
    Returns a DataFrame describing the templates; it is also written to <out_fa>.tsv.
    """
    d = _as_annotation(annotations)
    if genes is not None:
        keep = {str(g).split("*")[0] for g in genes}
        d = d[d["Gene"].astype(str).str.split("*").str[0].isin(keep)]
    txs = _transcript_exons(d, feature)
    if not txs:
        raise ValueError(f"No '{feature}' rows found for the requested genes.")

    if isinstance(fastas, dict):
        paths = list(fastas.values())
    elif isinstance(fastas, (str, os.PathLike)):
        paths = [fastas]
    else:
        paths = list(fastas)
    need = {t["contig"] for t in txs}
    seqs = {}
    for p in paths:
        seqs.update(read_fasta(p, keep=need - set(seqs)))
    missing = need - set(seqs)
    if missing:
        print(f"{len(missing)} annotated contigs not found in the FASTA(s), e.g. "
              f"{sorted(missing)[:3]}; their genes are skipped.")

    records, meta, seen = [], [], defaultdict(set)
    n_by_gene = defaultdict(int)
    for k, t in enumerate(txs):
        if t["contig"] not in seqs:
            continue
        seq = seqs[t["contig"]]
        rev = t["strand"] == "-"
        exon_seqs = []
        for s, e in t["exons"]:
            x = seq[s - 1:e].upper()
            exon_seqs.append(revcomp(x) if rev else x)
        if not all(exon_seqs) or len(exon_seqs[0]) == 0:
            continue
        sig = tuple(exon_seqs)
        if sig in seen[t["gene"]] or n_by_gene[t["gene"]] >= max_templates_per_gene:
            continue
        seen[t["gene"]].add(sig)
        n_by_gene[t["gene"]] += 1
        nums = t["numbers"] if all(n is not None for n in t["numbers"]) else \
            list(range(1, len(t["exons"]) + 1))
        tid = f"T{k}"
        for (s, e), num, xs in zip(t["exons"], nums, exon_seqs):
            L = e - s + 1
            if L < min_exon_len:
                continue
            pad = max(0, (min_query_len - L + 1) // 2)
            lo, hi = max(1, s - pad), min(len(seq), e + pad)
            q = seq[lo - 1:hi].upper()
            pl, pr = s - lo, hi - e
            if rev:
                q, pl, pr = revcomp(q), pr, pl
            name = SEP.join([t["gene"], str(num), tid, str(pl), str(pr)])
            records.append((name, q))
            meta.append(dict(query=name, gene=t["gene"], exon=num, template=tid,
                             source=f"{t['sample']}:{t['contig']}:{t['exons'][0][0]}",
                             strand=t["strand"], start=s, end=e, exon_len=L,
                             pad_left=pl, pad_right=pr))
    os.makedirs(os.path.dirname(out_fa) or ".", exist_ok=True)
    with open(out_fa, "w") as fh:
        for name, q in records:
            fh.write(f">{name}\n{q}\n")
    meta = pd.DataFrame(meta)
    meta.to_csv(f"{out_fa}.tsv", sep="\t", index=False)
    print(f"Wrote {len(records)} exon templates for {meta['gene'].nunique()} genes "
          f"({meta['template'].nunique()} gene copies) to {out_fa}")
    return meta


def _load_templates(templates):
    """Template table from build_exon_templates (DataFrame, its .tsv, or the FASTA whose
    <fasta>.tsv sits next to it)."""
    if isinstance(templates, pd.DataFrame):
        return templates
    p = str(templates)
    if not p.endswith(".tsv"):
        p = p + ".tsv"
    return pd.read_csv(p, sep="\t")


def _gene_models(meta):
    """Per gene: exon lengths (max over templates), the largest template distance between
    any two exons (for intron-span limits), and the number of exons."""
    models = {}
    for gene, g in meta.groupby("gene"):
        lens = g.groupby("exon")["exon_len"].max().to_dict()
        # distance from end of exon i to start of exon j in transcript order, per template
        dist = defaultdict(int)
        for _, t in g.groupby("template"):
            t = t.sort_values("exon")
            ex = t["exon"].to_numpy()
            s, e = t["start"].to_numpy(), t["end"].to_numpy()
            plus = t["strand"].iloc[0] != "-"
            for a in range(len(ex)):
                for b in range(a + 1, len(ex)):
                    gap = (s[b] - e[a]) if plus else (s[a] - e[b])
                    dist[(ex[a], ex[b])] = max(dist[(ex[a], ex[b])], int(gap))
        span = int(max((t["end"].max() - t["start"].min()) for _, t in g.groupby("template")))
        models[gene] = dict(exon_len=lens, exons=sorted(lens), dist=dict(dist), span=span)
    return models


# --------------------------------------------------------------------------- #
# 2. Alignment                                                                 #
# --------------------------------------------------------------------------- #
def align_exons(exon_fa, assemblies, out_paf, threads=4, minimap2="minimap2",
                max_hits=5000, extra_args=()):
    """Align exon templates to each assembly FASTA with minimap2, keeping all secondary
    hits (each exon is expected at every paralog / duplicate copy). Appends to one PAF.

    Defaults: small k/w so ~50 bp exons seed, no repetitive-minimizer filtering (exons
    of a multigene family are repetitive by design), -N max_hits secondaries.
    Works best on region-sized contigs (MHC / KIR extracts); on whole-genome assemblies
    pre-extract the region or raise memory."""
    if isinstance(assemblies, (str, os.PathLike)):
        assemblies = [assemblies]
    os.makedirs(os.path.dirname(out_paf) or ".", exist_ok=True)
    args = ["-c", "--eqx", "-k", "15", "-w", "5", "-A", "2", "-B", "4", "-O", "4,24",
            "-E", "2,1", "-s", "40", "-m", "20", "-n", "2", "-r", "500",
            "--secondary=yes", "-N", str(max_hits), "-p", "0.2", "-f", "1000000",
            "-t", str(threads), *extra_args]
    with open(out_paf, "w") as out:
        for asm in assemblies:
            cmd = [minimap2, *args, str(asm), str(exon_fa)]
            r = subprocess.run(cmd, stdout=out, stderr=subprocess.PIPE, text=True)
            if r.returncode:
                raise RuntimeError(f"minimap2 failed on {asm}:\n{r.stderr[-2000:]}")
    return out_paf


_CIG = re.compile(r"(\d+)([MIDNSHP=X])")


def _project(cigar, strand, qs, qe, ts, a, b):
    """Target interval [x, y) aligned to query interval [a, b) (query forward coords),
    clipped to the aligned part. None if they don't overlap."""
    a, b = max(a, qs), min(b, qe)
    if a >= b:
        return None
    t = ts
    q = qs if strand == "+" else qe
    lo = hi = None
    for n, op in _CIG.findall(cigar):
        n = int(n)
        if op in "M=X":
            for _ in range(n):
                qpos = q if strand == "+" else q - 1
                if a <= qpos < b:
                    lo = t if lo is None else lo
                    hi = t + 1
                t += 1
                q += 1 if strand == "+" else -1
        elif op == "I":
            q += n if strand == "+" else -n
        elif op in "DN":
            t += n
    return None if lo is None else (lo, hi)


def read_exon_hits(paf, meta, min_identity=0.85, min_coverage=0.8, sample_of=None):
    """PAF -> one row per exon hit with the exon's own target interval (pads removed),
    identity, and a score (matches - 2 x edits over the whole query)."""
    info = meta.set_index("query")
    rows = []
    with open(paf) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            qn, ql, qs, qe, st, tn, tl, ts, te, nm, bl = f[:11]
            ql, qs, qe, ts, te, nm, bl = map(int, (ql, qs, qe, ts, te, nm, bl))
            cov = (qe - qs) / ql
            ident = nm / bl if bl else 0
            if cov < min_coverage or ident < min_identity:
                continue
            gene, exon, tid, pl, pr = qn.split(SEP)
            pl, pr = int(pl), int(pr)
            cig = next((x[5:] for x in f[12:] if x.startswith("cg:Z:")), None)
            if pl or pr:
                if cig is None:
                    continue
                iv = _project(cig, st, qs, qe, ts, pl, ql - pr)
                if iv is None:
                    continue
                xs, xe = iv
            else:
                xs, xe = ts, te
            # coverage of the exon itself
            ex_len = ql - pl - pr
            ex_cov = (min(qe, ql - pr) - max(qs, pl)) / ex_len
            if ex_cov < min_coverage:
                continue
            edits = bl - nm
            # unaligned query ends count as edits so partial hits don't win
            score = nm - 2 * edits - 2 * (ql - (qe - qs))
            rows.append((tn, int(xs), int(xe), st, gene, int(exon), tid, nm, bl, ident,
                         score, ex_len))
    h = pd.DataFrame(rows, columns=["contig", "start", "end", "strand", "gene", "exon",
                                    "template", "matches", "block", "identity", "score",
                                    "exon_len"])
    h["sample"] = h["contig"].map(sample_of) if sample_of is not None else \
        h["contig"].map(lambda c: c.split("#")[0])
    return h


# --------------------------------------------------------------------------- #
# 3. Chaining exon hits into gene copies                                       #
# --------------------------------------------------------------------------- #
def _dedup_hits(h):
    """Per gene / exon / contig / strand keep the best template hit at each locus."""
    h = h.sort_values("score", ascending=False)
    keep = []
    for _, g in h.groupby(["contig", "gene", "exon", "strand"], sort=False):
        taken = []
        for i, s, e in zip(g.index, g["start"].to_numpy(), g["end"].to_numpy()):
            if any(min(e, te) - max(s, ts) > 0.5 * min(e - s, te - ts) for ts, te in taken):
                continue
            taken.append((s, e))
            keep.append(i)
    return h.loc[keep]


def _chains_one(g, model, slack, extra_gap, min_exons):
    """Best-first exon chains for one gene on one contig + strand.

    Chain score = sum of hit scores - bases of the gene's exons not in the chain, so a
    chain is rewarded for explaining the whole gene. Consecutive hits must follow
    transcript order and sit no further apart than slack x the template distance between
    those two exons + extra_gap (this is what separates tandem duplicates)."""
    exons = model["exons"]
    elen = model["exon_len"]
    n_ex = len(exons)
    pos = {x: i for i, x in enumerate(exons)}
    cum = np.cumsum([0] + [elen[x] for x in exons]).astype(float)
    total = cum[-1]
    # allowed gap between exon index a < b (transcript order)
    gapmax = np.full((n_ex, n_ex), -1.0)
    for a in range(n_ex):
        for b in range(a + 1, n_ex):
            d = model["dist"].get((exons[a], exons[b]), model["span"])
            gapmax[a, b] = slack * d + extra_gap
    between = np.zeros((n_ex, n_ex))
    for a in range(n_ex):
        for b in range(a + 1, n_ex):
            between[a, b] = cum[b] - cum[a + 1]

    plus = g["strand"].iloc[0] == "+"
    g = g.sort_values(["start", "end"]).reset_index()
    n = len(g)
    S, E = g["start"].to_numpy(), g["end"].to_numpy()
    P = np.array([pos[x] for x in g["exon"]])
    SC = g["score"].to_numpy().astype(float)
    lead = cum[P] if plus else total - cum[P + 1]
    trail = total - cum[P + 1] if plus else cum[P]
    # pairwise feasibility i -> j (i earlier on the contig), fixed across iterations
    A, B = (P[:, None], P[None, :]) if plus else (P[None, :], P[:, None])
    gap = S[None, :] - E[:, None]
    ok = (np.arange(n)[:, None] < np.arange(n)[None, :]) & (gap >= -10) & (A < B)
    ok &= gap <= gapmax[A, B]
    pen = np.where(ok, between[A, B], 0.0)
    alive = np.ones(n, bool)
    chains = []
    while alive.any():
        f = np.full(n, -np.inf)
        back = np.full(n, -1)
        for j in np.flatnonzero(alive):
            f[j] = SC[j] - lead[j]
            cand = np.flatnonzero(ok[:j, j] & alive[:j])
            if len(cand):
                v = f[cand] - pen[cand, j] + SC[j]
                k = int(np.argmax(v))
                if v[k] > f[j]:
                    f[j], back[j] = v[k], cand[k]
        fin = np.where(alive, f - trail, -np.inf)
        end = int(np.argmax(fin))
        path = []
        j = end
        while j >= 0:
            path.append(j)
            j = back[j]
        path = path[::-1]
        # retire this chain's hits and any other hit of this gene inside its exons
        hit = np.zeros(n, bool)
        for p in path:
            hit |= (np.minimum(E, E[p]) - np.maximum(S, S[p])) > 0
        hit[path] = True
        alive &= ~hit
        if len(path) < min_exons:
            continue
        sel = g.loc[path]
        chains.append(dict(contig=sel["contig"].iloc[0], strand=sel["strand"].iloc[0],
                           gene=sel["gene"].iloc[0], start=int(S[path].min()),
                           end=int(E[path].max()), score=float(fin[end]),
                           hits=sel["index"].tolist(), n_exons=len(path), n_model=n_ex))
    return chains


def call_gene_copies(hits, meta, min_exon_frac=0.5, slack=1.5, extra_gap=3000,
                     max_overlap=0.3, min_gene_identity=0.93, max_hybrid_exons=1):
    """Chain exon hits into gene copies and resolve paralogs competing for one locus.

    min_exon_frac : a copy with fewer than this fraction of the gene's exons is kept but
                    labelled partial (Category "partial").
    min_gene_identity : copies whose exons match the best template below this identity
                    are labelled "low_identity": usually a paralog / pseudogene with no
                    template of its own (e.g. HLA-DRB2/6/7/8/9 when only DRB1/3/4/5 have
                    templates), sometimes a divergent allele. Kept in the tables, not
                    plotted by default. Check their hybrid_exons / competitors columns.
    max_hybrid_exons : copies with more exons than this whose best match is a different
                    gene are labelled "hybrid": a fusion gene (e.g. KIR3DL1/S1,
                    KIR2DL5/2DS3-like) or, as often, a paralog with no template of its
                    own. Not plotted by default; None disables the check.
    slack, extra_gap : consecutive exons may be at most slack x template distance +
                    extra_gap bp apart; keeps tandem copies from being merged.
    max_overlap   : two copies of different genes conflict when they share more than this
                    fraction of the smaller copy's exonic bases; the higher score wins.
    Returns (copies, exon_hits) DataFrames.
    """
    models = _gene_models(meta)
    h = _dedup_hits(hits[hits["gene"].isin(models)])
    chains = []
    for (contig, gene, strand), g in h.groupby(["contig", "gene", "strand"], sort=False):
        m = models[gene]
        chains += _chains_one(g, m, slack, extra_gap, min_exons=min(2, len(m["exons"])))
    if not chains:
        return pd.DataFrame(), pd.DataFrame()

    # paralog competition, best first
    chains.sort(key=lambda c: -c["score"])
    accepted = defaultdict(list)  # contig -> [(exon intervals, chain)]
    out = []
    for c in chains:
        iv = list(zip(h.loc[c["hits"], "start"], h.loc[c["hits"], "end"]))
        bases = sum(e - s for s, e in iv)
        clash = False
        for iv2, c2 in accepted[c["contig"]]:
            if c2["end"] < c["start"] or c["end"] < c2["start"]:
                continue
            ov = sum(max(0, min(e, e2) - max(s, s2)) for s, e in iv for s2, e2 in iv2)
            if ov > max_overlap * min(bases, sum(e - s for s, e in iv2)):
                clash = True
                c2.setdefault("competitors", []).append(f"{c['gene']}:{c['score']:.0f}")
                break
        if clash:
            continue
        accepted[c["contig"]].append((iv, c))
        out.append(c)

    # per-exon best gene among all hits at that locus -> hybrid / fusion hint
    by_contig = {c: g.sort_values("start") for c, g in h.groupby("contig", sort=False)}
    copies, exon_rows = [], []
    for k, c in enumerate(sorted(out, key=lambda c: (c["contig"], c["start"])), 1):
        sel = h.loc[c["hits"]].sort_values("start")
        ident = (sel["matches"].sum() / sel["block"].sum())
        other = []
        for _, r in sel.iterrows():
            hc = by_contig[r["contig"]]
            i0, i1 = hc["start"].searchsorted([r["start"] - 5000, r["end"]])
            loc = hc.iloc[i0:i1]
            loc = loc[(loc["end"] > r["start"]) & (loc["strand"] == r["strand"])]
            best = loc.loc[loc["identity"].idxmax()]
            if best["gene"] != c["gene"] and best["identity"] > r["identity"] + 0.005:
                other.append(f"e{r['exon']}:{best['gene']}")
            exon_rows.append(dict(copy_id=f"XG{k:06d}", contig=c["contig"],
                                  gene=c["gene"], exon=int(r["exon"]), start=int(r["start"]),
                                  end=int(r["end"]), strand=c["strand"],
                                  identity=round(float(r["identity"]), 4),
                                  template=r["template"], sample=r["sample"]))
        complete = c["n_exons"] >= max(1, np.ceil(min_exon_frac * c["n_model"]))
        hybrid = max_hybrid_exons is not None and len(other) > max_hybrid_exons
        status = ("low_identity" if ident < min_gene_identity else
                  "hybrid" if hybrid else "gene" if complete else "partial")
        copies.append(dict(copy_id=f"XG{k:06d}", sample=sel["sample"].iloc[0],
                           contig=c["contig"], gene=c["gene"], start=c["start"],
                           end=c["end"], strand=c["strand"], n_exons=c["n_exons"],
                           n_model=c["n_model"], status=status, complete=complete,
                           identity=round(float(ident), 4), score=round(c["score"], 1),
                           exons=",".join(str(x) for x in sel["exon"]),
                           hybrid_exons=";".join(other),
                           competitors=";".join(c.get("competitors", []))))
    return pd.DataFrame(copies), pd.DataFrame(exon_rows)


# --------------------------------------------------------------------------- #
# 4. Annotation table                                                          #
# --------------------------------------------------------------------------- #
def copies_to_annotation(copies, exons):
    """Gene copies + exons -> Immuannot-like table, 1-based inclusive coordinates.
    Category: 'gene' (complete copy), 'partial', 'low_identity', 'hybrid' (see
    call_gene_copies),
    and one 'exon' row per aligned exon."""
    rows = []
    for _, c in copies.iterrows():
        attr = (f'gene_id "{c["copy_id"]}"; gene_name "{c["gene"]}"; '
                f'exons "{c["n_exons"]}/{c["n_model"]}"; identity {c["identity"]}; '
                f'score {c["score"]}')
        if c["hybrid_exons"]:
            attr += f'; hybrid_exons "{c["hybrid_exons"]}"'
        rows.append([c["contig"], TOOL, c["status"],
                     c["start"] + 1, c["end"], ".", c["strand"], ".", attr, c["gene"],
                     c["sample"]])
    for _, e in exons.iterrows():
        attr = (f'gene_id "{e["copy_id"]}"; gene_name "{e["gene"]}"; '
                f'exon_number "{e["exon"]}"; identity {e["identity"]}; '
                f'template "{e["template"]}"')
        rows.append([e["contig"], TOOL, "exon", e["start"] + 1, e["end"], ".", e["strand"],
                     ".", attr, e["gene"], e["sample"]])
    d = pd.DataFrame(rows, columns=ANNOT_COLUMNS)
    return d.sort_values(["Sample", "Contig", "Spos", "Category"]).reset_index(drop=True)


def _sample_map(assemblies, sample_from):
    """{contig: sample} for the assemblies."""
    out = {}
    for p in assemblies:
        stem = re.sub(r"\.(fa|fasta|fna)(\.gz)?$", "", os.path.basename(str(p)))
        for c in fasta_names(p):
            if callable(sample_from):
                out[c] = sample_from(c, p)
            elif sample_from == "file":
                out[c] = stem
            else:  # "pansn": HG002#1#ctg -> HG002, else file name
                out[c] = c.split("#")[0] if "#" in c else stem
    return out


def annotate_assemblies_by_exons(assemblies, templates_fa, out_prefix=None, threads=4,
                                 minimap2="minimap2", min_identity=0.85, min_coverage=0.8,
                                 min_exon_frac=0.5, min_gene_identity=0.93,
                                 sample_from="pansn", genes=None, paf=None,
                                 max_hybrid_exons=1, return_copies=False, **chain_kws):
    """Assemblies -> Immuannot-like annotation table from exon alignments.

    assemblies   : FASTA path or list (region extracts or whole assemblies).
    templates_fa : FASTA written by build_exon_templates (its .tsv must sit next to it).
    sample_from  : how the Sample column is filled: "pansn" (prefix before '#', else
                   the file name), "file", or a function (contig, path) -> sample.
    genes        : only align these genes' templates (default all in the template set;
                   restricting it removes the paralog competition, so keep families whole).
    paf          : reuse an existing exon PAF instead of running minimap2.
    return_copies: also return the per-copy table (status, identity, hybrid_exons, ...).
    Writes <out_prefix>.{paf,annot.tsv,gtf,copies.tsv} when out_prefix is given.
    """
    if isinstance(assemblies, (str, os.PathLike)):
        assemblies = [assemblies]
    meta = _load_templates(templates_fa)
    qfa = templates_fa
    if genes is not None:
        keep = {str(g).split("*")[0] for g in genes}
        meta = meta[meta["gene"].isin(keep)]
        qfa = f"{out_prefix or 'exon_annot'}.templates.fa"
        os.makedirs(os.path.dirname(qfa) or ".", exist_ok=True)
        recs = read_fasta(templates_fa, keep=set(meta["query"]))
        with open(qfa, "w") as fh:
            for n in meta["query"]:
                fh.write(f">{n}\n{recs[n]}\n")
    if paf is None:
        paf = f"{out_prefix or 'exon_annot'}.paf"
        align_exons(qfa, assemblies, paf, threads=threads, minimap2=minimap2)
    smap = _sample_map(assemblies, sample_from)
    hits = read_exon_hits(paf, meta, min_identity, min_coverage, sample_of=smap)
    copies, exons = call_gene_copies(hits, meta, min_exon_frac=min_exon_frac,
                                     min_gene_identity=min_gene_identity,
                                     max_hybrid_exons=max_hybrid_exons, **chain_kws)
    if copies.empty:
        print("No gene copies found.")
        empty = pd.DataFrame(columns=ANNOT_COLUMNS)
        return (empty, copies) if return_copies else empty
    annot = copies_to_annotation(copies, exons)
    st = copies["status"].value_counts()
    print(f"{st.get('gene', 0)} gene copies (+{st.get('partial', 0)} partial, "
          f"{st.get('hybrid', 0)} hybrid, {st.get('low_identity', 0)} low-identity) on "
          f"{copies['contig'].nunique()} contigs from {len(hits):,} exon hits.")
    if out_prefix:
        os.makedirs(os.path.dirname(out_prefix) or ".", exist_ok=True)
        annot.to_csv(f"{out_prefix}.annot.tsv", sep="\t", index=False)
        copies.to_csv(f"{out_prefix}.copies.tsv", sep="\t", index=False)
        annot[ANNOT_COLUMNS[:9]].to_csv(f"{out_prefix}.gtf", sep="\t", index=False,
                                        header=False)
    return (annot, copies) if return_copies else annot


def copy_number_table(annot, genes=None, categories=("gene",)):
    """Sample/contig x gene copy-number matrix from an annotation table
    (categories=("gene", "partial", "low_identity") counts every copy)."""
    cats = list(categories)
    d = annot[annot["Category"].isin(cats)].copy()
    d["gene"] = d["Gene"].astype(str).str.split("*").str[0]
    if genes is not None:
        d = d[d["gene"].isin(genes)]
    return d.groupby(["Sample", "Contig", "gene"]).size().unstack(fill_value=0)


# --------------------------------------------------------------------------- #
# 5. One call: align exons -> structures -> figure                             #
# --------------------------------------------------------------------------- #
def plot_exon_structure(assemblies, templates_fa, filename, genes=None, out_dir=".",
                        annot_prefix=None, threads=4, categories=("gene",),
                        min_identity=0.85, min_exon_frac=0.5, min_gene_identity=0.93,
                        sample_from="pansn",
                        paf=None, **plot_kws):
    """Annotate `assemblies` by exon alignment, then draw gene order / copy-number
    structures and their frequencies with hap_structure_plot.plot_gene_structure.

    genes          : genes that define a structure (passed to plot_gene_structure); all
                     template genes are still aligned so paralogs compete correctly.
    categories     : copy categories drawn as genes. Default only complete, confidently
                     named copies; add "partial" (fragments, broken duplicates), "hybrid"
                     (fusions / paralogs without a template) or "low_identity" to show more.
    plot_kws       : anything plot_gene_structure takes: hap_number, bounds=("HLA-F",
                     "HLA-A"), ranks, gene_table, palette, ancestry_df, ...
    Returns (annot, n_structures, minor_haplotype_info).
    """
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from hap_structure_plot import plot_gene_structure

    prefix = annot_prefix or os.path.join(out_dir, os.path.basename(filename) + ".exon_annot")
    annot = annotate_assemblies_by_exons(assemblies, templates_fa, out_prefix=prefix,
                                         threads=threads, min_identity=min_identity,
                                         min_exon_frac=min_exon_frac,
                                         min_gene_identity=min_gene_identity,
                                         sample_from=sample_from, paf=paf)
    feature = (categories,) if isinstance(categories, str) else tuple(categories)
    n, minor = plot_gene_structure(annot, filename, genes=genes, out_dir=out_dir,
                                   feature=feature, **plot_kws)
    return annot, n, minor


# --------------------------------------------------------------------------- #
# CLI                                                                          #
# --------------------------------------------------------------------------- #
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)

    t = sub.add_parser("templates", help="exon template FASTA from annotated assemblies")
    t.add_argument("--annot", nargs="+", required=True, help="GTF / GFF3 file(s)")
    t.add_argument("--fasta", nargs="+", required=True, help="FASTA(s) holding those contigs")
    t.add_argument("-o", "--out", required=True, help="output exon FASTA")
    t.add_argument("--genes", nargs="*")
    t.add_argument("--feature", default="exon", choices=["exon", "CDS"])
    t.add_argument("--max-templates", type=int, default=30)

    for name in ("annotate", "plot"):
        p = sub.add_parser(name)
        p.add_argument("--templates", required=True, help="exon FASTA from 'templates'")
        p.add_argument("--asm", nargs="+", required=True, help="assembly FASTA(s)")
        p.add_argument("-o", "--out", required=True, help="output prefix")
        p.add_argument("-t", "--threads", type=int, default=4)
        p.add_argument("--min-identity", type=float, default=0.85)
        p.add_argument("--min-exon-frac", type=float, default=0.5)
        p.add_argument("--min-gene-identity", type=float, default=0.93)
        p.add_argument("--sample-from", default="pansn", choices=["pansn", "file"])
        p.add_argument("--paf", help="reuse this exon PAF")
    p.add_argument("--genes", nargs="*")
    p.add_argument("--bounds", nargs=2)
    p.add_argument("--hap-number", type=int, default=14)
    p.add_argument("--gene-table")
    p.add_argument("--categories", nargs="+", default=["gene"],
                   help="copy categories to draw: gene partial hybrid low_identity")

    a = ap.parse_args(argv)
    if a.cmd == "templates":
        build_exon_templates(a.annot, a.fasta, a.out, genes=a.genes, feature=a.feature,
                             max_templates_per_gene=a.max_templates)
    elif a.cmd == "annotate":
        annotate_assemblies_by_exons(a.asm, a.templates, out_prefix=a.out, threads=a.threads,
                                     min_identity=a.min_identity, min_exon_frac=a.min_exon_frac,
                                     min_gene_identity=a.min_gene_identity,
                                     sample_from=a.sample_from, paf=a.paf)
    else:
        kw = dict(hap_number=a.hap_number)
        if a.bounds:
            kw["bounds"] = tuple(a.bounds)
        if a.gene_table:
            kw["gene_table"] = a.gene_table
        plot_exon_structure(a.asm, a.templates, os.path.basename(a.out), genes=a.genes,
                            out_dir=os.path.dirname(a.out) or ".", threads=a.threads,
                            categories=a.categories, min_identity=a.min_identity,
                            min_exon_frac=a.min_exon_frac,
                            min_gene_identity=a.min_gene_identity, sample_from=a.sample_from,
                            paf=a.paf, **kw)


if __name__ == "__main__":
    main()
