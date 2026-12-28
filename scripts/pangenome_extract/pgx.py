#!/usr/bin/env python3
"""pgx: helpers for comparing pangenome haplotype-extraction methods.

Every extraction method writes a *raw* FASTA per region whose headers are

    >HAP_ID key=value key=value ...

where HAP_ID is PanSN-style ``SAMPLE#HAPLOTYPE`` and the optional keys are
``contig``, ``start``, ``end`` (0-based half-open on the assembly contig),
``strand`` (orientation of the contig relative to the reference) and
``status`` (``complete`` or ``partial``).

Subcommands
-----------
regions       Sanitised region table shared by every WDL task.
gfa-extract   Trim every haplotype walk/path of a local GFA (gbz-base query,
              vg chunk) to an exact reference interval; writes raw FASTA and
              an assembly-coordinate table.
impg-bed      Turn an ``impg query -o bed`` result into a coordinate table.
agc-fetch     Fetch sequences for coordinate tables from an AGC archive.
compare       Normalise every method (drop fragmented / repeated haplotypes,
              collapse identical sequences into unique alleles), compare
              methods per haplotype and pick the most consistent method.
"""

from __future__ import annotations

import argparse
import collections
import concurrent.futures
import glob
import gzip
import hashlib
import os
import re
import subprocess
import sys
from dataclasses import dataclass, field

COMP = str.maketrans("ACGTNacgtnRYKMSWBDHVrykmswbdhv", "TGCANtgcanYRMKSWVHDByrmkswvhdb")


def revcomp(seq: str) -> str:
    return seq.translate(COMP)[::-1]


def md5(seq: str) -> str:
    return hashlib.md5(seq.upper().encode()).hexdigest()


def log(msg: str) -> None:
    print(f"[pgx] {msg}", file=sys.stderr, flush=True)


# ----------------------------------------------------------------------------
# FASTA / region helpers
# ----------------------------------------------------------------------------


def open_text(path: str):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def read_fasta(path: str):
    """Yield (header_without_>, sequence)."""
    header, chunks = None, []
    with open_text(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(chunks)
                header, chunks = line[1:], []
            elif line:
                chunks.append(line.strip())
    if header is not None:
        yield header, "".join(chunks)


def parse_header(header: str) -> tuple[str, dict]:
    parts = header.split()
    attrs = {}
    for tok in parts[1:]:
        if "=" in tok:
            k, v = tok.split("=", 1)
            attrs[k] = v
    return parts[0], attrs


def write_record(fh, hap_id: str, seq: str, **attrs) -> None:
    kv = " ".join(f"{k}={v}" for k, v in attrs.items() if v is not None and v != "")
    fh.write(f">{hap_id} {kv}\n" if kv else f">{hap_id}\n")
    for i in range(0, len(seq), 80):
        fh.write(seq[i : i + 80] + "\n")
    if not seq:
        fh.write("\n")


def parse_region(region: str) -> tuple[str, int, int]:
    """``chr:start-end`` with 0-based half-open coordinates (BED convention)."""
    chrom, rng = region.rsplit(":", 1)
    s, e = rng.replace(",", "").split("-")
    return chrom, int(s), int(e)


def read_regions(bed: str) -> list[tuple[str, str, int, int]]:
    """Return (name, chrom, start, end). Name defaults to chrom_start_end."""
    out = []
    with open_text(bed) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            chrom, s, e = f[0], int(f[1]), int(f[2])
            name = f[3] if len(f) > 3 and f[3] else f"{chrom}_{s}_{e}"
            name = re.sub(r"[^A-Za-z0-9_.-]", "_", name)
            out.append((name, chrom, s, e))
    return out


def hap_key(sample: str, hap) -> str:
    return f"{sample}#{hap}"


PANSN_RE = re.compile(r"^(?P<sample>[^#]+)#(?P<hap>[^#]+)#(?P<contig>.+?)(?:\[(?P<s>\d+)(?:-(?P<e>\d+))?\])?$")


def split_pansn(name: str):
    """``S#H#C`` (optionally ``#phase`` and/or ``[start-end]``) -> (S, H, C, start)."""
    m = PANSN_RE.match(name)
    if not m:
        sub = re.match(r"^(?P<n>.+?)\[(?P<s>\d+)(?:-(?P<e>\d+))?\]$", name)
        if sub:
            return None, None, sub.group("n"), int(sub.group("s"))
        return None, None, name, None
    contig = m.group("contig")
    start = int(m.group("s")) if m.group("s") else None
    return m.group("sample"), m.group("hap"), contig, start


# ----------------------------------------------------------------------------
# gfa-extract
# ----------------------------------------------------------------------------


@dataclass
class PathRec:
    sample: str | None
    hap: str | None
    contig: str
    start: int | None  # 0-based offset of the first base on the contig
    steps: list[tuple[str, bool]] = field(default_factory=list)  # (node, is_reverse)
    raw_name: str = ""


def parse_gfa(path: str):
    segs: dict[str, str] = {}
    paths: list[PathRec] = []
    walk_re = re.compile(r"([<>])([^<>]+)")
    with open_text(path) as fh:
        for line in fh:
            if not line or line[0] not in "SPW":
                continue
            f = line.rstrip("\n").split("\t")
            if f[0] == "S":
                segs[f[1]] = f[2]
            elif f[0] == "P":
                steps = []
                for st in f[2].split(","):
                    if st:
                        steps.append((st[:-1], st[-1] == "-"))
                sample, hap, contig, start = split_pansn(f[1])
                paths.append(PathRec(sample, hap, contig, start, steps, f[1]))
            elif f[0] == "W":
                sample, hap, contig = f[1], f[2], f[3]
                start = None if f[4] in ("*", "") else int(f[4])
                steps = [(n, o == "<") for o, n in walk_re.findall(f[6])]
                paths.append(PathRec(sample, hap, contig, start, steps, f"{sample}#{hap}#{contig}"))
    return segs, paths


def oriented(seq: str, rev: bool) -> str:
    return revcomp(seq) if rev else seq


def find_reference(paths: list[PathRec], segs: dict[str, str], ref_sample: str, chrom: str, qs: int, qe: int) -> PathRec:
    cands = []
    for p in paths:
        names = {p.contig, p.raw_name}
        if p.sample == ref_sample and (p.contig == chrom or p.contig.endswith("#" + chrom)):
            cands.append(p)
        elif p.sample is None and any(n.split("[")[0] in (chrom, f"{ref_sample}#0#{chrom}") for n in names):
            cands.append(p)
    cands = [p for p in cands if p.start is not None]
    if not cands:
        raise SystemExit(f"no reference path for {ref_sample}/{chrom} with a start offset in the GFA")

    # pick the reference fragment with the largest overlap with the interval
    def overlap(p: PathRec) -> int:
        end = p.start + sum(len(segs[n]) for n, _ in p.steps)
        return min(end, qe) - max(p.start, qs)

    return max(cands, key=overlap)


def build_anchors(ref: PathRec, segs: dict[str, str], qs: int, qe: int, max_fallback: int = 200):
    """Return (start_anchors, end_anchors).

    Each anchor is (node, is_reverse, mode, offset). Modes:
      'at'     cut inside the node at ``offset`` (oriented like the reference)
      'after'  start right after this node (start fallback)
      'before' end right before this node (end fallback)
    """
    pos = ref.start
    ref_steps = []  # (node, rev, ref_start, ref_end)
    for node, rev in ref.steps:
        ln = len(segs[node])
        ref_steps.append((node, rev, pos, pos + ln))
        pos += ln
    if not (ref.start <= qs and qe <= pos):
        raise SystemExit(f"reference path covers [{ref.start},{pos}) which does not contain [{qs},{qe}); raise the context")
    si = next(i for i, s in enumerate(ref_steps) if s[2] <= qs < s[3])
    ei = next(i for i, s in enumerate(ref_steps) if s[2] <= qe - 1 < s[3])
    sn, sr, s0, _ = ref_steps[si]
    en, er, e0, _ = ref_steps[ei]
    start_anchors = [(sn, sr, "at", qs - s0)]
    for j in range(si - 1, max(-1, si - 1 - max_fallback), -1):
        start_anchors.append((ref_steps[j][0], ref_steps[j][1], "after", None))
    end_anchors = [(en, er, "at", qe - 1 - e0)]
    for j in range(ei + 1, min(len(ref_steps), ei + 1 + max_fallback)):
        end_anchors.append((ref_steps[j][0], ref_steps[j][1], "before", None))
    return start_anchors, end_anchors


def trim_walk(steps, segs, start_anchors, end_anchors):
    """Yield (seq, walk_off_start, walk_off_end) for every copy of the interval.

    ``steps`` must already be oriented (reference direction). Offsets are in
    the oriented walk's sequence coordinates.
    """
    lens = [len(segs[n]) for n, _ in steps]
    cum = [0]
    for ln in lens:
        cum.append(cum[-1] + ln)
    occ = collections.defaultdict(list)
    for k, st in enumerate(steps):
        occ[st].append(k)

    # Every anchor occurrence is a candidate cut. Anchors are ordered from the
    # exact boundary base outwards, so the nearest cut to the interval is the
    # most precise one; a copy is a (start, end) pair that are mutual nearest
    # neighbours. This keeps per-copy anchoring when one copy carries an alt
    # allele at the boundary base and another does not.
    starts, ends = set(), set()
    for node, rev, mode, off in start_anchors:
        for k in occ.get((node, rev), []):
            starts.add(cum[k] + off if mode == "at" else cum[k + 1])
    for node, rev, mode, off in end_anchors:
        for k in occ.get((node, rev), []):
            ends.add(cum[k] + off + 1 if mode == "at" else cum[k])
    if not starts or not ends:
        return [], bool(starts or ends)

    starts_sorted, ends_sorted = sorted(starts), sorted(ends)
    copies = []
    for off_s in starts_sorted:
        off_e = next((e for e in ends_sorted if e >= off_s), None)
        if off_e is None:
            continue
        if max(s for s in starts_sorted if s <= off_e) != off_s:
            continue  # a nearer start owns this copy
        copies.append((off_s, off_e))
    if not copies:
        return [], True
    full = "".join(oriented(segs[n], r) for n, r in steps)
    return [(full[a:b], a, b) for a, b in copies], True


def cmd_gfa_extract(a):
    chrom, qs, qe = parse_region(a.region)
    segs, paths = parse_gfa(a.gfa)
    ref = find_reference(paths, segs, a.ref_sample, chrom, qs, qe)
    start_anchors, end_anchors = build_anchors(ref, segs, qs, qe)
    exclude = set(a.exclude_samples or [])
    n_out = 0
    seen = set()
    with open(a.out_fa, "w") as fa, open(a.out_coords, "w") as tsv:
        tsv.write("hap_id\tcontig\tstart\tend\tstrand\n")
        for p in paths:
            if p is ref or p.sample in exclude:
                continue
            if p.sample is None:
                hid = p.raw_name.split("[")[0]
            else:
                hid = hap_key(p.sample, p.hap)
            total = sum(len(segs[n]) for n, _ in p.steps)
            any_hit = False
            for flip in (False, True):
                steps = [(n, not r) for n, r in reversed(p.steps)] if flip else p.steps
                copies, touched = trim_walk(steps, segs, start_anchors, end_anchors)
                any_hit |= touched
                for seq, a0, b0 in copies:
                    if p.start is None:
                        cs = ce = None
                    elif flip:
                        cs, ce = p.start + total - b0, p.start + total - a0
                    else:
                        cs, ce = p.start + a0, p.start + b0
                    strand = "-" if flip else "+"
                    write_record(fa, hid, seq, contig=p.contig, start=cs, end=ce, strand=strand, status="complete")
                    if cs is not None:
                        tsv.write(f"{hid}\t{p.contig}\t{cs}\t{ce}\t{strand}\n")
                    n_out += 1
                    seen.add(hid)
            if any_hit and hid not in seen:
                # touched one boundary only: a fragment of this haplotype
                write_record(fa, hid, "", contig=p.contig, status="partial")
    log(f"gfa-extract {a.region}: {n_out} interval copies written")


# ----------------------------------------------------------------------------
# impg-bed
# ----------------------------------------------------------------------------


def cmd_impg_bed(a):
    exclude = set(a.exclude_samples or [])
    n = 0
    with open(a.bed) as fh, open(a.out_coords, "w") as out:
        out.write("hap_id\tcontig\tstart\tend\tstrand\n")
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            sample, hap, contig, _ = split_pansn(f[0])
            if sample is None or sample in exclude:
                continue
            strand = f[5] if len(f) > 5 and f[5] in "+-" else "."
            # keep the full PanSN name as the contig; agc-fetch resolves naming
            out.write(f"{hap_key(sample, hap)}\t{f[0]}\t{f[1]}\t{f[2]}\t{strand}\n")
            n += 1
    log(f"impg-bed: {n} projected intervals")


# ----------------------------------------------------------------------------
# agc-fetch
# ----------------------------------------------------------------------------


class AgcFetcher:
    """Fetch contig ranges from an AGC archive with naming/coordinate auto-detection."""

    def __init__(self, agc_bin: str, archive: str, threads: int = 4):
        self.agc, self.archive, self.threads = agc_bin, archive, threads
        self.name_cache: dict[str, str | None] = {}
        # convert (start0, end_exclusive) -> agc (from, to); default 0-based inclusive
        self.conv = lambda s, e: (s, e - 1)

    def _run(self, specs: list[str]) -> list[tuple[str, str]] | None:
        if not specs:
            return []
        cmd = [self.agc, "getctg", "-t", str(self.threads), self.archive, *specs]
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode != 0:
            return None
        recs, header, chunks = [], None, []
        for line in r.stdout.splitlines():
            if line.startswith(">"):
                if header is not None:
                    recs.append((header, "".join(chunks)))
                header, chunks = line[1:], []
            else:
                chunks.append(line.strip())
        if header is not None:
            recs.append((header, "".join(chunks)))
        return recs

    def calibrate(self, ref_contig_names: list[str], s: int, e: int, refseq: str) -> None:
        for name in ref_contig_names:
            for label, conv in (
                ("0-based inclusive", lambda s, e: (s, e - 1)),
                ("1-based inclusive", lambda s, e: (s + 1, e)),
                ("0-based half-open", lambda s, e: (s, e)),
            ):
                f, t = conv(s, e)
                recs = self._run([f"{name}:{f}-{t}"])
                if recs and len(recs) == 1 and recs[0][1].upper() == refseq.upper():
                    self.conv = conv
                    log(f"agc coordinates calibrated on {name}: {label}")
                    return
        log("WARNING: could not calibrate agc coordinates on the reference; assuming 0-based inclusive")

    def resolve(self, hap_id: str, contig: str) -> str | None:
        if contig in self.name_cache:
            return self.name_cache[contig]
        sample, hap = hap_id.split("#", 1) if "#" in hap_id else (hap_id, "")
        bare = contig.split("#")[-1]
        cands = [contig, f"{sample}#{hap}#{bare}", bare, f"{bare}@{sample}"]
        found = None
        for c in dict.fromkeys(cands):
            recs = self._run([f"{c}:0-0"])
            if recs:
                found = c
                break
        self.name_cache[contig] = found
        return found

    def fetch(self, rows):
        """rows: list of (hap_id, contig, start, end, strand). Returns list of seq|None."""
        specs = []
        for hap_id, contig, s, e, _ in rows:
            name = self.resolve(hap_id, contig)
            if name is None or e <= s:
                specs.append(None)
                continue
            f, t = self.conv(s, e)
            specs.append(f"{name}:{f}-{t}")
        out: list[str | None] = [None] * len(rows)
        idx = [i for i, sp in enumerate(specs) if sp]
        batch = self._run([specs[i] for i in idx])
        if batch is not None and len(batch) == len(idx):
            for i, (_, seq) in zip(idx, batch):
                out[i] = seq
            return out
        log("batched agc getctg failed or returned an unexpected count; fetching one by one")
        with concurrent.futures.ThreadPoolExecutor(self.threads) as ex:
            for i, recs in zip(idx, ex.map(lambda i: self._run([specs[i]]), idx)):
                out[i] = recs[0][1] if recs else None
        return out


def faidx(ref_fa: str, chrom: str, s: int, e: int) -> str:
    r = subprocess.run(["samtools", "faidx", ref_fa, f"{chrom}:{s + 1}-{e}"], capture_output=True, text=True, check=True)
    return "".join(r.stdout.splitlines()[1:])


def cmd_agc_fetch(a):
    regions = read_regions(a.regions_bed)
    fetcher = AgcFetcher(a.agc_bin, a.agc, a.threads)
    calibrated = False
    os.makedirs(a.out_dir, exist_ok=True)
    for name, chrom, s, e in regions:
        if not calibrated:
            refseq = faidx(a.ref_fa, chrom, s, e)
            fetcher.calibrate([f"{a.ref_sample}#0#{chrom}", chrom, f"{chrom}@{a.ref_sample}"], s, e, refseq)
            calibrated = True
        for coords in sorted(glob.glob(os.path.join(a.coords_dir, f"{name}.*.coords.tsv"))):
            method = os.path.basename(coords)[len(name) + 1 : -len(".coords.tsv")]
            rows = []
            with open(coords) as fh:
                next(fh, None)
                for line in fh:
                    f = line.rstrip("\n").split("\t")
                    if len(f) < 5 or f[2] in ("", "None"):
                        continue
                    rows.append((f[0], f[1], int(f[2]), int(f[3]), f[4]))
            seqs = fetcher.fetch(rows)
            out_fa = os.path.join(a.out_dir, f"{name}.{method}_agc.raw.fa")
            n_ok = 0
            with open(out_fa, "w") as fh:
                for (hid, contig, cs, ce, strand), seq in zip(rows, seqs):
                    if seq is None:
                        write_record(fh, hid, "", contig=contig, status="fetch_failed")
                        continue
                    # graph-derived '-' means the contig runs opposite to the reference
                    if strand == "-":
                        seq = revcomp(seq)
                    write_record(fh, hid, seq, contig=contig, start=cs, end=ce, strand=strand, status="complete")
                    n_ok += 1
            log(f"agc-fetch {name} {method}: {n_ok}/{len(rows)} fetched")


# ----------------------------------------------------------------------------
# compare
# ----------------------------------------------------------------------------


def kmer_set(seq: str, k: int = 21, step: int = 1, limit: int = 200000) -> set:
    seq = seq.upper()
    if len(seq) > limit:
        step = max(1, len(seq) // limit)
    return {seq[i : i + k] for i in range(0, max(0, len(seq) - k + 1), step)}


def orient_k(ref_len: int) -> int:
    return 21 if ref_len >= 1000 else max(5, min(21, ref_len // 3))


def orient_to_ref(seq: str, ref_kmers: set, k: int = 21) -> tuple[str, bool]:
    if not seq or not ref_kmers:
        return seq, False
    fwd = len(kmer_set(seq, k) & ref_kmers)
    rev = len(kmer_set(revcomp(seq), k) & ref_kmers)
    return (revcomp(seq), True) if rev > fwd else (seq, False)


def edit_identity(a: str, b: str) -> tuple[int, float]:
    if a == b:
        return 0, 1.0
    try:
        import edlib

        d = edlib.align(a, b, task="distance")["editDistance"]
    except ImportError:  # pragma: no cover - fallback
        import difflib

        d = int(round((1 - difflib.SequenceMatcher(None, a, b).ratio()) * max(len(a), len(b))))
    return d, 1 - d / max(1, len(a), len(b))


def normalise_method(raw_fa: str, ref_kmers: set, exclude: set, k: int = 21):
    """Return per-hap rows and the kept hap -> seq dict.

    A haplotype is kept only if all of its hits collapse to exactly one
    distinct sequence. Several distinct copies -> ``repeated`` (same contig)
    or ``fragmented`` (different contigs); only boundary-touching fragments
    -> ``partial``; nothing usable -> ``fetch_failed``.
    """
    hits = collections.defaultdict(list)
    flips = 0
    for header, seq in read_fasta(raw_fa):
        hid, attrs = parse_header(header)
        if hid.split("#")[0] in exclude:
            continue
        status = attrs.get("status", "complete")
        if status == "complete":
            seq, flipped = orient_to_ref(seq.upper(), ref_kmers, k)
            flips += flipped
        hits[hid].append((status, seq, attrs.get("contig", "")))
    rows, kept = {}, {}
    for hid, hs in hits.items():
        complete = [(s, c) for st, s, c in hs if st == "complete"]
        uniq = collections.OrderedDict()
        for s, c in complete:
            uniq.setdefault(md5(s), (s, c))
        contigs = {c for _, c in complete}
        if len(uniq) == 1:
            seq, contig = next(iter(uniq.values()))
            status = "kept"
            kept[hid] = seq
        elif len(uniq) > 1:
            status = "excluded_repeated" if len(contigs) == 1 else "excluded_fragmented"
            seq, contig = "", ";".join(sorted(contigs))
        elif any(st == "partial" for st, _, _ in hs):
            status, seq, contig = "excluded_partial", "", ""
        else:
            status, seq, contig = "excluded_fetch_failed", "", ""
        rows[hid] = dict(
            hap_id=hid,
            status=status,
            n_hits=len(hs),
            n_distinct=len(uniq),
            length=len(seq) if status == "kept" else "",
            md5=md5(seq) if status == "kept" else "",
            contig=contig,
        )
    return rows, kept, flips


def write_unique_alleles(path: str, kept: dict[str, str]) -> int:
    groups = collections.defaultdict(list)
    for hid, seq in kept.items():
        groups[seq].append(hid)
    ordered = sorted(groups.items(), key=lambda kv: (-len(kv[1]), md5(kv[0])))
    with open(path, "w") as fh:
        for i, (seq, members) in enumerate(ordered, 1):
            write_record(fh, f"allele_{i}", seq, n_haps=len(members), md5=md5(seq), haps=",".join(sorted(members)))
    return len(ordered)


def cmd_compare(a):
    regions = read_regions(a.regions_bed)
    exclude = set(a.exclude_samples or [])
    os.makedirs(a.out_dir, exist_ok=True)
    summary_rows = []
    for name, chrom, s, e in regions:
        refseq = faidx(a.ref_fa, chrom, s, e).upper()
        k = orient_k(len(refseq))
        ref_kmers = kmer_set(refseq, k)
        raws = sorted(glob.glob(os.path.join(a.raw_dir, f"{name}.*.raw.fa")))
        methods = {}
        for raw in raws:
            m = os.path.basename(raw)[len(name) + 1 : -len(".raw.fa")]
            rows, kept, flips = normalise_method(raw, ref_kmers, exclude, k)
            n_alleles = write_unique_alleles(os.path.join(a.out_dir, f"{name}.{m}.unique_alleles.fa"), kept)
            with open(os.path.join(a.out_dir, f"{name}.{m}.per_hap.tsv"), "w") as fh:
                cols = ["hap_id", "status", "n_hits", "n_distinct", "length", "md5", "contig"]
                fh.write("\t".join(cols) + "\n")
                for r in sorted(rows.values(), key=lambda r: r["hap_id"]):
                    fh.write("\t".join(str(r[c]) for c in cols) + "\n")
            methods[m] = dict(rows=rows, kept=kept, flips=flips, n_alleles=n_alleles)
        if not methods:
            log(f"compare {name}: no raw FASTA found, skipping")
            continue

        universe = set().union(*(m["rows"].keys() for m in methods.values()))
        # consensus: sequence shared by >= min_support methods, strict plurality
        consensus = {}
        for hid in universe:
            votes = collections.Counter(md5(m["kept"][hid]) for m in methods.values() if hid in m["kept"])
            if not votes:
                continue
            top = votes.most_common(2)
            if top[0][1] >= a.min_support and (len(top) == 1 or top[0][1] > top[1][1]):
                consensus[hid] = top[0][0]
        cons_seq = {}
        for hid, h in consensus.items():
            for m in methods.values():
                if hid in m["kept"] and md5(m["kept"][hid]) == h:
                    cons_seq[hid] = m["kept"][hid]
                    break

        # pairwise agreement between methods
        names = sorted(methods)
        with open(os.path.join(a.out_dir, f"{name}.pairwise.tsv"), "w") as fh:
            fh.write("method_a\tmethod_b\tshared_kept\texact_match\tfrac_exact\tmean_identity\n")
            for i, ma in enumerate(names):
                for mb in names[i + 1 :]:
                    ka, kb = methods[ma]["kept"], methods[mb]["kept"]
                    shared = sorted(set(ka) & set(kb))
                    exact = sum(ka[h] == kb[h] for h in shared)
                    idents = [edit_identity(ka[h], kb[h])[1] for h in shared] if a.edit_distance else []
                    mi = f"{sum(idents) / len(idents):.6f}" if idents else ""
                    fr = f"{exact / len(shared):.4f}" if shared else ""
                    fh.write(f"{ma}\t{mb}\t{len(shared)}\t{exact}\t{fr}\t{mi}\n")

        for m, d in methods.items():
            rows, kept = d["rows"], d["kept"]
            stat = collections.Counter(r["status"] for r in rows.values())
            with_cons = [h for h in kept if h in consensus]
            agree = sum(md5(kept[h]) == consensus[h] for h in with_cons)
            idents = [edit_identity(kept[h], cons_seq[h])[1] for h in with_cons] if a.edit_distance else []
            recall = len(kept) / len(universe) if universe else 0.0
            conc = agree / len(with_cons) if with_cons else 0.0
            summary_rows.append(
                dict(
                    region=name,
                    method=m,
                    haps_seen_any_method=len(universe),
                    haps_reported=len(rows),
                    kept=len(kept),
                    excluded_repeated=stat["excluded_repeated"],
                    excluded_fragmented=stat["excluded_fragmented"],
                    excluded_partial=stat["excluded_partial"],
                    excluded_fetch_failed=stat["excluded_fetch_failed"],
                    unique_alleles=d["n_alleles"],
                    reoriented=d["flips"],
                    haps_with_consensus=len(with_cons),
                    consensus_exact=agree,
                    recall=f"{recall:.4f}",
                    concordance=f"{conc:.4f}",
                    mean_identity_to_consensus=f"{sum(idents) / len(idents):.6f}" if idents else "",
                    score=f"{recall * conc:.4f}",
                )
            )
        log(f"compare {name}: {len(methods)} methods, {len(universe)} haplotypes, {len(consensus)} with consensus")

    cols = list(summary_rows[0].keys()) if summary_rows else []
    with open(os.path.join(a.out_dir, "per_region_method_metrics.tsv"), "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in summary_rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")

    agg = collections.defaultdict(lambda: collections.defaultdict(list))
    for r in summary_rows:
        for k in ("recall", "concordance", "score"):
            agg[r["method"]][k].append(float(r[k]))
        if r["mean_identity_to_consensus"]:
            agg[r["method"]]["identity"].append(float(r["mean_identity_to_consensus"]))
    ranking = []
    for m, d in agg.items():
        mean = lambda xs: sum(xs) / len(xs) if xs else float("nan")
        ranking.append((mean(d["score"]), mean(d["recall"]), mean(d["concordance"]), mean(d["identity"]), len(d["score"]), m))
    ranking.sort(reverse=True)
    with open(os.path.join(a.out_dir, "method_ranking.tsv"), "w") as fh:
        fh.write("rank\tmethod\tn_regions\tmean_score\tmean_recall\tmean_concordance\tmean_identity_to_consensus\n")
        for i, (sc, rc, cc, idt, n, m) in enumerate(ranking, 1):
            fh.write(f"{i}\t{m}\t{n}\t{sc:.4f}\t{rc:.4f}\t{cc:.4f}\t{idt:.6f}\n")
    with open(os.path.join(a.out_dir, "best_method.txt"), "w") as fh:
        fh.write((ranking[0][-1] if ranking else "NA") + "\n")
    if ranking:
        log(f"best method: {ranking[0][-1]} (mean score {ranking[0][0]:.4f})")


def cmd_regions(a):
    """Print name, chrom, start, end (and the padded start/end) for each BED region."""
    for name, chrom, s, e in read_regions(a.bed):
        print(f"{name}\t{chrom}\t{s}\t{e}\t{max(0, s - a.pad)}\t{e + a.pad}")


# ----------------------------------------------------------------------------


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)

    r = sub.add_parser("regions", help="sanitised region table: name chrom start end padded_start padded_end")
    r.add_argument("--bed", required=True)
    r.add_argument("--pad", type=int, default=0)
    r.set_defaults(func=cmd_regions)

    g = sub.add_parser("gfa-extract", help="trim GFA haplotype paths to a reference interval")
    g.add_argument("--gfa", required=True)
    g.add_argument("--region", required=True, help="chrom:start-end, 0-based half-open")
    g.add_argument("--ref-sample", default="GRCh38")
    g.add_argument("--exclude-samples", nargs="*", default=[])
    g.add_argument("--out-fa", required=True)
    g.add_argument("--out-coords", required=True)
    g.set_defaults(func=cmd_gfa_extract)

    i = sub.add_parser("impg-bed", help="impg query BED -> coordinate table")
    i.add_argument("--bed", required=True)
    i.add_argument("--exclude-samples", nargs="*", default=[])
    i.add_argument("--out-coords", required=True)
    i.set_defaults(func=cmd_impg_bed)

    f = sub.add_parser("agc-fetch", help="fetch coordinate tables from an AGC archive")
    f.add_argument("--agc", required=True)
    f.add_argument("--agc-bin", default="agc")
    f.add_argument("--regions-bed", required=True)
    f.add_argument("--coords-dir", required=True, help="holds {region}.{method}.coords.tsv")
    f.add_argument("--ref-fa", required=True)
    f.add_argument("--ref-sample", default="GRCh38")
    f.add_argument("--threads", type=int, default=4)
    f.add_argument("--out-dir", required=True)
    f.set_defaults(func=cmd_agc_fetch)

    c = sub.add_parser("compare", help="normalise, collapse and compare all methods")
    c.add_argument("--regions-bed", required=True)
    c.add_argument("--raw-dir", required=True, help="holds {region}.{method}.raw.fa")
    c.add_argument("--ref-fa", required=True)
    c.add_argument("--exclude-samples", nargs="*", default=[])
    c.add_argument("--min-support", type=int, default=2, help="methods that must agree to define a consensus")
    c.add_argument("--no-edit-distance", dest="edit_distance", action="store_false")
    c.add_argument("--out-dir", required=True)
    c.set_defaults(func=cmd_compare)

    a = p.parse_args(argv)
    a.func(a)


if __name__ == "__main__":
    main()
