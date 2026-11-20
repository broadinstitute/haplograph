#!/usr/bin/env python3
"""Mitochondrial haplogroup dosages from a Haplogrep table.

Each sample's haplogroup is cut to a fixed character prefix and counted.
``U5a1b1`` at resolution 3 is the marker ``U5a``; a name shorter than the
prefix is kept whole (``A2`` stays ``A2``). A sample listed more than once
(extra Haplogrep ranks, or two calls) adds one count per row, so the dosage
is the number of rows carrying that prefix.

The dosage matrix is markers by samples, with an absent prefix stored as 0.
The VCF places every marker on chrM at its own position: prefixes are sorted
and numbered from 1. REF/ALT are placeholders (``A``/``G``); the haplogroup
is the variant ID and the ``HI`` INFO tag. Dosage is FORMAT ``DS``.

Library use
-----------
    import pandas as pd
    from haplogroup_dosage_vcf import dosage_matrix, write_dosage_vcf

    df = pd.read_csv("calls.haplogrep.txt", sep="\\t", dtype=str)
    mat = dosage_matrix(df, resolution=3)          # markers x samples
    write_dosage_vcf(mat, "haplogroup.dosage.vcf")

CLI
---
    python haplogroup_dosage_vcf.py \\
        --haplogrep calls.haplogrep.txt \\
        --out AoU_Phase2_Mito_haplogroup \\
        --resolution 3

writes ``<out>.dosage_matrix.tsv`` and ``<out>.dosage.vcf``.
"""
from __future__ import annotations

import argparse
import sys
from datetime import date

import pandas as pd

CHRM_LENGTH = 16569
REQUIRED_COLUMNS = ("SampleID", "Haplogroup")


def load_haplogrep(path, min_quality=None, rank=None):
    """Read a Haplogrep TSV. SampleID and Haplogroup are required.

    ``min_quality`` drops rows whose Quality is below the cutoff. ``rank``
    keeps one Haplogrep rank (1 is the best hit). Both default to keeping
    every row.
    """
    df = pd.read_csv(path, sep="\t", dtype=str)
    missing = [col for col in REQUIRED_COLUMNS if col not in df.columns]
    if missing:
        raise SystemExit(
            f"{path} is missing {', '.join(missing)}; "
            f"columns are {', '.join(map(str, df.columns))}"
        )
    df = df.dropna(subset=list(REQUIRED_COLUMNS)).copy()
    df["SampleID"] = df["SampleID"].str.strip()
    df["Haplogroup"] = df["Haplogroup"].str.strip()
    df = df[(df["SampleID"] != "") & (df["Haplogroup"] != "")]

    if min_quality is not None:
        if "Quality" not in df.columns:
            raise SystemExit(f"{path} has no Quality column for --min-quality")
        quality = pd.to_numeric(df["Quality"], errors="coerce")
        df = df.loc[quality >= min_quality]

    if rank is not None:
        if "Rank" not in df.columns:
            raise SystemExit(f"{path} has no Rank column for --rank")
        df = df.loc[pd.to_numeric(df["Rank"], errors="coerce") == rank]

    if df.empty:
        raise SystemExit(f"no haplogroup calls left after filtering {path}")
    return df.reset_index(drop=True)


def haplogroup_prefix(haplogroup, resolution):
    """Leading ``resolution`` characters, or the whole name if it is shorter."""
    text = str(haplogroup).strip()
    if resolution < 1:
        raise ValueError("resolution must be >= 1")
    return text[: min(len(text), resolution)]


def dosage_matrix(df, resolution=3, min_af=0.0):
    """Marker-by-sample dosage frame.

    ``df`` needs ``SampleID`` and ``Haplogroup``. Each row contributes 1 to
    its prefix. Samples are sorted; markers are sorted and, when ``min_af``
    is set, limited to prefixes carried by at least that fraction of samples.
    """
    if resolution < 1:
        raise ValueError("resolution must be >= 1")
    counts = {}
    for sample, haplogroup in zip(df["SampleID"], df["Haplogroup"]):
        key = haplogroup_prefix(haplogroup, resolution)
        if not key:
            continue
        per_sample = counts.setdefault(sample, {})
        per_sample[key] = per_sample.get(key, 0) + 1

    matrix = pd.DataFrame(counts).fillna(0)
    if matrix.empty:
        raise SystemExit("no haplogroup prefixes to write")
    matrix = matrix.reindex(columns=sorted(matrix.columns))
    matrix = matrix.loc[sorted(matrix.index.astype(str))]
    matrix.index.name = "Haplogroup"

    if min_af:
        frequency = matrix.sum(axis=1) / matrix.shape[1]
        matrix = matrix.loc[frequency >= min_af]
        if matrix.empty:
            raise SystemExit(
                f"no haplogroup has frequency >= {min_af} "
                f"across {len(frequency)} prefixes"
            )
    return matrix


def _token(text):
    return "".join(ch if ch not in " \t;,=" else "_" for ch in str(text))


def write_dosage_vcf(df, path, samples=None, mode="additive", min_dosage=0,
                     exclude_samples=(), source="mito_haplogroup"):
    """Write a haplogroup DS-dosage VCF, one row per marker.

    ``df`` is a marker-by-sample matrix (index = haplogroup prefix, columns =
    sample). ``additive`` keeps the copy count. ``dominant`` maps 0, 1, 2+ to
    0, 1, 1. Unresolved dosage is ``.``. Samples in ``exclude_samples`` are
    dropped. A marker whose dosages sum to less than ``min_dosage`` is
    dropped; 0 keeps every marker. Markers are placed on chrM in sorted order.
    """
    if mode not in ("dominant", "additive"):
        raise ValueError("mode must be 'dominant' or 'additive'")

    excluded = set(exclude_samples)
    if samples is None:
        sample_list = [s for s in df.columns if s not in excluded]
    else:
        sample_list = [s for s in samples if s not in excluded]
    matrix = df.reindex(columns=sample_list)

    records = []
    for marker, series in matrix.iterrows():
        values = []
        total = 0.0
        for dosage in series.tolist():
            if pd.isna(dosage):
                values.append(".")
                continue
            dosage = float(dosage)
            if mode == "dominant":
                dosage = 1.0 if dosage >= 1 else 0.0
            total += dosage
            values.append(str(int(dosage)) if dosage.is_integer() else str(dosage))
        if min_dosage and total < min_dosage:
            continue
        records.append((str(marker), values))

    records.sort(key=lambda rec: rec[0])
    placed = [("chrM", i, marker, values)
              for i, (marker, values) in enumerate(records, start=1)]
    length = max(CHRM_LENGTH, placed[-1][1] if placed else 0)

    header = ["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER",
              "INFO", "FORMAT", *sample_list]
    meta = [
        "##fileformat=VCFv4.3",
        f"##fileDate={date.today():%Y%m%d}",
        f"##source={source}",
        "##reference=GRCh38",
        "##dosageMode=" + mode,
        f"##contig=<ID=chrM,length={length}>",
        '##FORMAT=<ID=DS,Number=1,Type=Float,Description="Dosage">',
        '##INFO=<ID=HI,Number=1,Type=String,Description="Mitochondrial haplogroup">',
    ]

    with open(path, "w", buffering=1 << 20) as fp:
        fp.write("".join(line + "\n" for line in meta))
        fp.write("#" + "\t".join(header) + "\n")
        for chrom, pos, marker, values in placed:
            tok = _token(marker)
            fp.write(f"{chrom}\t{pos}\t{tok}\tA\tG\t.\t.\tHI={tok}\tDS\t"
                     + "\t".join(values) + "\n")
    return len(placed)


def main(argv=None):
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--haplogrep", required=True,
                    help="Haplogrep TSV (SampleID, Haplogroup, Rank, Quality, Range)")
    ap.add_argument("--out", required=True,
                    help="output prefix: writes <out>.dosage_matrix.tsv and "
                         "<out>.dosage.vcf")
    ap.add_argument("--resolution", type=int, default=3,
                    help="characters kept from each haplogroup "
                         "(3: U5a1b1 -> U5a; shorter names stay whole)")
    ap.add_argument("--min-af", type=float, default=0.0,
                    help="drop a prefix carried by fewer than this fraction of samples")
    ap.add_argument("--min-quality", type=float, default=None,
                    help="drop Haplogrep rows below this Quality")
    ap.add_argument("--rank", type=int, default=None,
                    help="keep one Haplogrep rank (1 is the best hit); "
                         "default keeps every row")
    ap.add_argument("--mode", choices=("additive", "dominant"), default="additive",
                    help="additive keeps the row count; dominant maps 1, 2+ to 1")
    ap.add_argument("--min-dosage", type=float, default=0,
                    help="drop a marker whose dosages sum to less than this")
    ap.add_argument("--exclude-samples", default=None,
                    help="file of sample IDs to leave out, one per line")
    ap.add_argument("--no-matrix", action="store_true",
                    help="do not write <out>.dosage_matrix.tsv")
    ap.add_argument("--no-vcf", action="store_true",
                    help="do not write <out>.dosage.vcf")
    args = ap.parse_args(argv)

    if args.resolution < 1:
        ap.error("--resolution must be >= 1")
    if args.no_matrix and args.no_vcf:
        ap.error("nothing to write: both --no-matrix and --no-vcf are set")

    calls = load_haplogrep(args.haplogrep, min_quality=args.min_quality, rank=args.rank)
    print(f"{len(calls)} haplogrep rows, "
          f"{calls['SampleID'].nunique()} samples", file=sys.stderr)

    matrix = dosage_matrix(calls, resolution=args.resolution, min_af=args.min_af)
    print(f"{matrix.shape[0]} prefixes x {matrix.shape[1]} samples "
          f"at resolution {args.resolution}", file=sys.stderr)

    excluded = set()
    if args.exclude_samples:
        with open(args.exclude_samples) as fh:
            excluded = {line.strip() for line in fh if line.strip()}
        matrix = matrix.drop(columns=[c for c in excluded if c in matrix.columns])

    if not args.no_matrix:
        matrix_path = f"{args.out}.dosage_matrix.tsv"
        matrix.to_csv(matrix_path, sep="\t")
        print(f"{matrix_path}", file=sys.stderr)

    if not args.no_vcf:
        vcf_path = f"{args.out}.dosage.vcf"
        n_written = write_dosage_vcf(
            matrix, vcf_path, mode=args.mode, min_dosage=args.min_dosage,
            exclude_samples=excluded,
            source=f"mito_haplogroup_res{args.resolution}")
        print(f"{n_written} markers -> {vcf_path}", file=sys.stderr)
    return matrix


if __name__ == "__main__":
    main()
