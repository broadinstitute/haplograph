version 1.0

workflow episignature_identification {
    meta {
        description: "Identify case/control differentially methylated regions (episignatures) with MethBat v0.17.0 `signature`, starting from a manifest of precomputed pb-CpG-tools BEDs (combined, hap1, hap2) and case/control labels."
    }

    parameter_meta {
        sample_manifest: "TSV/CSV with header, one row per sample. Columns (case-insensitive; aliases accepted): sample name (samplename|sample_name|sample|sample_id|identifier), combined (combined|combined_bed|cpg_combined), hap1 (hap1|hap1_bed), hap2 (hap2|hap2_bed), label (label|labels|group|case_control). Labels may be ';'-delimited (e.g. 'case;MALE'). Rows with a blank label are dropped."
        prefix: "Output file prefix."
        baseline_category: "Label used as baseline (MethBat --baseline-category)."
        compare_category: "Label used as comparator (MethBat --compare-category)."
        min_samples_per_group: "Fail early if either category has fewer samples than this."
        use_haplotype_beds: "Localize hap1/hap2 BEDs next to the combined BED. MethBat signature only reads combined methylation, so this is off by default to save disk/localization; hap1/hap2 columns may then be blank."
        min_zscore: "Optional MethBat signature --min-zscore (default 5.0)."
        min_delta: "Optional MethBat signature --min-delta, fraction in [0,1] (default 0.2)."
        min_sample_frac: "Optional MethBat signature --min-sample-frac (default 0.8)."
        min_cpgs: "Optional MethBat signature --min-cpgs (default 10)."
        max_gap: "Optional MethBat signature --max-gap in bp (default 1000)."
        signature_memory_gb: "Override memory; default 8 + 1.5 GB per sample (MethBat holds every dataset in memory)."
    }

    input {
        File sample_manifest
        String prefix = "episignature"
        String baseline_category = "control"
        String compare_category = "case"
        Int min_samples_per_group = 3
        Boolean use_haplotype_beds = false

        Int signature_threads = 16
        Int? signature_memory_gb
        Float? min_zscore
        Float? min_delta
        Float? min_sample_frac
        Int? min_cpgs
        Int? max_gap

        String methbat_docker = "us.gcr.io/broad-dsp-lrma/hangsuunc/methbat:v0.17.0"
    }

    call ParseManifest {
        input:
            sample_manifest = sample_manifest,
            baseline_category = baseline_category,
            compare_category = compare_category,
            min_samples_per_group = min_samples_per_group,
            require_haplotype_beds = use_haplotype_beds,
            docker = methbat_docker
    }

    # columns: sample_id, combined, hap1, hap2, labels (no header)
    scatter (row in read_tsv(ParseManifest.samples)) {
        String sample_id = row[0]
        File combined_bed = row[1]
        if (use_haplotype_beds) {
            File hap1_bed = row[2]
            File hap2_bed = row[3]
        }
        String sample_labels = row[4]
    }

    Int n_samples = length(sample_id)
    Int default_signature_memory = 8 + ceil(1.5 * n_samples)

    call MethbatSignature {
        input:
            sample_ids = sample_id,
            combined_beds = combined_bed,
            hap1_beds = select_all(hap1_bed),
            hap2_beds = select_all(hap2_bed),
            labels = sample_labels,
            prefix = prefix,
            baseline_category = baseline_category,
            compare_category = compare_category,
            threads = signature_threads,
            memory_gb = select_first([signature_memory_gb, default_signature_memory]),
            min_zscore = min_zscore,
            min_delta = min_delta,
            min_sample_frac = min_sample_frac,
            min_cpgs = min_cpgs,
            max_gap = max_gap,
            docker = methbat_docker
    }

    output {
        File manifest_log = ParseManifest.log
        File input_collection = MethbatSignature.collection
        File signature_regions = MethbatSignature.regions
        File signature_regions_autosomal = MethbatSignature.regions_autosomal
        File signature_stats = MethbatSignature.stats
        File signature_log = MethbatSignature.log
    }
}


task ParseManifest {
    input {
        File sample_manifest
        String baseline_category
        String compare_category
        Int min_samples_per_group
        Boolean require_haplotype_beds
        String docker
    }

    command <<<
        set -euo pipefail

        cat > parse_manifest.py <<'PYEOF'
        import csv
        import gzip
        import sys

        path, baseline, compare, min_n, need_hap = sys.argv[1:6]
        min_n, need_hap = int(min_n), need_hap.lower() == "true"

        ALIASES = {
            "sample": ["samplename", "sample_name", "sample", "sample_id", "identifier", "person_id", "participant_id"],
            "combined": ["combined", "combined_bed", "cpg_combined", "combined_methylbed"],
            "hap1": ["hap1", "hap1_bed", "cpg_hap1", "hap1_methylbed"],
            "hap2": ["hap2", "hap2_bed", "cpg_hap2", "hap2_methylbed"],
            "label": ["label", "labels", "group", "case_control", "status"],
        }

        def die(msg):
            sys.exit(f"ERROR: {msg}")

        opener = gzip.open if path.endswith(".gz") else open
        with opener(path, "rt", newline="") as fh:
            text = [l for l in fh if l.strip() and not l.startswith("##")]
        sep = "\t" if "\t" in text[0] else ","
        reader = csv.reader(text, delimiter=sep)
        header = [h.strip().lstrip("#").strip() for h in next(reader)]
        lower = {h.lower(): i for i, h in enumerate(header)}

        col = {}
        for key, names in ALIASES.items():
            hit = [lower[n] for n in names if n in lower]
            if hit:
                col[key] = hit[0]
            elif key in ("sample", "combined", "label") or need_hap:
                die(f"manifest lacks a '{key}' column (accepted: {', '.join(names)}); header = {header}")
        print(f"columns used: " + ", ".join(f"{k}={header[i]}" for k, i in col.items()), file=sys.stderr)

        def get(row, key):
            i = col.get(key)
            return row[i].strip() if i is not None and i < len(row) else ""

        seen, out, dropped = set(), [], 0
        counts = {baseline: 0, compare: 0}
        for n, row in enumerate(reader, start=2):
            if not any(x.strip() for x in row):
                continue
            sid, comb, h1, h2, lab = (get(row, k) for k in ("sample", "combined", "hap1", "hap2", "label"))
            labels = [x.strip() for x in lab.split(";") if x.strip() and x.strip().upper() not in ("NA", "NAN", "NONE")]
            if not labels:
                dropped += 1
                print(f"WARNING: line {n} ({sid or '<no id>'}) has no label; dropped", file=sys.stderr)
                continue
            if not sid or not comb:
                die(f"line {n}: sample name and combined BED are required")
            if need_hap and not (h1 and h2):
                die(f"line {n} ({sid}): hap1/hap2 required when use_haplotype_beds=true")
            if any(c in sid for c in "\t/ "):
                die(f"line {n}: sample name '{sid}' contains tab, '/' or space")
            if sid in seen:
                die(f"duplicated sample name '{sid}'")
            if baseline in labels and compare in labels:
                die(f"{sid} is labeled both '{baseline}' and '{compare}'")
            seen.add(sid)
            for c in counts:
                counts[c] += c in labels
            out.append([sid, comb, h1, h2, ";".join(labels)])

        print(f"samples: {len(out)} (dropped without label: {dropped}); "
              f"{baseline}={counts[baseline]} {compare}={counts[compare]} "
              f"other={len(out) - counts[baseline] - counts[compare]}", file=sys.stderr)
        for c, k in counts.items():
            if k < min_n:
                die(f"only {k} samples labeled '{c}' (< {min_n}); labels are matched exactly, e.g. 'case' not 'Case'")

        with open("samples.tsv", "w") as fh:
            for r in out:
                fh.write("\t".join(r) + "\n")
        PYEOF

        python3 parse_manifest.py \
            ~{sample_manifest} \
            '~{baseline_category}' \
            '~{compare_category}' \
            ~{min_samples_per_group} \
            ~{require_haplotype_beds} \
            2>&1 | tee manifest.log
    >>>

    output {
        File samples = "samples.tsv"
        File log = "manifest.log"
    }

    runtime {
        docker: docker
        memory: "2 GB"
        cpu: 1
        disks: "local-disk 10 HDD"
        preemptible: 1
    }
}


task MethbatSignature {
    input {
        Array[String] sample_ids
        Array[File] combined_beds
        Array[File] hap1_beds = []
        Array[File] hap2_beds = []
        Array[String] labels
        String prefix
        String baseline_category = "control"
        String compare_category = "case"
        Int threads = 16
        Int memory_gb = 64
        Float? min_zscore
        Float? min_delta
        Float? min_sample_frac
        Int? min_cpgs
        Int? max_gap
        String docker
    }

    # inputs are symlinked, not copied
    Int disk_size = 50 + ceil(1.2 * (size(combined_beds, "GB") + size(hap1_beds, "GB") + size(hap2_beds, "GB")))

    command <<<
        set -euo pipefail

        # Cromwell's write_lines([]) writes a single "\n", which mapfile reads as one empty
        # element; drop blank lines so an empty WDL array becomes an empty bash array
        read_list() { grep -v '^[[:space:]]*$' "$1" || true; }
        mapfile -t IDS  < <(read_list ~{write_lines(sample_ids)})
        mapfile -t COMB < <(read_list ~{write_lines(combined_beds)})
        mapfile -t H1   < <(read_list ~{write_lines(hap1_beds)})
        mapfile -t H2   < <(read_list ~{write_lines(hap2_beds)})
        mapfile -t LABS < <(read_list ~{write_lines(labels)})

        n=${#IDS[@]}
        if [ "${#COMB[@]}" -ne "$n" ] || [ "${#LABS[@]}" -ne "$n" ]; then
            echo "ERROR: ${n} ids vs ${#COMB[@]} combined beds vs ${#LABS[@]} labels" >&2; exit 1
        fi
        if [ "${#H1[@]}" -ne 0 ] && { [ "${#H1[@]}" -ne "$n" ] || [ "${#H2[@]}" -ne "$n" ]; }; then
            echo "ERROR: ${n} ids vs ${#H1[@]} hap1 / ${#H2[@]} hap2 beds" >&2; exit 1
        fi

        # MethBat takes the pb-CpG-tools *prefix* ({prefix}.combined.bed[.gz], .hap1, .hap2);
        # give every sample a uniform name regardless of the original file names
        link() {  # link <src> <dest-without-ext>
            case "$1" in
                *.gz) ln -s "$1" "$2.bed.gz" ;;
                *)    ln -s "$1" "$2.bed" ;;
            esac
        }
        mkdir -p cpg
        printf "identifier\tfilename\tlabels\n" > ~{prefix}.collection.tsv
        for i in "${!IDS[@]}"; do
            id="${IDS[$i]}"
            link "${COMB[$i]}" "cpg/${id}.combined"
            if [ "${#H1[@]}" -ne 0 ]; then
                link "${H1[$i]}" "cpg/${id}.hap1"
                link "${H2[$i]}" "cpg/${id}.hap2"
            fi
            printf "%s\t%s\t%s\n" "${id}" "$(pwd)/cpg/${id}" "${LABS[$i]}" >> ~{prefix}.collection.tsv
        done

        n_base=$(awk -F'\t' -v c='~{baseline_category}' 'NR>1 {k=split($3,a,";"); for(j=1;j<=k;j++) if(a[j]==c){n++; break}} END{print n+0}' ~{prefix}.collection.tsv)
        n_comp=$(awk -F'\t' -v c='~{compare_category}' 'NR>1 {k=split($3,a,";"); for(j=1;j<=k;j++) if(a[j]==c){n++; break}} END{print n+0}' ~{prefix}.collection.tsv)
        echo "collection: ~{baseline_category}=${n_base} ~{compare_category}=${n_comp} total=${n}" | tee ~{prefix}.signature.log

        methbat signature \
            --threads ~{threads} \
            --baseline-category '~{baseline_category}' \
            --compare-category '~{compare_category}' \
            --input-collection ~{prefix}.collection.tsv \
            --output-prefix ~{prefix} \
            ~{"--min-zscore " + min_zscore} \
            ~{"--min-delta " + min_delta} \
            ~{"--min-sample-frac " + min_sample_frac} \
            ~{"--min-cpgs " + min_cpgs} \
            ~{"--max-gap " + max_gap} \
            2>&1 | tee -a ~{prefix}.signature.log

        # sex chromosomes carry X-inactivation / Y-presence signal; keep an autosome-only set
        awk -F'\t' '/^#/ || $1 ~ /^(chr)?[0-9]+$/' ~{prefix}.signature_regions.bed \
            > ~{prefix}.signature_regions.autosomal.bed

        echo "signature regions (all):       $(awk '!/^#/' ~{prefix}.signature_regions.bed | wc -l)" | tee -a ~{prefix}.signature.log
        echo "signature regions (autosomal): $(awk '!/^#/' ~{prefix}.signature_regions.autosomal.bed | wc -l)" | tee -a ~{prefix}.signature.log
    >>>

    output {
        File collection = "~{prefix}.collection.tsv"
        File regions = "~{prefix}.signature_regions.bed"
        File regions_autosomal = "~{prefix}.signature_regions.autosomal.bed"
        File stats = "~{prefix}.signature_stats.tsv"
        File log = "~{prefix}.signature.log"
    }

    runtime {
        docker: docker
        memory: memory_gb + " GB"
        cpu: threads
        disks: "local-disk " + disk_size + " SSD"
        preemptible: 0
    }
}
