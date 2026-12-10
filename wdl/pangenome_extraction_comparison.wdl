version 1.0

# Compare ways of extracting every pangenome haplotype homologous to a set of
# GRCh38 intervals, and pick the most consistent one.
#
# Methods (each optional; each one runs over every region in one task, so the
# large graph / archive is only localized once):
#   gbzbase_graph       gbz-base query (GBZ-base DB) -> sequences spelled from the graph
#   gbzbase_agc         gbz-base walk coordinates   -> agc getctg on the assemblies
#   vgchunk_graph       vg chunk on the GBZ          -> sequences spelled from the graph
#   vgchunk_agc         vg chunk subpath coordinates -> agc getctg on the assemblies
#   impg_agc            impg query (all-vs-GRCh38 PAF) -> agc getctg on the assemblies
#   haplograph_extract  haplograph extract on assembly-vs-GRCh38 BAMs (one BAM per haplotype)
#
# Per region and method, CompareMethods:
#   * re-orients every sequence to GRCh38 (k-mer vote),
#   * collapses identical copies of a haplotype into one sequence,
#   * excludes haplotypes that still have >1 distinct copy (repeated: same contig;
#     fragmented: different contigs) or only boundary fragments (partial),
#   * collapses the kept haplotypes into unique alleles,
#   * scores each method against a per-haplotype consensus (>= min_support methods agree).
# score = recall (kept / haplotypes seen by any method) x concordance with consensus.
#
# Region BED: 0-based half-open, optional 4th column = region name.

workflow PangenomeExtractionComparison {
    input {
        File regions_bed
        File reference_fa
        File reference_fai
        String ref_sample = "GRCh38"
        Array[String] exclude_samples = ["GRCh38"]

        # graph inputs (HPRC Minigraph-Cactus GBZ, e.g. hprc-v2.0-mc-grch38.gbz)
        File? gbz
        File? gbz_db                     # prebuilt `gbz-base construct` DB; built from gbz if absent
        Boolean run_gbzbase = true
        Boolean run_vgchunk = true
        Int gbzbase_context_bp = 10000
        Int vgchunk_pad_bp = 10000
        Int vgchunk_context_steps = 50

        # assemblies (HPRC AGC archive, e.g. HPRC_r2_assemblies_0.6.1.agc)
        File? agc_archive

        # impg: PanSN all-vs-GRCh38 alignments with =/X CIGARs
        Array[File] impg_alignments = []
        Int impg_merge_distance = 1000
        Boolean impg_transitive = false

        # haplograph extract: assembly-to-GRCh38 BAMs, one per haplotype, with PanSN hap ids (SAMPLE#HAP)
        Array[File] asm_bams = []
        Array[File] asm_bais = []
        Array[String] asm_hap_ids = []

        Int min_support = 2
        String pgx_docker = "us.gcr.io/broad-dsp-lrma/hangsuunc/pangenome-extract:0.1"
        String haplograph_docker = "us.gcr.io/broad-dsp-lrma/hangsuunc/haplograph:dev"
    }

    call ParseRegions {
        input:
            regions_bed = regions_bed,
            pad = vgchunk_pad_bp,
            docker = pgx_docker
    }

    if (run_gbzbase && (defined(gbz) || defined(gbz_db))) {
        call GbzBaseExtract {
            input:
                gbz = gbz,
                gbz_db = gbz_db,
                regions_tsv = ParseRegions.regions_tsv,
                ref_sample = ref_sample,
                exclude_samples = exclude_samples,
                context_bp = gbzbase_context_bp,
                docker = pgx_docker
        }
    }

    if (run_vgchunk && defined(gbz)) {
        call VgChunkExtract {
            input:
                gbz = select_first([gbz]),
                regions_tsv = ParseRegions.regions_tsv,
                ref_sample = ref_sample,
                exclude_samples = exclude_samples,
                context_steps = vgchunk_context_steps,
                docker = pgx_docker
        }
    }

    if (length(impg_alignments) > 0) {
        call ImpgProject {
            input:
                alignments = impg_alignments,
                regions_tsv = ParseRegions.regions_tsv,
                ref_sample = ref_sample,
                exclude_samples = exclude_samples,
                merge_distance = impg_merge_distance,
                transitive = impg_transitive,
                docker = pgx_docker
        }
    }

    if (length(asm_bams) > 0) {
        call HaplographExtract {
            input:
                bams = asm_bams,
                bais = asm_bais,
                hap_ids = asm_hap_ids,
                regions_tsv = ParseRegions.regions_tsv,
                docker = haplograph_docker
        }
    }

    Array[File] coord_tars = select_all([GbzBaseExtract.coords_tar, VgChunkExtract.coords_tar, ImpgProject.coords_tar])

    if (defined(agc_archive) && length(coord_tars) > 0) {
        call AgcFetch {
            input:
                agc_archive = select_first([agc_archive]),
                coords_tars = coord_tars,
                regions_bed = regions_bed,
                reference_fa = reference_fa,
                reference_fai = reference_fai,
                ref_sample = ref_sample,
                docker = pgx_docker
        }
    }

    call CompareMethods {
        input:
            raw_tars = select_all([GbzBaseExtract.raw_tar, VgChunkExtract.raw_tar, HaplographExtract.raw_tar, AgcFetch.raw_tar]),
            regions_bed = regions_bed,
            reference_fa = reference_fa,
            reference_fai = reference_fai,
            exclude_samples = exclude_samples,
            min_support = min_support,
            docker = pgx_docker
    }

    output {
        File method_ranking = CompareMethods.method_ranking
        String best_method = CompareMethods.best_method
        File per_region_method_metrics = CompareMethods.per_region_metrics
        File comparison_details = CompareMethods.details_tar   # per-hap tables, unique alleles, pairwise agreement
        Array[File] raw_extractions = CompareMethods.raw_inputs
        File? gbz_db_built = GbzBaseExtract.db_out
    }
}

struct RuntimeAttr {
    Float? mem_gb
    Int? cpu_cores
    Int? disk_gb
    Int? boot_disk_gb
    Int? preemptible_tries
    Int? max_retries
    String? docker
}

task ParseRegions {
    input {
        File regions_bed
        Int pad
        String docker
    }
    command <<<
        set -euxo pipefail
        python3 /opt/pgx/pgx.py regions --bed ~{regions_bed} --pad ~{pad} > regions.tsv
        test -s regions.tsv
    >>>
    output {
        File regions_tsv = "regions.tsv"   # name chrom start end padded_start padded_end
    }
    runtime {
        docker: docker
        cpu: 1
        memory: "2 GiB"
        disks: "local-disk 10 HDD"
        preemptible: 2
    }
}

task GbzBaseExtract {
    input {
        File? gbz
        File? gbz_db
        File regions_tsv
        String ref_sample
        Array[String] exclude_samples
        Int context_bp
        String docker
        RuntimeAttr? runtime_attr_override
    }

    Int disk = 3 * ceil(size(gbz, "GB") + size(gbz_db, "GB")) + 50

    command <<<
        set -euxo pipefail
        mkdir -p raw coords gfa

        if [ -n "~{gbz_db}" ]; then
            db="~{gbz_db}"
        else
            db=graph.gbz.db
            gbz-base construct --output "$db" ~{gbz}
        fi

        while IFS=$'\t' read -r name chrom start end _ _; do
            gbz-base query --sample ~{ref_sample} --contig "$chrom" --interval "${start}..${end}" \
                --context ~{context_bp} --haplotypes all "$db" > "gfa/${name}.gbzbase.gfa"
            python3 /opt/pgx/pgx.py gfa-extract --gfa "gfa/${name}.gbzbase.gfa" \
                --region "${chrom}:${start}-${end}" --ref-sample ~{ref_sample} \
                --exclude-samples ~{sep=" " exclude_samples} \
                --out-fa "raw/${name}.gbzbase_graph.raw.fa" \
                --out-coords "coords/${name}.gbzbase.coords.tsv"
        done < ~{regions_tsv}

        # gbz-base may label non-reference paths as anonymous haplotypes; report it loudly
        if grep -h '^>' raw/*.raw.fa | grep -qiE '^>(unknown|_gbwt_ref)'; then
            echo "WARNING: gbz-base output has anonymous haplotypes; gbzbase_* cannot be matched to assemblies" >&2
        fi

        tar -czf gbzbase.raw.tar.gz raw
        tar -czf gbzbase.coords.tar.gz coords
        tar -czf gbzbase.gfa.tar.gz gfa
    >>>

    output {
        File raw_tar = "gbzbase.raw.tar.gz"
        File coords_tar = "gbzbase.coords.tar.gz"
        File gfa_tar = "gbzbase.gfa.tar.gz"
        File? db_out = "graph.gbz.db"
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 4, mem_gb: 32, disk_gb: disk, boot_disk_gb: 10,
        preemptible_tries: 1, max_retries: 1, docker: docker
    }
    RuntimeAttr runtime_attr = select_first([runtime_attr_override, default_attr])
    runtime {
        cpu:            select_first([runtime_attr.cpu_cores,         default_attr.cpu_cores])
        memory:         select_first([runtime_attr.mem_gb,            default_attr.mem_gb]) + " GiB"
        disks: "local-disk " + select_first([runtime_attr.disk_gb,    default_attr.disk_gb]) + " SSD"
        bootDiskSizeGb: select_first([runtime_attr.boot_disk_gb,      default_attr.boot_disk_gb])
        preemptible:    select_first([runtime_attr.preemptible_tries, default_attr.preemptible_tries])
        maxRetries:     select_first([runtime_attr.max_retries,       default_attr.max_retries])
        docker:         select_first([runtime_attr.docker,            default_attr.docker])
    }
}

task VgChunkExtract {
    input {
        File gbz
        File regions_tsv
        String ref_sample
        Array[String] exclude_samples
        Int context_steps
        String docker
        RuntimeAttr? runtime_attr_override
    }

    Int disk = 2 * ceil(size(gbz, "GB")) + 50

    command <<<
        set -euxo pipefail
        mkdir -p raw coords chunks
        nproc=$(nproc)

        # One vg chunk call for all regions (the whole-genome GBZ is loaded once).
        # Padded range on the reference path, plus node-step context so bubble
        # alleles that leave the reference path are kept in the chunk.
        awk -v OFS='\t' -v s="~{ref_sample}" '{print s"#0#"$2, $5, $6, $1}' ~{regions_tsv} > padded.bed
        vg chunk -t "$nproc" -x ~{gbz} -e padded.bed -c ~{context_steps} -O gfa -b chunks/chunk
        ls -l chunks

        i=0
        while IFS=$'\t' read -r name chrom start end _ _; do
            gfa=$(ls chunks/chunk-${i}-*.gfa 2>/dev/null | head -n1 || true)
            if [ -z "$gfa" ]; then
                echo "WARNING: no vg chunk output for region $i ($name)" >&2
                touch "raw/${name}.vgchunk_graph.raw.fa"
            else
                python3 /opt/pgx/pgx.py gfa-extract --gfa "$gfa" \
                    --region "${chrom}:${start}-${end}" --ref-sample ~{ref_sample} \
                    --exclude-samples ~{sep=" " exclude_samples} \
                    --out-fa "raw/${name}.vgchunk_graph.raw.fa" \
                    --out-coords "coords/${name}.vgchunk.coords.tsv"
            fi
            i=$((i + 1))
        done < ~{regions_tsv}

        tar -czf vgchunk.raw.tar.gz raw
        tar -czf vgchunk.coords.tar.gz coords
        tar -czf vgchunk.gfa.tar.gz chunks
    >>>

    output {
        File raw_tar = "vgchunk.raw.tar.gz"
        File coords_tar = "vgchunk.coords.tar.gz"
        File gfa_tar = "vgchunk.gfa.tar.gz"
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 8, mem_gb: 96, disk_gb: disk, boot_disk_gb: 10,
        preemptible_tries: 0, max_retries: 1, docker: docker
    }
    RuntimeAttr runtime_attr = select_first([runtime_attr_override, default_attr])
    runtime {
        cpu:            select_first([runtime_attr.cpu_cores,         default_attr.cpu_cores])
        memory:         select_first([runtime_attr.mem_gb,            default_attr.mem_gb]) + " GiB"
        disks: "local-disk " + select_first([runtime_attr.disk_gb,    default_attr.disk_gb]) + " SSD"
        bootDiskSizeGb: select_first([runtime_attr.boot_disk_gb,      default_attr.boot_disk_gb])
        preemptible:    select_first([runtime_attr.preemptible_tries, default_attr.preemptible_tries])
        maxRetries:     select_first([runtime_attr.max_retries,       default_attr.max_retries])
        docker:         select_first([runtime_attr.docker,            default_attr.docker])
    }
}

task ImpgProject {
    input {
        Array[File] alignments
        File regions_tsv
        String ref_sample
        Array[String] exclude_samples
        Int merge_distance
        Boolean transitive
        String docker
        RuntimeAttr? runtime_attr_override
    }

    Int disk = 3 * ceil(size(alignments, "GB")) + 20

    command <<<
        set -euxo pipefail
        mkdir -p coords aln
        # symlink into a writable dir: impg writes its index next to the alignments
        for f in ~{sep=" " alignments}; do ln -s "$f" "aln/$(basename "$f")"; done
        ls "$PWD"/aln/* > alignments.list

        while IFS=$'\t' read -r name chrom start end _ _; do
            impg query --alignment-list alignments.list \
                -r "~{ref_sample}#0#${chrom}:${start}-${end}" \
                -d ~{merge_distance} ~{if transitive then "-x" else ""} -o bed > "${name}.impg.bed"
            python3 /opt/pgx/pgx.py impg-bed --bed "${name}.impg.bed" \
                --exclude-samples ~{sep=" " exclude_samples} \
                --out-coords "coords/${name}.impg.coords.tsv"
        done < ~{regions_tsv}

        tar -czf impg.coords.tar.gz coords
        tar -czf impg.bed.tar.gz *.impg.bed
    >>>

    output {
        File coords_tar = "impg.coords.tar.gz"
        File bed_tar = "impg.bed.tar.gz"
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 4, mem_gb: 32, disk_gb: disk, boot_disk_gb: 10,
        preemptible_tries: 1, max_retries: 1, docker: docker
    }
    RuntimeAttr runtime_attr = select_first([runtime_attr_override, default_attr])
    runtime {
        cpu:            select_first([runtime_attr.cpu_cores,         default_attr.cpu_cores])
        memory:         select_first([runtime_attr.mem_gb,            default_attr.mem_gb]) + " GiB"
        disks: "local-disk " + select_first([runtime_attr.disk_gb,    default_attr.disk_gb]) + " SSD"
        bootDiskSizeGb: select_first([runtime_attr.boot_disk_gb,      default_attr.boot_disk_gb])
        preemptible:    select_first([runtime_attr.preemptible_tries, default_attr.preemptible_tries])
        maxRetries:     select_first([runtime_attr.max_retries,       default_attr.max_retries])
        docker:         select_first([runtime_attr.docker,            default_attr.docker])
    }
}

task HaplographExtract {
    parameter_meta {
        bams: { description: "assembly-vs-GRCh38 BAMs, streamed from GCS", localization_optional: true }
        bais: { description: "BAM indices", localization_optional: true }
    }

    input {
        Array[File] bams
        Array[File] bais
        Array[String] hap_ids
        File regions_tsv
        String docker
        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euxo pipefail
        export GCS_OAUTH_TOKEN=$(gcloud auth application-default print-access-token 2>/dev/null || true)
        mkdir -p raw tmp

        paste ~{write_lines(hap_ids)} ~{write_lines(bams)} | awk -v OFS='\t' '{print NR, $1, $2}' > jobs.tsv
        test "$(wc -l < jobs.tsv)" -eq ~{length(bams)}
        test ~{length(hap_ids)} -eq ~{length(bams)}

        cat > run_one.sh <<'EOF'
        #!/bin/bash
        set -uo pipefail
        idx=$1; hap=$2; bam=$3; regions=$4
        while IFS=$'\t' read -r name chrom start end _ _; do
            out="tmp/${name}.${idx}"
            if ! /haplograph/target/release/haplograph extract -b "$bam" -l "${chrom}:${start}-${end}" \
                    -o "$out" -s "$hap" > "tmp/${idx}.log" 2>&1; then
                echo "WARNING: haplograph extract failed for $hap $name" >&2
                continue
            fi
            # haplograph header: contig|chr:start-end|HAP  ->  HAP contig=contig status=complete
            if [ -f "${out}.fasta" ]; then
                awk -v hap="$hap" '/^>/{split(substr($0,2),a,"|"); print ">" hap " contig=" a[1] " status=complete"; next} {print}' \
                    "${out}.fasta" > "${out}.conv.fa"
            fi
        done < "$regions"
        EOF
        chmod +x run_one.sh

        awk -F'\t' '{print $1"\t"$2"\t"$3}' jobs.tsv | \
            xargs -P "$(nproc)" -L 1 bash -c './run_one.sh "$0" "$1" "$2" ~{regions_tsv}'

        while IFS=$'\t' read -r name _ _ _ _ _; do
            out="raw/${name}.haplograph_extract.raw.fa"
            : > "$out"
            for f in tmp/${name}.*.conv.fa; do
                [ -e "$f" ] && cat "$f" >> "$out"
            done
        done < ~{regions_tsv}

        tar -czf haplograph.raw.tar.gz raw
    >>>

    output {
        File raw_tar = "haplograph.raw.tar.gz"
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 8, mem_gb: 16, disk_gb: 50, boot_disk_gb: 10,
        preemptible_tries: 1, max_retries: 1, docker: docker
    }
    RuntimeAttr runtime_attr = select_first([runtime_attr_override, default_attr])
    runtime {
        cpu:            select_first([runtime_attr.cpu_cores,         default_attr.cpu_cores])
        memory:         select_first([runtime_attr.mem_gb,            default_attr.mem_gb]) + " GiB"
        disks: "local-disk " + select_first([runtime_attr.disk_gb,    default_attr.disk_gb]) + " HDD"
        bootDiskSizeGb: select_first([runtime_attr.boot_disk_gb,      default_attr.boot_disk_gb])
        preemptible:    select_first([runtime_attr.preemptible_tries, default_attr.preemptible_tries])
        maxRetries:     select_first([runtime_attr.max_retries,       default_attr.max_retries])
        docker:         select_first([runtime_attr.docker,            default_attr.docker])
    }
}

task AgcFetch {
    input {
        File agc_archive
        Array[File] coords_tars
        File regions_bed
        File reference_fa
        File reference_fai
        String ref_sample
        String docker
        RuntimeAttr? runtime_attr_override
    }

    Int disk = 2 * ceil(size(agc_archive, "GB") + size(reference_fa, "GB")) + 30

    command <<<
        set -euxo pipefail
        mkdir -p coords_in
        for t in ~{sep=" " coords_tars}; do tar -xzf "$t" -C coords_in; done

        python3 /opt/pgx/pgx.py agc-fetch --agc ~{agc_archive} --regions-bed ~{regions_bed} \
            --coords-dir coords_in/coords --ref-fa ~{reference_fa} --ref-sample ~{ref_sample} \
            --threads "$(nproc)" --out-dir raw

        tar -czf agc.raw.tar.gz raw
    >>>

    output {
        File raw_tar = "agc.raw.tar.gz"
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 8, mem_gb: 32, disk_gb: disk, boot_disk_gb: 10,
        preemptible_tries: 1, max_retries: 1, docker: docker
    }
    RuntimeAttr runtime_attr = select_first([runtime_attr_override, default_attr])
    runtime {
        cpu:            select_first([runtime_attr.cpu_cores,         default_attr.cpu_cores])
        memory:         select_first([runtime_attr.mem_gb,            default_attr.mem_gb]) + " GiB"
        disks: "local-disk " + select_first([runtime_attr.disk_gb,    default_attr.disk_gb]) + " SSD"
        bootDiskSizeGb: select_first([runtime_attr.boot_disk_gb,      default_attr.boot_disk_gb])
        preemptible:    select_first([runtime_attr.preemptible_tries, default_attr.preemptible_tries])
        maxRetries:     select_first([runtime_attr.max_retries,       default_attr.max_retries])
        docker:         select_first([runtime_attr.docker,            default_attr.docker])
    }
}

task CompareMethods {
    input {
        Array[File] raw_tars
        File regions_bed
        File reference_fa
        File reference_fai
        Array[String] exclude_samples
        Int min_support
        String docker
        RuntimeAttr? runtime_attr_override
    }

    Int disk = 2 * ceil(size(raw_tars, "GB") + size(reference_fa, "GB")) + 20

    command <<<
        set -euxo pipefail
        mkdir -p in
        for t in ~{sep=" " raw_tars}; do tar -xzf "$t" -C in; done
        ls -l in/raw

        python3 /opt/pgx/pgx.py compare --regions-bed ~{regions_bed} --raw-dir in/raw \
            --ref-fa ~{reference_fa} --exclude-samples ~{sep=" " exclude_samples} \
            --min-support ~{min_support} --out-dir out

        cp out/method_ranking.tsv out/per_region_method_metrics.tsv out/best_method.txt .
        tar -czf comparison_details.tar.gz out
        cat method_ranking.tsv
    >>>

    output {
        File method_ranking = "method_ranking.tsv"
        File per_region_metrics = "per_region_method_metrics.tsv"
        String best_method = read_string("best_method.txt")
        File details_tar = "comparison_details.tar.gz"
        Array[File] raw_inputs = raw_tars
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 2, mem_gb: 16, disk_gb: disk, boot_disk_gb: 10,
        preemptible_tries: 2, max_retries: 1, docker: docker
    }
    RuntimeAttr runtime_attr = select_first([runtime_attr_override, default_attr])
    runtime {
        cpu:            select_first([runtime_attr.cpu_cores,         default_attr.cpu_cores])
        memory:         select_first([runtime_attr.mem_gb,            default_attr.mem_gb]) + " GiB"
        disks: "local-disk " + select_first([runtime_attr.disk_gb,    default_attr.disk_gb]) + " HDD"
        bootDiskSizeGb: select_first([runtime_attr.boot_disk_gb,      default_attr.boot_disk_gb])
        preemptible:    select_first([runtime_attr.preemptible_tries, default_attr.preemptible_tries])
        maxRetries:     select_first([runtime_attr.max_retries,       default_attr.max_retries])
        docker:         select_first([runtime_attr.docker,            default_attr.docker])
    }
}
