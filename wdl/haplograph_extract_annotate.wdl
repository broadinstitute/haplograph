version 1.0

## Extract a locus from haplotype-resolved assembly alignments and plot its gene structure.
##
##   1. ExtractHaplotypes  (per sample)  `haplograph extract` on the hap1 and hap2 assembly
##                                       BAMs; contigs are renamed to PanSN
##                                       (<sample>#<1|2>#<contig>) so the sample and the
##                                       haplotype can be read back from the contig name.
##   2. AnnotateExons      (cohort)      `haplograph dev-tools annot`: reference exons are
##                                       aligned to every extracted haplotype and chained
##                                       into gene copies -> <prefix>.annot.tsv
##   3. PlotHaplotypeStructure (cohort)  scripts/hap_structure_plot.py: gene order /
##                                       copy-number structures ranked by how many
##                                       haplotypes carry them.
##
## hap1_bams[i], hap1_bais[i], hap2_bams[i], hap2_bais[i] and sample_ids[i] belong to the
## same sample.

workflow HaplographExtractAnnotate {
    input {
        Array[File] hap1_bams
        Array[File] hap1_bais
        Array[File] hap2_bams
        Array[File] hap2_bais
        Array[String] sample_ids

        String locus
        String prefix

        # Reference exons: either a prebuilt template FASTA (+ its .tsv), or annotation(s)
        # (GTF / GFF3 / Immuannot table) with the FASTA(s) holding the annotated contigs.
        Array[File] reference_annotations = []
        Array[File] reference_fastas = []
        File? exon_templates
        File? exon_templates_tsv
        Array[String] genes = []

        File? plot_script
        File? gene_table

        String haplograph_docker = "us.gcr.io/broad-dsp-lrma/hangsuunc/haplograph:dev"
    }

    parameter_meta {
        hap1_bams: "Haplotype 1 assembly-to-reference alignments (coordinate sorted), one per sample"
        hap1_bais: "Indexes (.bai or .csi) of hap1_bams, same order"
        hap2_bams: "Haplotype 2 assembly-to-reference alignments, one per sample"
        hap2_bais: "Indexes (.bai or .csi) of hap2_bams, same order"
        sample_ids: "Sample names, same order as the BAM arrays"
        locus: "Region to extract, chr:start-end, in the coordinates of the BAMs' reference"
        prefix: "Prefix of the cohort-level outputs"
        reference_annotations: "Annotation(s) the exon templates are built from (GTF, GFF3 or annotation TSV)"
        reference_fastas: "FASTA(s) holding the contigs of reference_annotations"
        exon_templates: "Prebuilt exon template FASTA; use instead of reference_annotations / reference_fastas"
        exon_templates_tsv: "The <exon_templates>.tsv written next to the template FASTA"
        genes: "Only use these genes' templates (keep paralog families whole so they compete)"
        plot_script: "Override for scripts/hap_structure_plot.py; default is the copy inside haplograph_docker"
        gene_table: "Gene class TSV (columns gene, region, class, group, note) used to colour genes; without it every gene is drawn as functional"
        haplograph_docker: "docker/lr-haplograph-dev image: haplograph with `dev-tools annot`, plus python3 with pandas and matplotlib"
    }

    scatter (i in range(length(sample_ids))) {
        call ExtractHaplotypes {
            input:
                hap1_bam = hap1_bams[i],
                hap1_bai = hap1_bais[i],
                hap2_bam = hap2_bams[i],
                hap2_bai = hap2_bais[i],
                sample_id = sample_ids[i],
                locus = locus,
                docker = haplograph_docker
        }
    }

    call AnnotateExons {
        input:
            assemblies = ExtractHaplotypes.fasta,
            reference_annotations = reference_annotations,
            reference_fastas = reference_fastas,
            exon_templates = exon_templates,
            exon_templates_tsv = exon_templates_tsv,
            genes = genes,
            prefix = prefix,
            docker = haplograph_docker
    }

    call PlotHaplotypeStructure {
        input:
            annotation_tsv = AnnotateExons.annotation_tsv,
            plot_script = plot_script,
            gene_table = gene_table,
            genes = genes,
            prefix = prefix,
            docker = haplograph_docker
    }

    output {
        Array[File] extracted_fastas = ExtractHaplotypes.fasta
        File annotation_tsv = AnnotateExons.annotation_tsv
        File annotation_gtf = AnnotateExons.annotation_gtf
        File gene_copies_tsv = AnnotateExons.copies_tsv
        File exon_paf = AnnotateExons.exon_paf
        File structure_pdf = PlotHaplotypeStructure.pdf
        File structure_png = PlotHaplotypeStructure.png
        File structure_source_data = PlotHaplotypeStructure.source_data
        File haplotype_assignments = PlotHaplotypeStructure.haplotype_assignments
    }
}

task ExtractHaplotypes {
    input {
        File hap1_bam
        File hap1_bai
        File hap2_bam
        File hap2_bai
        String sample_id
        String locus

        String docker
        Int cpu = 2
        Int memory_gb = 8
        Int? disk_gb
        Int preemptible = 1
    }

    Int disk_size = select_first([disk_gb, 20 + ceil(size([hap1_bam, hap2_bam], "GB"))])
    String locus_tag = sub(sub(locus, ":", "_"), "-", "_")
    String out_fasta = "~{sample_id}.~{locus_tag}.fasta"

    command <<<
        set -euxo pipefail

        # The index has to sit next to its BAM under the name htslib expects.
        link_bam() {
            local bam=$1 idx=$2 name=$3 ext=bai
            case "$idx" in *.csi) ext=csi ;; esac
            ln -s "$bam" "$name.bam"
            ln -s "$idx" "$name.bam.$ext"
        }
        link_bam "~{hap1_bam}" "~{hap1_bai}" hap1
        link_bam "~{hap2_bam}" "~{hap2_bai}" hap2

        : > "~{out_fasta}"
        for hap in 1 2; do
            /haplograph/target/release/haplograph extract \
                -b "hap${hap}.bam" \
                -l "~{locus}" \
                -s "~{sample_id}" \
                -o "hap${hap}"

            # Nothing is written when no contig spans the locus.
            touch "hap${hap}.fasta"

            # ">contig|chr:start-end|sample" -> ">sample#hap#contig" (PanSN); records with
            # an empty sequence (contig deleted across the whole locus) are dropped.
            awk -v p="~{sample_id}#${hap}#" '
                function flush() { if (name != "" && seq != "") print name "\n" seq }
                /^>/ { flush(); split(substr($0, 2), a, "|"); name = ">" p a[1]; seq = ""; next }
                { seq = seq $0 }
                END { flush() }
            ' "hap${hap}.fasta" >> "~{out_fasta}"
        done

        grep -c '^>' "~{out_fasta}" || echo "WARNING: no contig of ~{sample_id} covers ~{locus}" >&2
    >>>

    output {
        File fasta = out_fasta
    }

    runtime {
        docker: docker
        cpu: cpu
        memory: "~{memory_gb} GB"
        disks: "local-disk ~{disk_size} SSD"
        preemptible: preemptible
    }
}

task AnnotateExons {
    input {
        Array[File] assemblies
        Array[File] reference_annotations
        Array[File] reference_fastas
        File? exon_templates
        File? exon_templates_tsv
        Array[String] genes
        String prefix
        String feature = "exon"
        String extra_args = ""

        String docker
        Int cpu = 8
        Int memory_gb = 32
        Int? disk_gb
        Int preemptible = 1
    }

    Int disk_size = select_first([disk_gb,
        20 + 2 * ceil(size(assemblies, "GB") + size(reference_fastas, "GB") + size(reference_annotations, "GB"))])
    Boolean use_templates = defined(exon_templates)
    Boolean have_genes = length(genes) > 0

    command <<<
        set -euxo pipefail

        # Extracts without any contig are left out.
        assemblies=()
        while read -r fa; do
            if [ -s "$fa" ]; then assemblies+=("$fa"); fi
        done < "~{write_lines(assemblies)}"
        if [ "${#assemblies[@]}" -eq 0 ]; then
            echo "No extracted haplotype sequence to annotate" >&2
            exit 1
        fi

        if ~{true="true" false="false" use_templates}; then
            # annot reads <templates>.tsv from next to the template FASTA.
            cp "~{exon_templates}" templates.fasta
            cp "~{exon_templates_tsv}" templates.fasta.tsv
            template_args=(--templates templates.fasta)
        else
            template_args=(
                --annotation ~{sep=" " reference_annotations}
                --annotation-fasta ~{sep=" " reference_fastas}
                --feature "~{feature}"
            )
        fi

        export RAYON_NUM_THREADS=~{cpu}
        /haplograph/target/release/haplograph dev-tools annot \
            --assembly "${assemblies[@]}" \
            "${template_args[@]}" \
            ~{true="--genes" false="" have_genes} ~{sep=" " genes} \
            --sample-from pansn \
            --output-prefix "~{prefix}" \
            ~{extra_args}

        ls -l .
    >>>

    output {
        File annotation_tsv = "~{prefix}.annot.tsv"
        File annotation_gtf = "~{prefix}.gtf"
        File copies_tsv = "~{prefix}.copies.tsv"
        File exon_paf = "~{prefix}.paf"
    }

    runtime {
        docker: docker
        cpu: cpu
        memory: "~{memory_gb} GB"
        disks: "local-disk ~{disk_size} SSD"
        preemptible: preemptible
    }
}

task PlotHaplotypeStructure {
    input {
        File annotation_tsv
        File? plot_script
        File? gene_table
        Array[String] genes
        String prefix

        Int hap_number = 20
        String categories = "gene,partial"
        String? bound_first_gene
        String? bound_last_gene
        Boolean crop_to_bounds = false

        String docker
        Int memory_gb = 8
        Int disk_gb = 20
        Int preemptible = 1
    }

    parameter_meta {
        hap_number: "Plot the N most common structures (negative: the N rarest)"
        categories: "Comma-separated copy statuses counted as genes: gene, partial, hybrid, low_identity"
        bound_first_gene: "With bound_last_gene: only haplotypes carrying both genes on one contig are counted"
        crop_to_bounds: "Also drop the genes outside the two bound genes"
    }

    command <<<
        set -euxo pipefail

        cp "~{default='/haplograph/scripts/hap_structure_plot.py' plot_script}" hap_structure_plot.py
        export MPLBACKEND=Agg

        python3 - <<'EOF'
        import pandas as pd
        import hap_structure_plot as hsp

        annot = pd.read_csv("~{annotation_tsv}", sep="\t", dtype={"Contig": str, "Sample": str})
        categories = [c for c in "~{categories}".split(",") if c]
        genes = [g for g in "~{sep=',' genes}".split(",") if g] or None
        if genes is not None:
            # no template may have hit for some of the requested genes
            present = set(annot["Gene"].astype(str))
            genes = [g for g in genes if g in present] or None

        # hap_structure_plot.py reads its gene class table from next to the script.
        gene_table_path = "~{default='' gene_table}"
        if gene_table_path:
            gene_table = pd.read_csv(gene_table_path, sep="\t", dtype=str, keep_default_na=False)
        else:
            # No class table: draw every annotated gene as functional.
            names = sorted(annot.loc[annot["Category"].isin(categories), "Gene"].astype(str).unique())
            gene_table = pd.DataFrame({"gene": names, "region": "", "class": "functional",
                                       "group": "gene", "note": ""})
        gene_table.to_csv(hsp.GENE_TABLE, sep="\t", index=False)

        first, last = "~{default='' bound_first_gene}", "~{default='' bound_last_gene}"
        bounds = (first, last) if first and last else None

        n_structures, _ = hsp.plot_gene_structure(
            annot, "~{prefix}", hap_number=~{hap_number}, genes=genes,
            feature=tuple(categories), bounds=bounds,
            crop_to_bounds=~{true="True" false="False" crop_to_bounds},
            out_dir=".")
        print(f"{n_structures} distinct haplotype structures")
        EOF

        ls -l .
    >>>

    output {
        File pdf = "~{prefix}.pdf"
        File png = "~{prefix}.png"
        File source_data = "~{prefix}_source_data.tsv"
        File haplotype_assignments = "~{prefix}_haplotype_assignments.tsv"
    }

    runtime {
        docker: docker
        memory: "~{memory_gb} GB"
        cpu: 2
        disks: "local-disk ~{disk_gb} SSD"
        preemptible: preemptible
    }
}
