version 1.0

# Merge the screened GRCh37 sub-cohort BCFs from mCA_01 into one MoChA input BCF; no phenotype.
# Add the INFO fields MoChA needs: integer ALLELE_A/ALLELE_B (inferred from GT and BAF) and GC.
# Inputs: mCA_01 BCFs only (FORMAT GT/BAF/LRR, no INFO); the GRCh37 reference FASTA
#         those VCFs were built on, and its .fai.
# Outputs: one multi-sample BCF and its CSI index.
# Require sorted inputs and unique sample names (bcftools merge stops on duplicated names).
# CSI indexes are built here from each BCF, so every index matches its own BCF.
# Keep the union of records; absent genotypes remain missing; no new multiallelic records.
# Records where A/B cannot be inferred stay in the BCF with ALLELE_A/ALLELE_B = -1.
# Retain all samples and records; no QC here.

# Part 1. Cohort inputs and outputs
workflow MergeAndAnnotate {
    input {
        Array[File]+ bcfs
        File ref_fasta
        File ref_fasta_fai
    }

    call MergeAndAnnotateBcfs {
        input:
            bcfs = bcfs,
            ref_fasta = ref_fasta,
            ref_fasta_fai = ref_fasta_fai,
            output_prefix = "N5871cohort.mocha_input"
    }

    output {
        File mocha_input_bcf = MergeAndAnnotateBcfs.merged_bcf
        File mocha_input_bcf_index = MergeAndAnnotateBcfs.merged_bcf_index
    }
}

# Part 2. Index the localized BCFs, merge and annotate
task MergeAndAnnotateBcfs {
    input {
        Array[File]+ bcfs
        File ref_fasta
        File ref_fasta_fai        # localized beside ref_fasta; read by bcftools, not named in the command
        String output_prefix
    }

    Int disk_gb = ceil(2 * size(bcfs, "GB")) + 50

    command <<<
        set -euo pipefail

        echo "Input BCF count: ~{length(bcfs)}"
        echo "Merge, then add INFO ALLELE_A/ALLELE_B/GC; retain all samples and records"
        echo "Output prefix: ~{output_prefix}"
        bcftools --version

        ## Step 1. Build a CSI index beside every localized BCF.
        bcf_list="~{write_lines(bcfs)}"        # one localized sub-cohort BCF path per line
        while read -r bcf; do
            bcftools index --force "$bcf"
        done < "$bcf_list"

        ## Step 2. Merge (union of records, no new multiallelics), then infer A/B alleles and GC.
        bcftools merge --no-version --merge none --file-list "$bcf_list" -Ou \
            | bcftools +mochatools --no-version --threads 4 \
                -Ob -o "~{output_prefix}.bcf" \
                -- --tags ALLELE_A,ALLELE_B,GC --fasta-ref "~{ref_fasta}"

        ## Step 3. Index and verify the output files.
        bcftools index "~{output_prefix}.bcf"
        test -s "~{output_prefix}.bcf"
        test -s "~{output_prefix}.bcf.csi"
        echo "Merged samples: $(bcftools query --list-samples "~{output_prefix}.bcf" | wc -l)"
        echo "Merge_and_annotate: complete"
    >>>

    output {
        File merged_bcf = "~{output_prefix}.bcf"
        File merged_bcf_index = "~{output_prefix}.bcf.csi"
    }

    runtime {
        docker: "us.gcr.io/mccarroll-mocha/bcftools:1.22-20250819"
        cpu: 4
        memory: "16 GB"
        disks: "local-disk ~{disk_gb} SSD"
    }
}
