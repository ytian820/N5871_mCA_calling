version 1.0

# Screen one sub-cohort GRCh37 VCF.gz (Picard GtcToVcf) as MoChA input; no phenotype.
# Retain listed samples and FORMAT GT/BAF/LRR; remove INFO and other FORMAT fields.
# Keep every record (all chromosomes and variant types) and every FILTER value; no QC here.
# INFO is removed because Picard writes string ALLELE_A/ALLELE_B; mCA_02 rebuilds them as integers.
# Inputs: Terra-localized VCF.gz and sample keep list (one ID per line, no header); no input index needed.
# The VCF must define FORMAT GT, BAF and LRR (checked manually before running).
# Output: BCF without index (mCA_02 builds the indexes before merging).

# Part 1. Workflow inputs and outputs
workflow PrepareMochaInput {
    input {
        File vcf
        File samples_keep
    }

    call ScreenVcf {
        input:
            vcf = vcf,
            samples_keep = samples_keep
    }

    output {
        File screened_bcf = ScreenVcf.screened_bcf
    }
}

# Part 2. Screen one localized VCF
task ScreenVcf {
    input {
        File vcf
        File samples_keep
    }

    Int disk_gb = ceil(2 * size(vcf, "GB")) + 20

    command <<<
        set -euo pipefail

        echo "Retain listed samples and FORMAT GT/BAF/LRR; keep every record and FILTER value"
        bcftools --version

        ## Step 1. Listed samples -> remove INFO and other FORMAT fields -> BCF.
        bcftools view --no-version --samples-file "~{samples_keep}" -Ou "~{vcf}" \
            | bcftools annotate --no-version --threads 2 \
                -x INFO,^FORMAT/GT,^FORMAT/BAF,^FORMAT/LRR \
                -Ob -o mocha_input.screened.bcf

        ## Step 2. Verify the output file.
        test -s mocha_input.screened.bcf
        echo "Retained samples: $(bcftools query --list-samples mocha_input.screened.bcf | wc -l)"
        echo "MoChA_input_screening: complete"
    >>>

    output {
        File screened_bcf = "mocha_input.screened.bcf"
    }

    runtime {
        docker: "ytian820/chip_cad_genotype:1.1.0"
        cpu: 2
        memory: "4 GB"
        disks: "local-disk ~{disk_gb} SSD"
    }
}
