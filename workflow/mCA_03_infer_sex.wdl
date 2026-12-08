version 1.0

# Infer sample sex from GRCh37 non-PAR chromosome X for the MoChA sample table; no phenotype.
# Same method and thresholds as imputation 05e, applied to every sample in the mCA_02 BCF.
# Inputs: merged BCF from mCA_02 and its CSI index. Outputs: PLINK2 .sexcheck table, SNP list and logs.
# Records: chromosome X, FILTER "." or PASS, biallelic A/C/G/T SNPs; duplicated IDs excluded.
# Filters: geno 0.01; MAF 0.05; LD 500kb 1 0.2; no HWE filter.
# X F thresholds: max-female 0.5 (SNPSEX 2), min-male 0.7 (SNPSEX 1); otherwise uncertain.
# For manual review: retain all samples; no sample removal.

# Part 1. Workflow inputs and outputs
workflow InferSex {
    input {
        File bcf
        File bcf_index
    }

    call InferSexFromChrX {
        input:
            bcf = bcf,
            bcf_index = bcf_index
    }

    output {
        File sex_check = InferSexFromChrX.sex_check
        File pruned_variants = InferSexFromChrX.pruned_variants
        Array[File] plink_logs = InferSexFromChrX.plink_logs
    }
}

# Part 2. Extract chrX genotypes and infer sex
task InferSexFromChrX {
    input {
        File bcf
        File bcf_index        # localized beside bcf; needed by --regions, not named in the command
    }

    Int disk_gb = ceil(size(bcf, "GB")) + 20

    command <<<
        set -euo pipefail

        bcftools --version
        plink2 --version
        echo "GRCh37 non-PAR X; retain all samples; geno 0.01; MAF 0.05; no HWE filter"
        echo "LD pruning: 500kb 1 0.2; max-female-xf=0.5; min-male-xf=0.7"

        ## Step 1. Chromosome X, passing records, GT only -> VCF.gz for PLINK2.
        bcftools view --no-version --regions X --apply-filters .,PASS -Ou "~{bcf}" \
            | bcftools annotate --no-version -x INFO,^FORMAT/GT -Oz -o chrX.gt.vcf.gz

        ## Step 2. Import chrX and split PAR.
        plink2 --vcf chrX.gt.vcf.gz --double-id --vcf-half-call missing \
            --lax-chrx-import --split-par b37 \
            --snps-only just-acgt --min-alleles 2 --max-alleles 2 \
            --set-all-var-ids '@:#:$r:$a' --rm-dup exclude-all \
            --make-pgen --threads 1 --memory 3000 --out chrX

        ## Step 3. Filter and prune non-PAR SNPs, then infer sex.
        # After splitting PAR, --chr X selects only non-PAR variants.
        plink2 --pfile chrX --chr X --geno 0.01 --maf 0.05 \
            --indep-pairwise 500kb 1 0.2 \
            --threads 1 --memory 3000 --out pruning

        plink2 --pfile chrX --chr X --extract pruning.prune.in \
            --check-sex max-female-xf=0.5 min-male-xf=0.7 cols=fid,xf \
            --threads 1 --memory 3000 --out inferred

        echo "Sex_inference: complete"
    >>>

    output {
        File sex_check = "inferred.sexcheck"
        File pruned_variants = "pruning.prune.in"
        Array[File] plink_logs = ["chrX.log", "pruning.log", "inferred.log"]
    }

    runtime {
        docker: "ytian820/chip_cad_genotype:1.1.0"
        cpu: 1
        memory: "4 GB"
        disks: "local-disk ~{disk_gb} SSD"
    }
}
