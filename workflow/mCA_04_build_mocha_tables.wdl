version 1.0

# Build the two tables the MoChA workflow reads (mode = "vcf", one batch); no phenotype.
# Sample table: sample_id, computed_gender, call_rate; one row per sample in the original sample table.
#   computed_gender: SNPSEX from mCA_03 (1 -> M, 2 -> F).
#   call_rate: call_rate column of the original sample table (0-1), joined by sample ID.
# Batch table: batch_id, vcf, vcf_index; one row with the gs:// paths of the mCA_02 BCF and index.
# Inputs: .sexcheck from mCA_03; original sample table TSV (entity:sample_id, call_rate);
#         mCA_02 BCF and index paths as strings, so the files are not localized.
# No checks here; the output tables are reviewed manually before running MoChA.

# Part 1. Workflow inputs and outputs
workflow BuildMochaTables {
    input {
        File sex_check
        File sample_table
        String bcf_path
        String bcf_index_path
    }

    call BuildTables {
        input:
            sex_check = sex_check,
            sample_table = sample_table,
            bcf_path = bcf_path,
            bcf_index_path = bcf_index_path
    }

    output {
        File mocha_sample_tsv = BuildTables.mocha_sample_tsv
        File mocha_batch_tsv = BuildTables.mocha_batch_tsv
    }
}

# Part 2. Join sex and call rate, then write both tables
task BuildTables {
    input {
        File sex_check
        File sample_table
        String bcf_path
        String bcf_index_path
    }

    command <<<
        set -euo pipefail
        echo "Build MoChA sample table (sample_id, computed_gender, call_rate) and batch table"
        echo "SNPSEX 1 -> M, 2 -> F; call_rate from the original sample table"

        Rscript - <<'RS'
        library(tidyverse)

        ## Step 1. Import inferred sex (mCA_03) and call rate.
        # .sexcheck columns: #FID  IID  PEDSEX  SNPSEX  STATUS  F
        sex_check <- read_tsv("~{sex_check}", col_types = cols(.default = col_character()))

        # Same sample ID cleaning as Obtain_mCA_sample_list.R.
        sample_table <- read_tsv("~{sample_table}", col_types = cols(.default = col_character())) %>%
            dplyr::select(`entity:sample_id`, call_rate) %>%
            mutate(
                `entity:sample_id` = str_remove(`entity:sample_id`, "_[12]$"),
                call_rate = as.numeric(call_rate))

        ## Step 2. Join inferred sex to every sample; SNPSEX 1 -> M, 2 -> F.
        mocha_sample <- sample_table %>%
            left_join(
                sex_check,
                by = c("entity:sample_id" = "IID"),
                relationship = "one-to-one",
                na_matches = "never") %>%
            transmute(
                sample_id = `entity:sample_id`,
                computed_gender = case_when(SNPSEX == "1" ~ "M", SNPSEX == "2" ~ "F"),
                call_rate = call_rate)

        ## Step 3. Write the sample table and the one-row batch table.
        write_tsv(mocha_sample, "N5871cohort.mocha_sample.tsv")

        mocha_batch <- tibble(
            batch_id = "N5871cohort",
            vcf = "~{bcf_path}",
            vcf_index = "~{bcf_index_path}")
        write_tsv(mocha_batch, "N5871cohort.mocha_batch.tsv")
        RS

        echo "Build_mocha_tables: complete"
    >>>

    output {
        File mocha_sample_tsv = "N5871cohort.mocha_sample.tsv"
        File mocha_batch_tsv = "N5871cohort.mocha_batch.tsv"
    }

    runtime {
        docker: "ytian820/chip_cad_genotype:1.1.0"
        cpu: 1
        memory: "4 GB"
        disks: "local-disk 20 SSD"
    }
}
