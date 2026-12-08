#--------------------------------------------------------------------------------------
#
#    Prepare GWAS for SMR
#
#--------------------------------------------------------------------------------------
#
# Pipeline:  12SMR | Rule: format_gwas (one job per GWAS)
#            Upstream:   09PREP-GWAS ({gwas}_hg38.tsv); cat_refs (1000G EUR hg38 .frq)
#            Downstream: smr
#
# Purpose:   Convert one GWAS to SMR .ma format (SNP A1 A2 freq b se p N):
#            - Take b from BETA, or log(OR) when only OR is given
#            - Drop non-rsIDs, duplicate rsIDs and alt contigs (clean_gwas())
#            - Set freq to the 1000G frequency of the GWAS A1; alleles and b are
#              unchanged (align_freq_to_ref())
#            - QC each SNP against 1000G (check_snp_frq(); counts per step in the log):
#              drop SNPs not in 1000G, with other alleles, A/T or C/G SNPs with MAF >=
#              ambig_maf_max or on the opposite strand, and SNPs whose GWAS FRQ differs
#              from 1000G by > max_frq_diff
#
# Inputs:    gwas         {gwas}_hg38.tsv (SNP, CHR, BP, A1, A2, FRQ, BETA or OR, SE, PVAL, N)
#            frq          1000G.EUR.hg38.frq
#
# Params:    ambig_maf_max  MAF threshold for strand-ambiguous SNPs (config: ambig_maf_max)
#            max_frq_diff   frequency-difference threshold (config: max_frq_diff)
#
# Outputs:   ma           {gwas}_hg38.ma
#
# Notes:     SMR checks alleles across the GWAS, eQTL and LD reference itself, so the
#            GWAS allele order is kept.
#
#--------------------------------------------------------------------------------------

## Set up logging for Snakemake
if (exists("snakemake")) {
  log_smk <- function() {
    if (exists("snakemake") && length(snakemake@log) != 0) {
      log <- file(snakemake@log[[1]], open = "wt")
      sink(log, append = TRUE)
      sink(log, append = TRUE, type = "message")
    }
  }
  log_smk()
}

message("\n\nMunge GWAS for SMR input ...")

##  Load packages, functions and variables  -------------------------------------------
library(tidyverse)

# Load functions
source(file.path(snakemake@scriptdir, "gwas_functions.R"))
source(file.path(snakemake@scriptdir, "smr_functions.R"))

# Input and output paths
gwas_in <- snakemake@input[["gwas"]]
frq_in <- snakemake@input[["frq"]]
gwas_out <- snakemake@output[[1]]
ambig_maf_max <- snakemake@params[["ambig_maf_max"]]
max_frq_diff <- snakemake@params[["max_frq_diff"]]

# Print what each variable is set to
message("\nVariables")
message("============================")
tibble(
  variable = c("gwas_in", "frq_in", "gwas_out", "ambig_maf_max", "max_frq_diff"),
  value    = c(gwas_in, frq_in, gwas_out, ambig_maf_max, max_frq_diff)) |>
  knitr::kable(format = "simple") |>
  cat(sep = "\n")
message("============================\n")

## Load data  -------------------------------------------------------------------------
message("Loading data ...\n")

gwas_tbl <- read_tsv(gwas_in, col_types = cols(.default = "c"))

# Effect size: BETA if present, otherwise log(OR)
if (!any(c("BETA", "OR") %in% names(gwas_tbl))) {
  stop("Neither BETA nor OR column found in GWAS file: ", gwas_in)
}

gwas_tbl <- gwas_tbl |>
  mutate(
    BP   = as.integer(BP),
    PVAL = as.numeric(PVAL),
    SE   = as.numeric(SE),
    N    = as.integer(N),
    FRQ  = as.numeric(FRQ),
    BETA = if ("BETA" %in% names(gwas_tbl)) as.numeric(BETA) else log(as.numeric(OR))
  )

gwas_tbl <- gwas_tbl |>
  dplyr::rename(b = BETA, se = SE, p = PVAL) |>
  dplyr::select(SNP, CHR, BP, A1, A2, FRQ, b, se, p, N)

frq_tbl <- read_table(frq_in, col_types = cols(.default = "c", MAF = "d", NCHROBS = "i"))

## GWAS checks  -----------------------------------------------------------------------
gwas_tbl <- clean_gwas(gwas_tbl)

# Join GWAS with reference frequencies by CHR and SNP
# GWAS alleles and b are kept as they are (most GWAS list the 1000G A2 first); only
# the frequency is set so that it refers to the GWAS A1
message("\nAppending freq info to GWAS ...\n")
mrg_tbl <- align_freq_to_ref(gwas_tbl, frq_tbl, by = c("CHR", "SNP"), freq_col = "freq",
                             data_frq_col = "FRQ", maf_max = ambig_maf_max,
                             max_frq_diff = max_frq_diff, label = "GWAS")

## Write outputs  ---------------------------------------------------------------------
# Keep SNPs that passed every QC step (counts in the table above)
message("Keeping SNPs that passed the 1000G QC ...\n")
result <- mrg_tbl |>
  dplyr::filter(qc_status == "pass") |>
  dplyr::select(SNP, A1, A2, freq, b, se, p, N)

message(str_glue("Writing GWAS in .ma format to {gwas_out} ..."))
write_tsv(result, gwas_out, na = "NA")
message("Done.")

#--------------------------------------------------------------------------------------
#--------------------------------------------------------------------------------------
