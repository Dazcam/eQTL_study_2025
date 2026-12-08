#--------------------------------------------------------------------------------------
#
#    SNP list for FUSION weights
#
#--------------------------------------------------------------------------------------
#
# Pipeline:  13TWAS-WEIGHTS | Rule: make_snplist (one job)
#            Upstream:   12SMR calc_geno_freq (.afreq); 12SMR cat_refs (1000G EUR hg38
#                        .frq)
#            Downstream: compute_weights (--extract)
#
# Purpose:   List the genotype SNPs FUSION may use, after the same QC against 1000G as
#            SMR and cTWAS (qc_snps_against_ref(); counts per step in the log):
#            - Drop rsIDs that appear more than once in the genotypes
#            - Drop SNPs not in 1000G, with other alleles, A/T or C/G SNPs with MAF >=
#              ambig_maf_max or on the opposite strand, and SNPs whose ALT frequency in
#              the final 134 donors differs from 1000G by > max_frq_diff
#
# Inputs:    afreq          ALT allele frequencies in the final 134 donors (plink2 --freq)
#            frq            1000G.EUR.hg38.frq
#
# Params:    ambig_maf_max  MAF threshold for strand-ambiguous SNPs (config: ambig_maf_max)
#            max_frq_diff   frequency-difference threshold (config: max_frq_diff)
#
# Outputs:   snp_lst        rsIDs that pass, one per line, no header
#
# Notes:     The weights use the genotype alleles unchanged (A1 = ALT); cTWAS aligns
#            them to its LD reference itself.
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

message("\n\nMaking the SNP list for FUSION weights ...")

##  Load packages, functions and variables  -------------------------------------------
library(tidyverse)

# Load functions
source(file.path(snakemake@scriptdir, "gwas_functions.R"))

# Input and output paths
afreq_in <- snakemake@input[["afreq"]]
frq_in <- snakemake@input[["frq"]]
snp_lst_out <- snakemake@output[[1]]
ambig_maf_max <- snakemake@params[["ambig_maf_max"]]
max_frq_diff <- snakemake@params[["max_frq_diff"]]

# Print what each variable is set to
message("\nVariables")
message("============================")
tibble(
  variable = c("afreq_in", "frq_in", "snp_lst_out", "ambig_maf_max", "max_frq_diff"),
  value    = c(afreq_in, frq_in, snp_lst_out, ambig_maf_max, max_frq_diff)) |>
  knitr::kable(format = "simple") |>
  cat(sep = "\n")
message("============================\n")

## Load data  -------------------------------------------------------------------------
message("Loading data ...")
frq_tbl <- read_table(frq_in, col_types = cols(.default = "c", MAF = "d", NCHROBS = "i"))

# The weights are per ALT allele, so A1 = ALT and Freq is the ALT frequency
snp_tbl <- read_tsv(afreq_in, col_types = cols(.default = "c", ALT_FREQS = "d")) |>
  dplyr::select(SNP = ID, A1 = ALT, A2 = REF, Freq = ALT_FREQS)
message("Genotype SNPs: ", nrow(snp_tbl))

## QC  --------------------------------------------------------------------------------
# --extract works on IDs, so an rsID listed twice would bring in both variants
dup_ids <- unique(snp_tbl$SNP[duplicated(snp_tbl$SNP)])
message("Genotype rsIDs appearing more than once (removed): ", length(dup_ids))
snp_tbl <- snp_tbl |> dplyr::filter(!SNP %in% dup_ids)

message("QC SNPs against 1000G ...")
snp_tbl <- qc_snps_against_ref(snp_tbl, frq_tbl, frq_col = "Freq",
                               maf_max = ambig_maf_max, max_frq_diff = max_frq_diff,
                               label = "Genotype")

## Write outputs  ---------------------------------------------------------------------
message("Writing SNPs that passed the 1000G QC to ", snp_lst_out, " ...")
snp_tbl |>
  dplyr::filter(qc_status == "pass") |>
  dplyr::select(SNP) |>
  write_tsv(snp_lst_out, col_names = FALSE)
message("Done.")

#--------------------------------------------------------------------------------------
#--------------------------------------------------------------------------------------
