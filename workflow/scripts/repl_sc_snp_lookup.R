#--------------------------------------------------------------------------------------
#
#    Create hg38 SNP lookup table for sig. eQTL
#
#--------------------------------------------------------------------------------------
#
# Pipeline:  07REPLICATION-SC | Rule: snp_lookup (one job per cell type)
#            Upstream:   05TENSORQTL tensorqtl_perm, convert_genotypes (.pvar)
#            Downstream: atac_enrich
#
# Purpose:   - Load the cell type's sig. eQTL (qval < 0.05)
#            - Take each lead SNP's hg38 position from the genotype .pvar, i.e. the
#              variant tensorQTL tested (end = start + REF length - 1)
#            - Keep SNPs on standard chromosomes (1-22, X, Y)
#
# Inputs:    qtl_perm   tensorQTL permutation output for the cell type
#            pvar       genotype .pvar used by tensorQTL (05 convert_genotypes)
#
# Outputs:   out_file   rds: refsnp_id, chr_name, chrom_start, chrom_end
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

message("\n\nObtain SNP lookup file for cell-specific sig. eQTL ...")

##  Load packages, functions and variables  -------------------------------------------
library(tidyverse)

# Input and output paths
qtl_perm  <- snakemake@input[["qtl_perm"]]
pvar_file <- snakemake@input[["pvar"]]
out_file  <- as.character(snakemake@output)
cell_type <- snakemake@wildcards[["cell_type"]]

# Print what each variable is set to
message("\nVariables")
message("============================")
tibble(
  variable = c("qtl_perm", "pvar_file", "out_file", "cell_type"),
  value    = c(qtl_perm, pvar_file, out_file, cell_type)) |>
  knitr::kable(format = "simple") |>
  cat(sep = "\n")
message("============================\n")

message("\n--- Generating SNP lookup file ---")
message("\nProcessing: ", qtl_perm)

##  Load sig. eQTL  ---------------------------------------------------------------------
my_eqtl <- read_tsv(qtl_perm, show_col_types = FALSE) |>
  dplyr::filter(qval < 0.05) |>
  dplyr::select(variant_id)

n_no_id <- sum(my_eqtl$variant_id == ".")
message("Lead SNPs with no rsID ('.') dropped: ", n_no_id)
my_eqtl <- dplyr::filter(my_eqtl, variant_id != ".")

if (nrow(my_eqtl) == 0) {
  message("No significant eQTLs found for ", cell_type)
  quit(save = "no", status = 0)
}

##  Look up hg38 coordinates  -----------------------------------------------------------
message("Reading genotype .pvar ...")
pvar_head <- readLines(pvar_file, n = 10000)
n_meta    <- sum(startsWith(pvar_head, "##"))
if (n_meta == length(pvar_head) || !startsWith(pvar_head[n_meta + 1], "#CHROM")) {
  stop("No #CHROM header line found after the ## lines in ", pvar_file)
}
message("Skipping ", n_meta, " ## header lines")
pvar <- read_tsv(pvar_file, skip = n_meta,
                 col_select = c("#CHROM", "POS", "ID", "REF"),
                 col_types = cols(.default = col_character()), show_col_types = FALSE)
names(pvar) <- c("chr_name", "chrom_start", "refsnp_id", "ref")

snp_lookup_hg38 <- pvar |>
  dplyr::filter(refsnp_id %in% my_eqtl$variant_id) |>
  mutate(chrom_start = as.integer(chrom_start),
         chrom_end   = chrom_start + nchar(ref) - 1L,
         chr_name    = str_remove(chr_name, "^chr")) |>
  dplyr::select(refsnp_id, chr_name, chrom_start, chrom_end)
rm(pvar)

n_lead <- n_distinct(my_eqtl$variant_id)
message("Lead SNPs: ", n_lead, "; found in .pvar: ", n_distinct(snp_lookup_hg38$refsnp_id),
        "; not found: ", n_lead - n_distinct(snp_lookup_hg38$refsnp_id))
if (anyDuplicated(snp_lookup_hg38$refsnp_id)) {
  stop("SNP IDs matching more than one .pvar record")
}

message("Filtering SNPs ...")
snp_lookup_hg38_filt <- snp_lookup_hg38 |>
  dplyr::filter(chr_name %in% c(1:22, "X", "Y")) |>
  mutate(chr_name = paste0("chr", chr_name)) |>
  distinct()
message(nrow(snp_lookup_hg38) - nrow(snp_lookup_hg38_filt),
        " eQTL removed due to non-standard chr annotation.")

##  Write output  ----------------------------------------------------------------------
message("Number of SNPs retained: ", nrow(snp_lookup_hg38_filt))
message("Writing SNP list ...")
write_rds(snp_lookup_hg38_filt, out_file)
message('Done.')

#--------------------------------------------------------------------------------------
#--------------------------------------------------------------------------------------
