#--------------------------------------------------------------------------------------
#
#    Prepare expression and gene coordinate files for FUSION
#
#--------------------------------------------------------------------------------------
#
# Pipeline:  13TWAS-WEIGHTS | Rule: prep_exp_data (one job per cell type)
#            Upstream:   05TENSORQTL prep_input (quantile-normalised expression bed);
#                        gene_lookup sheet
#            Downstream: compute_weights, make_pos_file
#
# Purpose:   - Transpose the tensorQTL expression bed to PLINK phenotype format
#              (FID, IID, one column per gene) for FUSION.compute_weights.R
#            - Write gene coordinates from the gene lookup for every gene in the
#              expression file; compute_weights adds the cis window to start and end
#              - coord_mode gene_body: gene start and end
#              - coord_mode tss: start = end = TSS (start on + strand, end on - strand)
#            - Check the lookup TSS equals the expression bed start (the TSS tensorQTL
#              used) and the chromosomes agree
#
# Inputs:    expr_in      Quantile-normalised expression bed: #Chr, start, end,
#                         TargetID, then one column per sample. Same input as
#                         tensorQTL. Not covariate-corrected; covariates go to FUSION
#                         via --covar
#            lookup_in    Gene lookup sheet (ensembl_gene_id, chromosome_name,
#                         start_position, end_position, strand)
#            coord_mode   gene_body or tss
#
# Outputs:   expr_out     PLINK-format expression file: FID, IID, one column per gene
#            coord_out    Gene coordinate file: chr, start, end, gene_id
#
# Notes:     run_test = TRUE keeps a random subset of 50 genes for testing.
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

message("\n\nCreating PLINK-ready expression data and gene coordinate file for FUSION ...")

##  Load packages, functions and variables  -------------------------------------------
library(tidyverse)

# Load functions
source(file.path(snakemake@scriptdir, "twas_weights_functions.R"))

# Input and output paths
expr_in <- snakemake@input[["expr"]]
lookup_in <- snakemake@input[["gene_lookup"]]
expr_out <- snakemake@output[["exp"]]
coord_out <- snakemake@output[["coord"]]
run_test <- isTRUE(snakemake@params[["run_test"]]) # Option to run on 50 genes for testing
coord_mode <- snakemake@params[["coord_mode"]]

# Print what each variable is set to
message("\nVariables")
message("============================")
tibble(
  variable = c("expr_in", "lookup_in", "expr_out", "coord_out", "run_test", "coord_mode"),
  value    = c(expr_in, lookup_in, expr_out, coord_out, run_test, coord_mode)) |>
  knitr::kable(format = "simple") |>
  cat(sep = "\n")
message("============================\n")

##  Read expression data  -------------------------------------------------------------
message("Reading expression file ...")
expr_tbl <- read_tsv(expr_in, show_col_types = FALSE)

if (run_test) {
  message("Running with only a subset of genes for testing ...")
  message("Genes before: ", nrow(expr_tbl))
  expr_tbl <- dplyr::slice_sample(expr_tbl, n = 50)
  message("Genes after: ", nrow(expr_tbl))
}

##  Convert to PLINK format  ----------------------------------------------------------
coord_cols <- c("#Chr", "start", "end", "TargetID")
sample_cols <- setdiff(colnames(expr_tbl), coord_cols)

message("Converting expression data to PLINK format ...")
expr_plink_tbl <- expr_tbl |>
  dplyr::select(TargetID, all_of(sample_cols)) |>
  to_plink_pheno(id_col = "TargetID")

message("Saving PLINK phenotype file ...")
write_tsv(expr_plink_tbl, expr_out)

##  Gene coordinates from the gene lookup  ---------------------------------------------
if (!coord_mode %in% c("gene_body", "tss")) stop("coord_mode must be gene_body or tss")

message("Loading gene lookup ...")
lookup_tbl <- read_tsv(lookup_in, show_col_types = FALSE) |>
  dplyr::select(ensembl_gene_id, chromosome_name, start_position, end_position, strand) |>
  distinct()

gene_ids <- expr_tbl$TargetID
coord_tbl <- expr_tbl |>
  dplyr::select(bed_chr = `#Chr`, bed_start = start, gene_id = TargetID) |>
  left_join(lookup_tbl, by = c("gene_id" = "ensembl_gene_id"))

if (anyDuplicated(coord_tbl$gene_id)) {
  stop("Genes with more than one position or strand in ", lookup_in)
}
n_missing <- sum(is.na(coord_tbl$strand))
if (n_missing > 0) stop(n_missing, " genes in the expression bed are not in the gene lookup")

# The bed holds the strand-aware TSS from the same lookup
coord_tbl <- coord_tbl |>
  mutate(chr = str_remove(as.character(chromosome_name), "^chr"),
         tss = if_else(strand == 1, start_position, end_position))
n_mismatch <- coord_tbl |>
  dplyr::filter(tss != bed_start | chr != str_remove(as.character(bed_chr), "^chr")) |>
  nrow()
message("Genes whose bed position differs from the lookup TSS: ", n_mismatch)
if (n_mismatch > 0) stop("Bed and lookup disagree for ", n_mismatch, " genes")

message("Writing ", coord_mode, " coordinates ...")
gene_coord <- coord_tbl |>
  mutate(start = if (coord_mode == "tss") tss else start_position,
         end   = if (coord_mode == "tss") tss else end_position) |>
  dplyr::select(chr, start, end, gene_id)

##  Save gene coordinates  ------------------------------------------------------------
message("Saving gene coordinate file ...")
write_tsv(gene_coord, coord_out)

message(str_glue("Generated {expr_out} with {nrow(expr_plink_tbl)} samples and {length(gene_ids)} genes\n"))
message(str_glue("Generated {coord_out} with {nrow(gene_coord)} genes\n"))
message("Done.")

#--------------------------------------------------------------------------------------
#--------------------------------------------------------------------------------------
