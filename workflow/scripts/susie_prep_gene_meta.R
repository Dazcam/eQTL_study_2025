#--------------------------------------------------------------------------------------
#
#    Create gene metadata file for SuSiE fine-mapping
#
#--------------------------------------------------------------------------------------
#
# Pipeline:  10SUSIE | Rule: prep_susie_gene_meta (one job per cell type)
#            Upstream:   05TENSORQTL (prep_input expression bed); gene_lookup sheet
#            Downstream: run_susie, susie_report; 12SMR create_query;
#                        16TABLES SuSiE diagnostics table
#
# Purpose:   - Take every gene in the cell type's expression bed
#            - Set phenotype_pos to the TSS: the bed start column, which holds the
#              TSS used to build the bed (gene start on + strand, end on - strand)
#            - Add strand from the gene lookup and check it gives the same TSS
#
# Inputs:    gex_in       tensorQTL expression bed (#Chr, start, end, TargetID, samples)
#            lookup_in    Gene lookup sheet (ensembl_gene_id, start_position,
#                         end_position, strand)
#
# Outputs:   meta_out     TSV: phenotype_id, group_id, gene_id, chromosome,
#                         phenotype_pos, strand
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

message("\n\nCreating the gene metadata file for all genes in the expression bed ...")

##  Load packages, functions and variables  -------------------------------------------
library(tidyverse)

# Input and output paths
gex_in    <- snakemake@input[["bed"]]
lookup_in <- snakemake@input[["gene_lookup"]]
meta_out  <- snakemake@output[[1]]
cell_type <- snakemake@wildcards[["cell_type"]]

# Print what each variable is set to
message("\nVariables")
message("============================")
tibble(
  variable = c("gex_in", "lookup_in", "meta_out", "cell_type"),
  value    = c(gex_in, lookup_in, meta_out, cell_type)) |>
  knitr::kable(format = "simple") |>
  cat(sep = "\n")
message("============================\n")

##  Gene positions from the expression bed  ---------------------------------------------
message("Loading gene expression bed ...")
bed_tbl <- read_tsv(gex_in, col_select = 1:4, show_col_types = FALSE) |>
  dplyr::rename(chromosome = `#Chr`, phenotype_pos = start, phenotype_id = TargetID) |>
  dplyr::select(phenotype_id, chromosome, phenotype_pos)
message("Genes in the expression bed: ", nrow(bed_tbl))

if (anyDuplicated(bed_tbl$phenotype_id)) stop("Duplicated gene IDs in ", gex_in)

##  Strand from the gene lookup  --------------------------------------------------------
message("Loading gene lookup ...")
lookup_tbl <- read_tsv(lookup_in, show_col_types = FALSE) |>
  dplyr::select(ensembl_gene_id, start_position, end_position, strand) |>
  distinct()

meta_tbl <- bed_tbl |>
  left_join(lookup_tbl, by = c("phenotype_id" = "ensembl_gene_id"))

if (anyDuplicated(meta_tbl$phenotype_id)) {
  stop("Genes with more than one position or strand in ", lookup_in)
}

n_missing <- sum(is.na(meta_tbl$strand))
if (n_missing > 0) stop(n_missing, " genes in the expression bed are not in the gene lookup")

# The bed start must be the strand-aware TSS from the lookup
n_mismatch <- meta_tbl |>
  filter(phenotype_pos != if_else(strand == 1, start_position, end_position)) |>
  nrow()
message("Genes whose bed start differs from the lookup TSS: ", n_mismatch)
if (n_mismatch > 0) stop("Bed start and lookup TSS disagree for ", n_mismatch, " genes")

message("Strand counts:")
meta_tbl |> count(strand) |> knitr::kable(format = "simple") |> cat(sep = "\n")

##  Write output  -----------------------------------------------------------------------
message("\nWriting gene metadata file ...")
meta_tbl |>
  dplyr::mutate(group_id = phenotype_id, gene_id = phenotype_id) |>
  dplyr::select(phenotype_id, group_id, gene_id, chromosome, phenotype_pos, strand) |>
  write_tsv(meta_out)

message("Done.")

#--------------------------------------------------------------------------------------
#--------------------------------------------------------------------------------------
