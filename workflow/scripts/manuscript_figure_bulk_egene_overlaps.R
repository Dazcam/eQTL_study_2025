#--------------------------------------------------------------------------------------
#
#    eGene overlap with O'Brien 2018 bulk fetal brain eQTL (Supp Fig 9)
#
#--------------------------------------------------------------------------------------
#
# Pipeline:  17MANUSCRIPT-FIGURES | Rule: bulk_egene_overlaps_fig
#            Upstream:   08 extract_unique_egenes (eGenes per cell type);
#                        08 overlap_obrien (bulk gene and transcript overlap per eGene);
#                        08 bulk_tested_genes (genes tested in bulk, per level)
#            Downstream: Supp Fig 9
#
# Purpose:   Per cell type, eGenes split into three stacked parts: significant in
#            O'Brien 2018 bulk fetal brain eQTL (light, bottom), tested in bulk but
#            not significant (dark, middle) and not tested in bulk (grey, top);
#            bar height = total eGenes. Labels: eGenes tested in bulk (top of the
#            coloured part) and eGenes significant in bulk (top of the light
#            part). Grouped in three blocks: L1, L2,
#            pseudotime bins (each in config cell_types order).
#            - eGenes with no overlap record count as not overlapping
#            - Tested in bulk (any SNP): A, gene in the O'Brien all-gene eQTL file;
#              B, at least one transcript of the gene in the all-transcript file
#              (same lists as the 08 bulk_enrichment test)
#            - Overlapping eGenes count as tested (logged if a list disagrees)
#            - Counting and plotting shared with the 08 report (functions.R)
#            A: gene-level bulk eQTL overlap
#            B: transcript-level bulk eQTL overlap
#            - Keeps only cell types in config['cell_types']
#            - Manuscript cell type labels (config manuscript_labels)
#
# Inputs:    egenes_per_celltype  One row per (cell_type, eGene), with level
#            overlap              One row per unique eGene: in_gene_bulk,
#                                 in_transcript_bulk
#            bulk_tested_gene     Genes tested in bulk, gene level (one ID per line)
#            bulk_tested_tx       Genes tested in bulk, transcript level
#            cell_types           config['cell_types'] (pipeline labels)
#            labels               config['manuscript_labels']
#
# Outputs:   out_file             Two-panel figure (TIFF, 600 dpi, LZW)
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

message("\n\nPlotting bulk eGene overlaps ...")

##  Load packages, functions and variables  -------------------------------------------
library(tidyverse)

# Load functions (join_bulk_overlap, count_bulk_overlap, plot_bulk_overlap)
source(file.path(snakemake@scriptdir, "functions.R"))

# Input and output paths
egenes_per_celltype_file <- snakemake@input[["egenes_per_celltype"]]
overlap_file             <- snakemake@input[["overlap"]]
bulk_tested_gene_file    <- snakemake@input[["bulk_tested_gene"]]
bulk_tested_tx_file      <- snakemake@input[["bulk_tested_tx"]]
cell_types               <- unlist(snakemake@params[["cell_types"]])
manuscript_labels        <- snakemake@params[["labels"]]
out_file                 <- snakemake@output[[1]]

# Print what each variable is set to
message("\nVariables")
message("============================")
tibble(
  variable = c("egenes_per_celltype_file", "overlap_file", "bulk_tested_gene_file",
               "bulk_tested_tx_file", "cell_types", "labels", "out_file"),
  value    = c(egenes_per_celltype_file, overlap_file, bulk_tested_gene_file,
               bulk_tested_tx_file,
               paste(cell_types, collapse = ", "), paste(names(manuscript_labels), unlist(manuscript_labels), sep = " -> ", collapse = ", "), out_file)) |>
  knitr::kable(format = "simple") |>
  cat(sep = "\n")
message("============================\n")

## Read, filter and join  ---------------------------------------------------------------
# egenes_per_celltype: one row per (cell_type, eGene)
# overlap: one row per unique eGene across all cell types (no cell_type column)
egenes_per_celltype <- read_tsv(egenes_per_celltype_file, show_col_types = FALSE)
overlap             <- read_tsv(overlap_file, show_col_types = FALSE)

# Genes tested in bulk at each level (IDs without version suffix)
bulk_tested_gene <- read_lines(bulk_tested_gene_file)
bulk_tested_tx   <- read_lines(bulk_tested_tx_file)
message("Genes tested in bulk: gene level ", length(bulk_tested_gene),
        ", transcript level ", length(bulk_tested_tx))

# Keep only config cell types (pipeline labels, so filter before relabelling)
file_cell_types <- unique(egenes_per_celltype$cell_type)
message("Cell types in eGene file: ", paste(sort(file_cell_types), collapse = ", "))

not_in_config <- setdiff(file_cell_types, cell_types)
if (length(not_in_config) > 0) {
  message("Dropping cell types not in config['cell_types']: ",
          paste(not_in_config, collapse = ", "))
}
not_in_file <- setdiff(cell_types, file_cell_types)
if (length(not_in_file) > 0) {
  message("WARNING: config cell types absent from the eGene file: ",
          paste(not_in_file, collapse = ", "))
}

egenes_per_celltype <- egenes_per_celltype |>
  filter(cell_type %in% cell_types)

if (nrow(egenes_per_celltype) == 0) {
  stop("No rows left after filtering to config['cell_types']. ",
       "Check the cell_types param is passed and that names match the eGene file.")
}

joined <- join_bulk_overlap(egenes_per_celltype, overlap, bulk_tested_gene, bulk_tested_tx)

n_unmatched <- sum(is.na(joined$in_gene_bulk))
if (n_unmatched > 0) {
  message("WARNING: ", n_unmatched, " (cell_type, phenotype_id) rows had no matching overlap ",
          "record. Check both files came from the same extract_unique_egenes run.")
}

# An eGene significant in bulk must have been tested there; log any disagreement
n_sig_not_tested_gene <- joined |> filter(in_gene_bulk %in% TRUE, !tested_gene_bulk) |>
  distinct(phenotype_id) |> nrow()
n_sig_not_tested_tx   <- joined |> filter(in_transcript_bulk %in% TRUE, !tested_transcript_bulk) |>
  distinct(phenotype_id) |> nrow()
message("Unique eGenes significant in bulk but not in the tested list (counted as tested): ",
        "gene level ", n_sig_not_tested_gene, ", transcript level ", n_sig_not_tested_tx)

celltype_overlap <- count_bulk_overlap(joined)

message("\neGene counts per cell type:")
celltype_overlap |>
  mutate(cell_type = relabel_cell_types(cell_type, manuscript_labels)) |>
  knitr::kable(format = "simple", align = "l") |>
  cat(sep = "\n")

## Plot  --------------------------------------------------------------------------------
# Shared with the 08 replication_bulk report (functions.R)
final_plot <- plot_bulk_overlap(celltype_overlap, cell_types, manuscript_labels)

## Save  --------------------------------------------------------------------------------
message("\nWriting: ", out_file)
ggsave(
  filename    = out_file,
  plot        = final_plot,
  width       = 8,
  height      = 10,
  units       = "in",
  dpi         = 600,
  device      = "tiff",
  compression = "lzw"
)

message("Done.")

#--------------------------------------------------------------------------------------
#--------------------------------------------------------------------------------------
