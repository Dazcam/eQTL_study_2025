#--------------------------------------------------------------------------------------
#
#    Copy FUSION weights for cTWAS
#
#--------------------------------------------------------------------------------------
#
# Pipeline:  14CTWAS | Rule: copy_fusion_weights (one job per cell type)
#            Upstream:   13TWAS-WEIGHTS make_pos_file (.pos lists the real weight files)
#            Downstream: run_ctwas
#
# Purpose:   Copy the weights cTWAS should use into a clean folder (cTWAS loads every
#            file in it):
#            - Take the .wgt.RDat files listed in the .pos file (genes with weights
#              only, no empty placeholders)
#            - Empty the destination folder, copy the files and stop if any fail
#
# Inputs:    pos          FUSION .pos file for the cell type
#            src_dir      13TWAS-WEIGHTS weights folder for the cell type
#
# Params:    dest_dir     cTWAS weights folder (emptied first)
#
# Outputs:   done         Sentinel file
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

message("\n\nCopying FUSION weights for cTWAS ...")

##  Load packages, functions and variables  -------------------------------------------
library(tidyverse)

# Input and output paths
pos_in <- snakemake@input[["pos"]]
src_dir <- snakemake@params[["src_dir"]]
dest_dir <- snakemake@params[["dest_dir"]]
done_out <- snakemake@output[["done"]]

# Print what each variable is set to
message("\nVariables")
message("============================")
tibble(
  variable = c("pos_in", "src_dir", "dest_dir", "done_out"),
  value    = c(pos_in, src_dir, dest_dir, done_out)) |>
  knitr::kable(format = "simple") |>
  cat(sep = "\n")
message("============================\n")

## Copy  ------------------------------------------------------------------------------
pos_tbl <- read_tsv(pos_in, col_types = cols(.default = "c"))
message("Genes with weights in the .pos file: ", nrow(pos_tbl))
if (nrow(pos_tbl) == 0) stop("No genes with weights in ", pos_in)

# cTWAS loads every file in dest_dir, so empty it first
unlink(dest_dir, recursive = TRUE)
dir.create(dest_dir, recursive = TRUE)

copied <- file.copy(file.path(src_dir, pos_tbl$WGT), dest_dir)
if (!all(copied)) stop(sum(!copied), " weight files could not be copied to ", dest_dir)
message("Copied ", sum(copied), " weight files to ", dest_dir)

file.create(done_out)
message("Done.")

#--------------------------------------------------------------------------------------
#--------------------------------------------------------------------------------------
