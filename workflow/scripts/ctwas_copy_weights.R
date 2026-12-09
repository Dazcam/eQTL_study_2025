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
#            - Take the .wgt.RDat files listed in the .pos file (no empty placeholders)
#            - Keep genes whose lasso CV p-value is < lasso_cv_p (cTWAS uses the lasso
#              weights only); genes without a lasso CV p-value are dropped. lasso_cv_p
#              null in the config switches the filter off (all genes copied)
#            - Log how many genes each step drops
#
# Inputs:    pos          FUSION .pos file for the cell type
#            src_dir      13TWAS-WEIGHTS weights folder for the cell type
#
# Params:    dest_dir     cTWAS weights folder (emptied first)
#            lasso_cv_p   lasso CV p-value threshold (config: ctwas: copy_fusion_weights)
#
# Outputs:   done         Sentinel file
#            qc           Per-gene lasso CV r2, p-value and status (.tsv)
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

# Load functions
source(file.path(snakemake@scriptdir, "twas_weights_functions.R"))
source(file.path(snakemake@scriptdir, "ctwas_functions.R"))

# Input and output paths
pos_in <- snakemake@input[["pos"]]
src_dir <- snakemake@params[["src_dir"]]
dest_dir <- snakemake@params[["dest_dir"]]
lasso_cv_p <- snakemake@params[["lasso_cv_p"]]
lasso_cv_p <- if (is.null(lasso_cv_p)) NA_real_ else as.numeric(lasso_cv_p)
qc_out <- snakemake@output[["qc"]]
done_out <- snakemake@output[["done"]]

# Print what each variable is set to
message("\nVariables")
message("============================")
tibble(
  variable = c("pos_in", "src_dir", "dest_dir", "lasso_cv_p", "qc_out", "done_out"),
  value    = c(pos_in, src_dir, dest_dir, lasso_cv_p, qc_out, done_out)) |>
  knitr::kable(format = "simple") |>
  cat(sep = "\n")
message("============================\n")

## Lasso CV per gene  -----------------------------------------------------------------
pos_tbl <- read_tsv(pos_in, col_types = cols(.default = "c"))
message("Genes with weights in the .pos file: ", nrow(pos_tbl))

qc_tbl <- map_dfr(file.path(src_dir, pos_tbl$WGT), read_fusion_wgt, models = "lasso") |>
  mutate(file = pos_tbl$WGT,
         status = classify_lasso_cv(pval_lasso, p_max = lasso_cv_p)) |>
  dplyr::select(gene, file, n_snps_cis, n_snps_lasso, rsq_lasso, pval_lasso, status)

if (is.na(lasso_cv_p)) message("\nLasso CV filter off (lasso_cv_p: null): all genes copied")
message("\n=== Lasso CV filter (", nrow(qc_tbl), " genes in) ===")
tibble(step = c("no_lasso_cv", "lasso_cv_p"),
       description = c("No lasso CV p-value",
                       paste0("Lasso CV p-value >= ", lasso_cv_p))) |>
  mutate(removed = map_int(step, \(x) sum(qc_tbl$status == x)),
         remaining = nrow(qc_tbl) - cumsum(removed)) |>
  knitr::kable(format = "simple") |>
  paste(collapse = "\n") |>
  message()
message("Genes passing: ", sum(qc_tbl$status == "pass"))
message("========================================\n")

## Copy  ------------------------------------------------------------------------------
# cTWAS loads every file in dest_dir, so empty it first
unlink(dest_dir, recursive = TRUE)
dir.create(dest_dir, recursive = TRUE)

keep_files <- qc_tbl |> dplyr::filter(status == "pass") |> pull(file)
copied <- file.copy(file.path(src_dir, keep_files), dest_dir)
if (!all(copied)) stop(sum(!copied), " weight files could not be copied to ", dest_dir)
message("Copied ", sum(copied), " weight files to ", dest_dir)

## Write outputs  ---------------------------------------------------------------------
write_tsv(qc_tbl, qc_out)
file.create(done_out)
message("Done.")

#--------------------------------------------------------------------------------------
#--------------------------------------------------------------------------------------
