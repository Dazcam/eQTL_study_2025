#--------------------------------------------------------------------------------------
#
#    Enrichment of fetal eGenes among O'Brien 2018 bulk eGenes and eTranscript genes
#
#--------------------------------------------------------------------------------------
#
# Pipeline:  08REPLICATION-BULK | Rule: bulk_enrichment (single job)
#            Upstream:   05 tensorqtl_perm (genes tested per cell type);
#                        extract_unique_egenes; bulk_tested_genes
#            Downstream: None (reviewer response)
#
# Purpose:   Per cell type and bulk level (gene, transcript), test whether fetal
#            eGenes overlap O'Brien 2018 bulk hits more than expected from the set
#            sizes alone
#            - Background: genes tested in that cell type (permutation output) and
#              in bulk at that level (any SNP)
#            - Bulk hits: TblS2 eGenes (gene level); genes with >= 1 significant
#              transcript in TblS3 (transcript level)
#            - Coverage: share of the cell type's eGenes in the background (i.e.
#              tested in bulk at that level)
#            - 2 x 2 table over the background: fetal eGene (yes/no) x bulk hit
#              (yes/no); one-sided Fisher's exact test (hypergeometric, greater),
#              odds ratio and 95% CI from the two-sided test; BH across cell types
#              within each level
#
# Inputs:    perm_files           tensorQTL permutation output per cell type
#            egenes_per_celltype  extract_unique_egenes output
#            obrien_supp          O'Brien 2018 supplementary tables (xlsx)
#            bulk_tested_gene     genes tested in bulk, gene level
#            bulk_tested_tx       genes tested in bulk, transcript level
#
# Outputs:   output               TSV, one row per cell type x bulk level; n_egenes
#                                 counts eGenes in the background (tested in bulk),
#                                 n_egenes_total all eGenes in the cell type
#
# Notes:     Bulk hits not in the bulk tested list are added to it (logged), so a
#            hit is never outside its own background. Gene IDs are compared without
#            version suffixes.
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

message("\n\nTesting enrichment of fetal eGenes among O'Brien 2018 bulk hits ...")

##  Load packages  --------------------------------------------------------------------
library(tidyverse)
library(readxl)

##  Variables  ------------------------------------------------------------------------
perm_files               <- snakemake@input[["perm_files"]]
egenes_per_celltype_file <- snakemake@input[["egenes_per_celltype"]]
obrien_supp_file         <- snakemake@input[["obrien_supp"]]
bulk_tested_gene_file    <- snakemake@input[["bulk_tested_gene"]]
bulk_tested_tx_file      <- snakemake@input[["bulk_tested_tx"]]
cell_types               <- unlist(snakemake@params[["cell_types"]])
out_file                 <- snakemake@output[[1]]

names(perm_files) <- cell_types

message("\nVariables")
message("============================")
tibble(
  variable = c("n_cell_types", "egenes_per_celltype_file", "obrien_supp_file",
               "bulk_tested_gene_file", "bulk_tested_tx_file", "out_file"),
  value    = c(length(cell_types), egenes_per_celltype_file, obrien_supp_file,
               bulk_tested_gene_file, bulk_tested_tx_file, out_file)) |>
  knitr::kable(format = "simple") |>
  cat(sep = "\n")
message("============================\n")

##  Functions  ------------------------------------------------------------------------
strip_version <- function(x) sub("\\..*$", "", x)

# Genes tested in one cell type: every phenotype in its permutation output
read_tested_genes <- function(file_path) {
  read_tsv(file_path, col_select = "phenotype_id", show_col_types = FALSE) |>
    pull(phenotype_id) |>
    strip_version() |>
    unique()
}

# 2 x 2 test over the background shared by both studies
test_enrichment <- function(sc_tested, sc_egenes, bulk_tested, bulk_hits) {
  background <- intersect(sc_tested, bulk_tested)
  egenes     <- intersect(sc_egenes, background)
  hits       <- intersect(bulk_hits, background)
  k <- length(intersect(egenes, hits))
  n <- length(egenes)
  K <- length(hits)
  N <- length(background)
  tbl <- matrix(c(k, n - k, K - k, N - n - K + k), nrow = 2,
                dimnames = list(egene = c("yes", "no"), bulk_hit = c("yes", "no")))
  two_sided <- fisher.test(tbl)
  tibble(
    n_background       = N,
    n_egenes           = n,
    n_bulk_hits        = K,
    n_overlap          = k,
    prop_egenes_hit    = k / n,
    prop_background_hit = K / N,
    expected_overlap   = n * K / N,
    fold_enrichment    = k / (n * K / N),
    odds_ratio         = unname(two_sided$estimate),
    or_ci_low          = two_sided$conf.int[1],
    or_ci_high         = two_sided$conf.int[2],
    p_value            = fisher.test(tbl, alternative = "greater")$p.value
  )
}

##  Bulk tested genes and hits  -------------------------------------------------------
bulk_tested <- list(
  gene       = read_lines(bulk_tested_gene_file) |> strip_version() |> unique(),
  transcript = read_lines(bulk_tested_tx_file)   |> strip_version() |> unique())

bulk_hits <- list(
  gene       = read_excel(obrien_supp_file, sheet = "TblS2", skip = 2) |>
                 pull(ENSEMBL_geneID) |> strip_version() |> unique(),
  transcript = read_excel(obrien_supp_file, sheet = "TblS3", skip = 2) |>
                 pull(ENSEMBL_geneID) |> strip_version() |> unique())

for (level in names(bulk_tested)) {
  missing <- setdiff(bulk_hits[[level]], bulk_tested[[level]])
  message("Bulk ", level, " level: ", length(bulk_tested[[level]]), " genes tested, ",
          length(bulk_hits[[level]]), " hits; ", length(missing),
          " hits not in the tested list (added to it)")
  bulk_tested[[level]] <- union(bulk_tested[[level]], bulk_hits[[level]])
}

##  Fetal tested genes and eGenes  ----------------------------------------------------
egenes_per_celltype <- read_tsv(egenes_per_celltype_file, show_col_types = FALSE) |>
  mutate(phenotype_id = strip_version(phenotype_id)) |>
  distinct(cell_type, level, phenotype_id)

cell_type_levels <- egenes_per_celltype |> distinct(cell_type, level)

missing_ct <- setdiff(cell_types, cell_type_levels$cell_type)
if (length(missing_ct) > 0) {
  message("WARNING: cell types with no eGenes in ", egenes_per_celltype_file, ": ",
          paste(missing_ct, collapse = ", "))
}

##  Tests  ----------------------------------------------------------------------------
results <- map_dfr(cell_types, function(ct) {
  message("Testing: ", ct)
  sc_tested <- read_tested_genes(perm_files[[ct]])
  sc_egenes <- egenes_per_celltype |> filter(cell_type == ct) |> pull(phenotype_id)
  n_not_tested <- length(setdiff(sc_egenes, sc_tested))
  if (n_not_tested > 0) {
    message("  WARNING: ", n_not_tested, " eGenes not in the permutation output")
  }
  map_dfr(names(bulk_tested), function(lvl) {
    test_enrichment(sc_tested, sc_egenes, bulk_tested[[lvl]], bulk_hits[[lvl]]) |>
      mutate(cell_type = ct, bulk_level = lvl, n_sc_tested = length(sc_tested),
             n_egenes_total = length(sc_egenes), .before = 1) |>
      mutate(prop_egenes_tested_bulk = n_egenes / n_egenes_total, .after = n_egenes)
  })
}) |>
  left_join(cell_type_levels, by = "cell_type") |>
  relocate(level, .after = cell_type) |>
  group_by(bulk_level) |>
  mutate(p_bh = p.adjust(p_value, method = "BH")) |>
  ungroup()

message("\nResults")
results |>
  mutate(across(c(prop_egenes_hit, prop_background_hit, fold_enrichment, odds_ratio,
                  or_ci_low, or_ci_high), ~ round(.x, 2)),
         across(c(p_value, p_bh), ~ signif(.x, 2))) |>
  mutate(prop_egenes_tested_bulk = round(prop_egenes_tested_bulk, 2)) |>
  select(cell_type, bulk_level, n_egenes_total, prop_egenes_tested_bulk, n_background,
         n_egenes, n_bulk_hits, n_overlap,
         prop_egenes_hit, prop_background_hit, odds_ratio, or_ci_low, or_ci_high, p_bh) |>
  knitr::kable(format = "simple") |>
  cat(sep = "\n")

##  Write  ----------------------------------------------------------------------------
write_tsv(results, out_file)
message("\nWriting: ", out_file)
message("Done.")
