#--------------------------------------------------------------------------------------
#
#    Fetal vs adult (Jang et al. 2026) eQTL effect-size concordance
#
#--------------------------------------------------------------------------------------
#
# Pipeline:  07REPLICATION-SC | Rule: beta_correlation (single job)
#            Upstream:   05TENSORQTL tensorqtl_perm (final expPC per cell type, set
#                        in the rule from exp_pc_map);
#                        Jang et al. 2026 SingleBrain L1 full + top association files
#            Downstream: 07 report (effect-size concordance tab; Fig 3F)
#
# Purpose:   - Join each fetal cell type's sig. eGene-eSNP pairs (qval < 0.05) to the
#              matched Jang adult betas, for each fetal-adult comparison in
#              config (qtl_rep.jang_comparisons; NPC is tested against Ext and IN)
#            - Flag a pair as sig. in Jang only if it is the gene's lead SNP in the
#              top-association file AND qval < 0.05 (two-check design)
#            - Harmonise each Jang beta to our ALT (harmonise_jang_to_pvar()): keep
#              aligned, negate flipped, drop A/T or C/G, mismatched and missing
#              (counts per comparison logged)
#            - Put fetal betas on the Jang scale (per allele per SD of expression; Jang
#              scale each gene to SD 1 before covariates): divide by the gene's SD
#              in our expression BED for that cell type (gene_expression_sd())
#            - Report opposite-effect pairs (sign(beta_my) != sign(beta_jang)) among
#              harmonised pairs sig. in both datasets
#            - Log a scale check per comparison: Pearson r and median |Jang beta| /
#              |fetal beta| (pairs sig. in both), unscaled vs rescaled
#
# Inputs:    fetal_perm          tensorQTL perm output per unique fetal cell type
#            jang_l1_files       Jang full-association files per unique adult type
#            jang_l1_top_files   Jang top-association files, same adult types
#            pvar_file           our genotype pvar (REF/ALT per rsID)
#            bed_files           tensorQTL expression BED per unique fetal cell type
#            fetal_cell,         parallel lists defining the comparisons (params);
#            jang_cell           file lists above are in order of first appearance
#
# Outputs:   output_file   rds list: paired_betas, opposite_effects, celltype_map
#
# Notes:     - Jang placeholder-cohort rows (Fixed_P == Random_P == 1) are removed
#              before use (filter_jang_artifacts()).
#            - Jang beta is relative to `Allele`, not always alt; it is put on
#              Jang's alt, then on our ALT (harmonise_jang_to_pvar()).
#            - Effect sizes use fixed_beta/fixed_sd; Random_Z has no matching
#              beta/se on the natural scale.
#            - No allele-frequency checks: Jang has no AF column, so A/T and C/G
#              pairs can't be strand-checked and are dropped, as in SMR, TWAS
#              weights, cTWAS and the 15 eQTL sharing Jang comparisons.
#            - Each Jang adult cell type is read once and reused across comparisons.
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

message("\n\nComputing fetal-adult (Jang et al. 2026) eQTL beta correlations and opposite-effects allele checks ...")

##  Load packages, functions and variables  -------------------------------------------
suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
})

# Load functions (repl_sc_functions.R; gene_expression_sd in functions.R)
source(file.path(snakemake@scriptdir, "repl_sc_functions.R"))
source(file.path(snakemake@scriptdir, "functions.R"))

# Input and output paths
fetal_perm        <- snakemake@input[["fetal_perm"]]
jang_l1_files     <- snakemake@input[["jang_l1_files"]]
jang_l1_top_files <- snakemake@input[["jang_l1_top_files"]]
pvar_file         <- snakemake@input[["pvar_file"]]
bed_files         <- snakemake@input[["bed_files"]]
output_file       <- snakemake@output[[1]]

# Fetal-adult comparisons (order sets output row order). Fetal "MG" and Jang "MG"
# share a string; separate my_cell/jang_cell columns keep them distinct.
celltype_map <- tibble(
  my_cell   = unlist(snakemake@params[["fetal_cell"]]),
  jang_cell = unlist(snakemake@params[["jang_cell"]])
)

# Rule passes one file per unique cell type, in order of first appearance
unique_fetal_cts <- unique(celltype_map$my_cell)
unique_jang_cts  <- unique(celltype_map$jang_cell)
names(fetal_perm)        <- unique_fetal_cts
names(bed_files)         <- unique_fetal_cts
names(jang_l1_files)     <- unique_jang_cts
names(jang_l1_top_files) <- unique_jang_cts

# Print what each variable is set to
message("\nVariables")
message("============================")
tibble(
  variable = c("n_fetal_perm", "n_jang_l1_files", "n_jang_l1_top_files", "pvar_file",
               "n_comparisons", "output_file"),
  value    = c(length(fetal_perm), length(jang_l1_files), length(jang_l1_top_files),
               pvar_file, nrow(celltype_map), output_file)) |>
  knitr::kable(format = "simple") |>
  cat(sep = "\n")
message("============================\n")

message("\nCell type comparisons:")
print(celltype_map)

##  Load our REF/ALT from the pvar file (rsID-keyed lookup)  --------------------------
message("\nLoading REF/ALT lookup from pvar file ...")
pvar_dt <- read_pvar_alleles(pvar_file)

##  Preload each Jang adult cell type once (full + top files)  ------------------------
message("\n--- Preloading Jang adult cell types (", length(unique_jang_cts), " unique) ---\n")

jang_full_tables <- list()
jang_top_tables  <- list()

for (jct in unique_jang_cts) {
  message("\nReading Jang full-association file for: ", jct, " (", jang_l1_files[[jct]], ")")

  full_dt <- fread(
    jang_l1_files[[jct]],
    select = c("feature", "variant_id", "ref", "alt", "Allele", "fixed_beta", "fixed_sd",
               "Fixed_P", "Random_P"),
    showProgress = FALSE
  )

  # ADDITION -- placeholder-cohort artifact filter (same fix applied
  # consistently across every script that reads Jang -- beta=0/sd=0
  # placeholder cohorts give infinite meta-analysis weight, forcing
  # Fixed_P==Random_P==1 exactly). Removed here before any other use.
  full_dt <- filter_jang_artifacts(full_dt, "Jang full-association")
  full_dt[, c("Fixed_P", "Random_P") := NULL]

  full_dt[, gene := sub("\\..*", "", feature)]
  full_dt <- full_dt[grepl("^rs", variant_id) & grepl("^ENSG", gene)]

  # Jang beta relative to our ALT; NA if unresolved (see Notes in header)
  harm <- harmonise_jang_to_pvar(full_dt$variant_id, full_dt$fixed_beta, full_dt$Allele,
                                 full_dt$ref, full_dt$alt, pvar_dt)
  full_dt[, `:=`(beta_jang = harm$beta, allele_status = harm$allele_status)]
  rm(harm)
  full_dt[, se_jang := fixed_sd]
  full_dt <- full_dt[, .(snp = variant_id, gene, beta_jang, se_jang,
                          ref_jang = ref, alt_jang = alt, allele_status)]
  full_dt <- unique(full_dt, by = c("snp", "gene"))
  setkey(full_dt, snp, gene)
  message("  Full-association rows retained: ", nrow(full_dt))
  jang_full_tables[[jct]] <- full_dt

  message("Reading Jang top-association file for: ", jct, " (", jang_l1_top_files[[jct]], ")")
  top_dt <- fread(
    jang_l1_top_files[[jct]],
    select = c("feature", "variant_id", "qval", "Fixed_P", "Random_P"),
    showProgress = FALSE
  )

  top_dt <- filter_jang_artifacts(top_dt, "Jang top-association")
  top_dt[, c("Fixed_P", "Random_P") := NULL]

  top_dt[, gene := sub("\\..*", "", feature)]
  top_dt <- top_dt[grepl("^rs", variant_id) & grepl("^ENSG", gene)]
  top_dt <- top_dt[, .(gene, lead_snp = variant_id, qval)]
  setkey(top_dt, gene)
  message("  Top-association (lead SNP) rows: ", nrow(top_dt))
  jang_top_tables[[jct]] <- top_dt

  gc()
}

##  Run each fetal-adult comparison  --------------------------------------------------
message("\n--- Running fetal-adult beta correlations ---\n")

paired_results   <- list()
opposite_results <- list()

for (i in seq_len(nrow(celltype_map))) {

  my_ct   <- celltype_map$my_cell[i]
  jang_ct <- celltype_map$jang_cell[i]

  message("\n=== ", my_ct, " vs ", jang_ct, " ===")

  # --- Load fetal significant eGene-eSNP pairs (with af) ---
  file_path <- fetal_perm[[my_ct]]

  message("Reading fetal perm file: ", file_path)
  pooled_my <- read_delim(file_path, delim = "\t", col_names = TRUE, show_col_types = FALSE) %>%
    filter(qval < 0.05) %>%
    select(snp = variant_id, gene = phenotype_id, beta_my_raw = slope, af_my = af) %>%
    filter(str_detect(snp, "^rs"), str_detect(gene, "^ENSG"))

  message("  Sig. fetal eQTL pairs: ", nrow(pooled_my))

  # --- Fetal betas on the Jang scale (slope / gene expression SD) ---
  gene_sd <- gene_expression_sd(bed_files[[my_ct]])
  pooled_my <- pooled_my %>%
    mutate(gene_id = sub("\\..*$", "", gene)) %>%
    left_join(gene_sd, by = c("gene_id" = "phenotype_id")) %>%
    select(-gene_id)
  if (any(is.na(pooled_my$expr_sd))) {
    stop(sum(is.na(pooled_my$expr_sd)), " fetal pairs have no expression SD in ",
         bed_files[[my_ct]], "; check the BED matches the tensorQTL run.")
  }
  pooled_my <- pooled_my %>% mutate(beta_my = beta_my_raw / expr_sd)

  # --- Join against the preloaded Jang full-association table ---
  pooled_my_dt <- as.data.table(pooled_my)
  setkey(pooled_my_dt, snp, gene)

  paired_betas <- jang_full_tables[[jang_ct]][pooled_my_dt, nomatch = 0L]
  message("  Overlapping SNP-gene pairs: ", nrow(paired_betas))
  log_allele_status(paired_betas$allele_status, "Overlapping pairs:")

  # Keep pairs whose Jang beta could be put on our ALT
  paired_betas <- paired_betas[!is.na(beta_jang)]
  message("  Harmonised pairs kept: ", nrow(paired_betas))

  # --- Two-check significance: is this pair the gene's Jang lead SNP, with
  # qval < 0.05? (see Notes in header) ---
  top_lookup <- jang_top_tables[[jang_ct]]
  paired_betas <- top_lookup[paired_betas, on = "gene"]
  paired_betas[, is_lead_snp := !is.na(lead_snp) & snp == lead_snp]
  paired_betas[, significant_jang := is_lead_snp & !is.na(qval) & qval < 0.05]

  paired_betas <- as_tibble(paired_betas) %>%
    mutate(my_cell_type = my_ct, jang_cell_type = jang_ct) %>%
    select(snp, gene, beta_my, beta_my_raw, expr_sd, beta_jang, af_my, se_jang,
           ref_jang, alt_jang,
           allele_status, significant_jang, my_cell_type, jang_cell_type)

  message("  Pairs significant in Jang (lead SNP, qval<0.05): ", sum(paired_betas$significant_jang))

  paired_results[[paste(my_ct, jang_ct, sep = "_vs_")]] <- paired_betas

  # --- Flag opposite effects (harmonised betas), pairs significant in BOTH ---
  opp <- paired_betas %>%
    filter(sign(beta_my) != sign(beta_jang), significant_jang) %>%
    left_join(as_tibble(pvar_dt), by = "snp") %>%
    select(my_cell_type, jang_cell_type, gene, snp, beta_my, beta_jang, af_my,
           ref_my, alt_my, ref_jang, alt_jang, allele_status)

  message("  Opposite-effect pairs (fetal AND Jang significant): ", nrow(opp))

  if (nrow(opp) > 0) {
    opposite_results[[paste(my_ct, jang_ct, sep = "_vs_")]] <- opp
  }
}

##  Combine and summarise  ------------------------------------------------------------
message("\n--- Summary across all comparisons ---\n")

paired_combined <- bind_rows(paired_results)
opposite_combined <- bind_rows(opposite_results)

message("Total paired pairs across all comparisons: ", nrow(paired_combined))
message("Total opposite-effect pairs (fetal AND Jang significant): ", nrow(opposite_combined))

message("\nCorrelation per comparison (all paired pairs, regardless of significance):")
paired_combined %>%
  group_by(my_cell_type, jang_cell_type) %>%
  summarise(
    n_pairs = n(),
    n_also_sig_jang = sum(significant_jang),
    n_opposite_both_sig = sum(sign(beta_my) != sign(beta_jang) & significant_jang),
    pct_opposite_both_sig = round(100 * n_opposite_both_sig / n_pairs, 1),
    pearson_r = round(cor(beta_my, beta_jang, use = "complete.obs"), 3),
    .groups = "drop"
  ) %>%
  print(n = Inf)

message("\nScale check (fetal betas unscaled, log2 units, vs rescaled, SD units):")
message("  Pearson r on all pairs; median |Jang beta| / |fetal beta| on pairs sig. in both")
paired_combined %>%
  group_by(my_cell_type, jang_cell_type) %>%
  summarise(
    n_pairs               = n(),
    pearson_r_unscaled    = cor(beta_my_raw, beta_jang, use = "complete.obs"),
    pearson_r_rescaled    = cor(beta_my, beta_jang, use = "complete.obs"),
    n_sig_both            = sum(significant_jang),
    median_ratio_unscaled = median(abs(beta_jang[significant_jang]) /
                                     abs(beta_my_raw[significant_jang])),
    median_ratio_rescaled = median(abs(beta_jang[significant_jang]) /
                                     abs(beta_my[significant_jang])),
    median_expr_sd        = median(expr_sd),
    .groups = "drop"
  ) %>%
  mutate(across(where(is.double), ~ round(.x, 3))) %>%
  knitr::kable(format = "simple") %>%
  cat(sep = "\n")

if (nrow(opposite_combined) > 0) {
  message("\nAllele status summary, opposite-effect (both-significant) pairs only:")
  print(opposite_combined %>% count(my_cell_type, jang_cell_type, allele_status))
}

##  Write output  ---------------------------------------------------------------------
write_rds(
  list(
    paired_betas      = paired_combined,
    opposite_effects  = opposite_combined,
    celltype_map      = celltype_map
  ),
  output_file
)
message("\nBeta correlation and opposite-effects results written to: ", output_file)

#--------------------------------------------------------------------------------------
#--------------------------------------------------------------------------------------
