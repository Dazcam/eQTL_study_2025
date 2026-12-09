#--------------------------------------------------------------------------------------
#
#    Causal TWAS - helper functions
#
#--------------------------------------------------------------------------------------
#
# Pipeline:  14CTWAS | Sourced by: ctwas_run.R, ctwas_copy_weights.R
#
# Purpose:   Helper functions for preparing cTWAS inputs and checking weights
#            (GWAS cleaning, clean_gwas(), is in gwas_functions.R):
#            - align_gwas_to_ref()     QC GWAS SNPs against 1000G (qc_snps_against_ref())
#                                      and orient them to the reference .bim; returns
#                                      the cTWAS z_snp table
#            - make_ld_metatable()     LD matrix / SNP info file paths per LD region
#            - qc_ctwas_weights()      Gene-by-gene weight QC; used to identify the
#                                      failing cell type / GWAS combinations
#            - classify_lasso_cv()     Keep or drop a gene's weights by its FUSION
#                                      lasso cross-validation p-value
#
# Notes:     Requires dplyr, tibble and stringr to be loaded by the calling script
#            (ctwas_run.R loads them via tidyverse), and gwas_functions.R sourced.
#
#--------------------------------------------------------------------------------------

## GWAS allele alignment  ---------------------------------------------------------------
# 1. QC the GWAS SNPs against the 1000G .frq by rsID with the same checks as SMR and the
#    TWAS weights (qc_snps_against_ref(), gwas_functions.R; counts per step logged):
#    not in 1000G, other alleles, A/T or C/G with MAF >= maf_max or on the opposite
#    strand, GWAS FRQ differing from 1000G by > max_frq_diff
# 2. Orient the SNPs that pass to the reference .bim alleles (A1 = ALT, as in the LD
#    matrices): where the GWAS A1 is the .bim A2, flip the sign of Z and swap A1/A2.
#    A/T and C/G SNPs are flipped the same way; step 1 has checked their strand
# Returns the cTWAS z_snp table (id, A1, A2, z) with incomplete rows removed.
align_gwas_to_ref <- function(gwas_tbl, frq_tbl, bim_tbl, maf_max = 0.4,
                              max_frq_diff = 0.2) {

  qc_tbl <- qc_snps_against_ref(gwas_tbl, frq_tbl, frq_col = "FRQ", maf_max = maf_max,
                                max_frq_diff = max_frq_diff, label = "GWAS") |>
    dplyr::filter(qc_status == "pass")

  mrg_tbl <- qc_tbl |>
    left_join(dplyr::select(bim_tbl, SNP, A1.ref = A1, A2.ref = A2), by = "SNP") |>
    mutate(allele_status = case_when(
      is.na(A1.ref)                 ~ "not_in_bim",
      A1 == A1.ref & A2 == A2.ref   ~ "aligned",
      A1 == A2.ref & A2 == A1.ref   ~ "flipped",
      TRUE                          ~ "mismatched"
    ))

  message("\n=== Orientation to the reference .bim (SNPs passing the 1000G QC) ===")
  mrg_tbl |>
    count(allele_status) |>
    mutate(percent = round(100 * n / sum(n), 1)) |>
    knitr::kable(format = "simple") |>
    paste(collapse = "\n") |>
    message()
  message("========================================\n")

  n_drop <- sum(!mrg_tbl$allele_status %in% c("aligned", "flipped"))
  message("Removing ", n_drop, " SNPs not in the .bim or with other alleles than the .frq")

  z_snp <- mrg_tbl |>
    dplyr::filter(allele_status %in% c("aligned", "flipped")) |>
    mutate(z  = if_else(allele_status == "flipped", -Z, Z),
           id = SNP,
           # Swap alleles via new columns: mutate() evaluates in order
           A1_new = if_else(allele_status == "flipped", A2, A1),
           A2_new = if_else(allele_status == "flipped", A1, A2)) |>
    dplyr::select(id, A1 = A1_new, A2 = A2_new, z) |>
    dplyr::filter(if_all(everything(), ~ !is.na(.) & . != ""))

  message("Final number of SNPs in GWAS: ", nrow(z_snp),
          " (A/T or C/G: ", sum(is_strand_ambiguous(z_snp$A1, z_snp$A2)), ")")

  z_snp
}


## LD region metadata  ------------------------------------------------------------------
# One row per LD region, with paths to the LD matrix (.RDS) and SNP info (.Rvar)
# files written by ctwas_create_ld_matrices.R (outname = prefix).
make_ld_metatable <- function(region_info, ld_dir, prefix) {

  message('Creating metadata table for LD files ...')
  region_metatable <- region_info
  LD_filestem <- sprintf("%s_chr%s.R_snp.%s_%s",
                         prefix,
                         region_metatable$chrom,
                         region_metatable$start,
                         region_metatable$stop)
  region_metatable$LD_file <- file.path(ld_dir, paste0(LD_filestem, ".RDS"))
  region_metatable$SNP_file <- file.path(ld_dir, paste0(LD_filestem, ".Rvar"))

  region_metatable
}


## Weight QC  ---------------------------------------------------------------------------
# Gene-by-gene check that each processed weight can be used by cTWAS: structure,
# dimensions, SNP presence in z_snp, perfect LD, and the compute_gene_z calculation.
# Returns a tibble: gene, status (PASS / FAIL), reason.
qc_ctwas_weights <- function(weights, z_snp, ld_threshold = 0.9999) {

  results <- vector("list", length(weights))
  names(results) <- names(weights)
  counter <- 1
  total   <- length(weights)

  for (gene_id in names(weights)) {
    g <- weights[[gene_id]]
    cat("Checking gene", counter, "of", total, ":", gene_id, "...\n")
    counter <- counter + 1

    # ----------------------------------------------------
    # 1. Basic structure checks
    # ----------------------------------------------------
    if (is.null(g$wgt) || !is.matrix(g$wgt)) {
      results[[gene_id]] <- list(id = gene_id, status = "FAIL", reason = "wgt_not_matrix")
      next
    }
    if (is.null(g$R_wgt)) {
      results[[gene_id]] <- list(id = gene_id, status = "FAIL", reason = "R_wgt_NULL")
      next
    }
    if (!is.matrix(g$R_wgt)) {
      results[[gene_id]] <- list(id = gene_id, status = "FAIL", reason = "R_wgt_not_matrix")
      next
    }

    wgt <- as.matrix(g$wgt)
    R   <- as.matrix(g$R_wgt)

    # Must be numeric
    if (!is.numeric(wgt) || !is.numeric(R)) {
      results[[gene_id]] <- list(id = gene_id, status = "FAIL", reason = "non_numeric")
      next
    }

    # ----------------------------------------------------
    # 2. Dimensionality checks
    # ----------------------------------------------------
    if (nrow(R) != ncol(R)) {
      results[[gene_id]] <- list(id = gene_id, status = "FAIL", reason = "R_wgt_not_square")
      next
    }
    if (nrow(wgt) != nrow(R)) {
      results[[gene_id]] <- list(id = gene_id, status = "FAIL", reason = "dim_mismatch")
      next
    }

    # ----------------------------------------------------
    # 3. SNP matching
    # ----------------------------------------------------
    snps <- rownames(wgt)
    idx  <- match(snps, z_snp$id)
    if (any(is.na(idx))) {
      results[[gene_id]] <- list(id = gene_id, status = "FAIL", reason = "SNP_missing_in_z")
      next
    }
    zvec <- z_snp$z[idx]

    # ----------------------------------------------------
    # 4. Perfect LD detection
    # ----------------------------------------------------
    if (nrow(R) > 1) {
      offdiag <- abs(R[upper.tri(R)])
      if (any(offdiag > ld_threshold)) {
        results[[gene_id]] <- list(id = gene_id, status = "FAIL", reason = "perfect_LD")
        next
      }
    }

    # ----------------------------------------------------
    # 5. Run the exact compute_gene_z math
    # ----------------------------------------------------
    res <- tryCatch({
      storage.mode(wgt) <- "double"
      storage.mode(R) <- "double"
      storage.mode(zvec) <- "double"

      denom <- sqrt(as.numeric(t(wgt) %*% R %*% wgt))
      num   <- as.numeric(crossprod(wgt, zvec))
      z     <- num / denom

      if (!is.finite(z)) stop("computed z is not finite")

      list(id = gene_id, status = "PASS", z = z)
    }, error = function(e) {
      list(id = gene_id, status = "FAIL", reason = paste("compute_error:", conditionMessage(e)))
    })

    results[[gene_id]] <- res
  }

  # Convert list → tibble
  qc_tbl <- tibble::tibble(
    gene   = names(results),
    status = sapply(results, function(x) x$status),
    reason = sapply(results, function(x) if ("reason" %in% names(x)) x$reason else NA_character_)
  )

  return(qc_tbl)
}

## Lasso cross-validation filter  ------------------------------------------------------
# cTWAS uses the FUSION lasso weights only, so a gene is kept if its lasso CV p-value
# (cv.performance["pval", "lasso"] in the .wgt.RDat) is below p_max. p_max NULL or NA
# switches the filter off (every gene passes). Returns per gene:
#   no_lasso_cv   no lasso CV p-value (lasso not run or failed)
#   lasso_cv_p    lasso CV p-value >= p_max
#   pass          keep
classify_lasso_cv <- function(pval, p_max = 0.05) {
  if (length(p_max) == 0 || is.na(p_max)) return(rep("pass", length(pval)))
  dplyr::case_when(
    is.na(pval)   ~ "no_lasso_cv",
    pval >= p_max ~ "lasso_cv_p",
    TRUE          ~ "pass"
  )
}

#--------------------------------------------------------------------------------------
#--------------------------------------------------------------------------------------

