#--------------------------------------------------------------------------------------
#
#    SMR helper functions
#
#--------------------------------------------------------------------------------------
#
# Functions: align_freq_to_ref()  QC SNPs against the reference .frq (alleles,
#                                 strand-ambiguous SNPs, frequency difference) and set
#                                 the allele frequency so it refers to A1
#
# Packages:  dplyr must be loaded by the calling script; needs gwas_functions.R
#            (check_snp_frq(), report_snp_qc())
#
# Used in:   smr_create_query.R, smr_format_gwas.R
#
#--------------------------------------------------------------------------------------

## Allele frequency alignment  ---------------------------------------------------------
# Joins the reference .frq (A1, A2, MAF) onto tbl by the `by` columns and runs
# check_snp_frq() (gwas_functions.R) with tbl's own frequency of its A1
# (`data_frq_col`). Alleles and effects in tbl are NOT changed; for SNPs that pass, the
# frequency column (`freq_col`) is set to the 1000G frequency of tbl's A1 (MAF if the
# alleles are identical, 1 - MAF if swapped); other SNPs get NA.
# Logs the SNPs removed at each QC step under `label` (report_snp_qc()). Returns tbl
# with freq_col and qc_status added.
align_freq_to_ref <- function(tbl, frq_tbl, by, freq_col, data_frq_col, maf_max = 0.4,
                              max_frq_diff = 0.2, label = "") {

  ref_tbl <- frq_tbl |>
    dplyr::select(dplyr::all_of(by), A1.ref = A1, A2.ref = A2, MAF)

  out_tbl <- tbl |>
    left_join(ref_tbl, by = by) |>
    mutate(
      qc_status = check_snp_frq(A1, A2, .data[[data_frq_col]], A1.ref, A2.ref, MAF,
                                maf_max = maf_max, max_diff = max_frq_diff),
      !!freq_col := case_when(
        qc_status != "pass" ~ NA_real_,
        A1 == A1.ref ~ MAF,
        TRUE ~ 1 - MAF
      )
    ) |>
    dplyr::select(-A1.ref, -A2.ref, -MAF)

  report_snp_qc(out_tbl$qc_status, is_strand_ambiguous(out_tbl$A1, out_tbl$A2),
                label = label, maf_max = maf_max, max_diff = max_frq_diff)

  out_tbl
}

#--------------------------------------------------------------------------------------
#--------------------------------------------------------------------------------------
