#--------------------------------------------------------------------------------------
#
#    SMR helper functions
#
#--------------------------------------------------------------------------------------
#
# Functions: qc_snps_against_ref()  QC SNPs against the reference .frq (alleles,
#                                   strand-ambiguous SNPs, frequency difference); adds a
#                                   qc_status column and changes nothing else
#
# Packages:  dplyr must be loaded by the calling script; needs gwas_functions.R
#            (check_snp_frq(), report_snp_qc(), is_strand_ambiguous())
#
# Used in:   smr_create_query.R, smr_format_gwas.R
#
#--------------------------------------------------------------------------------------

## SNP QC against the reference  ------------------------------------------------------
# Joins the reference .frq (A1, A2, MAF = frequency of the reference A1) onto tbl by
# rsID (SNP) and runs check_snp_frq() (gwas_functions.R) with tbl's own frequency of
# its A1 (`frq_col`). rsIDs that appear more than once in the reference are not used
# (those SNPs become not_in_ref; the number is logged).
# Alleles, effects and frequencies in tbl are NOT changed: SMR gets each dataset's own
# frequency, so its own frequency check (--diff-freq) compares the real values.
# Logs the SNPs removed at each QC step under `label` (report_snp_qc()). Returns tbl
# with qc_status added; keep rows with qc_status == "pass".
qc_snps_against_ref <- function(tbl, frq_tbl, frq_col, maf_max = 0.4, max_frq_diff = 0.2,
                                label = "") {

  dup_ids <- frq_tbl$SNP[duplicated(frq_tbl$SNP)]
  message(label, ": rsIDs appearing more than once in the reference (not used): ",
          length(unique(dup_ids)))

  ref_tbl <- frq_tbl |>
    dplyr::filter(!SNP %in% dup_ids) |>
    dplyr::select(SNP, A1.ref = A1, A2.ref = A2, MAF.ref = MAF)

  out_tbl <- tbl |>
    left_join(ref_tbl, by = "SNP") |>
    mutate(qc_status = check_snp_frq(A1, A2, .data[[frq_col]], A1.ref, A2.ref, MAF.ref,
                                     maf_max = maf_max, max_diff = max_frq_diff)) |>
    dplyr::select(-A1.ref, -A2.ref, -MAF.ref)

  report_snp_qc(out_tbl$qc_status, is_strand_ambiguous(out_tbl$A1, out_tbl$A2),
                label = label, maf_max = maf_max, max_diff = max_frq_diff)

  out_tbl
}

#--------------------------------------------------------------------------------------
#--------------------------------------------------------------------------------------
