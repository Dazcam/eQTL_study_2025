#--------------------------------------------------------------------------------------
#
#    SMR helper functions
#
#--------------------------------------------------------------------------------------
#
# Functions: align_freq_to_ref()  Classify alleles against the reference .frq, drop
#                                 strand-ambiguous SNPs that fail the frequency check
#                                 and set the allele frequency so it refers to A1
#
# Packages:  dplyr must be loaded by the calling script; needs gwas_functions.R
#            (check_ambiguous_strand())
#
# Used in:   smr_create_query.R, smr_format_gwas.R
#
#--------------------------------------------------------------------------------------

## Allele frequency alignment  ---------------------------------------------------------
# Joins the reference .frq (A1, A2, MAF) onto tbl by the `by` columns and classifies
# each SNP as aligned / flipped / mismatched against the reference alleles. Alleles
# and effects in tbl are NOT changed; only the frequency column (`freq_col`) is set,
# so that it is the frequency of tbl's A1:
#   aligned     MAF
#   flipped     1 - MAF
#   mismatched  existing freq_col value if keep_unmatched = TRUE, otherwise NA
# Strand-ambiguous (A/T, C/G) SNPs are then checked with check_ambiguous_strand()
# (gwas_functions.R), using tbl's own frequency of its A1 (`data_frq_col`). Those that
# fail get allele_status "ambiguous_dropped" and no frequency.
# Prints the status counts under `label`. Returns tbl with freq_col, allele_status and
# strand_status added or updated.
align_freq_to_ref <- function(tbl, frq_tbl, by, freq_col, data_frq_col, maf_max = 0.4,
                              keep_unmatched = FALSE, label = "") {

  ref_tbl <- frq_tbl |>
    dplyr::select(dplyr::all_of(by), A1.ref = A1, A2.ref = A2, MAF)

  out_tbl <- tbl |>
    left_join(ref_tbl, by = by) |>
    mutate(
      allele_status = case_when(
        A1 == A1.ref & A2 == A2.ref ~ "aligned",
        A1 == A2.ref & A2 == A1.ref ~ "flipped",
        TRUE ~ "mismatched"
      ),
      strand_status = check_ambiguous_strand(A1, A2, .data[[data_frq_col]],
                                             A1.ref, MAF, maf_max = maf_max),
      allele_status = if_else(
        allele_status %in% c("aligned", "flipped") &
          !strand_status %in% c("not_ambiguous", "ambiguous_kept"),
        "ambiguous_dropped", allele_status),
      !!freq_col := case_when(
        allele_status == "aligned" ~ MAF,
        allele_status == "flipped" ~ 1 - MAF,
        allele_status == "mismatched" ~
          if (keep_unmatched) .data[[freq_col]] else NA_real_,
        TRUE ~ NA_real_
      )
    ) |>
    dplyr::select(-A1.ref, -A2.ref, -MAF)

  # Report allele flips
  message("\n=== ", label, " frequency alignment summary ===")
  out_tbl %>%
    count(allele_status) %>%
    mutate(percent = round(100 * n / sum(n), 1)) %>%
    arrange(desc(n)) %>%
    print(n = Inf)
  message("\n=== ", label, " strand-ambiguous (A/T, C/G) SNPs, MAF threshold ", maf_max, " ===")
  out_tbl %>%
    dplyr::filter(strand_status != "not_ambiguous") %>%
    count(strand_status) %>%
    mutate(percent = round(100 * n / sum(n), 1)) %>%
    arrange(desc(n)) %>%
    print(n = Inf)
  message("========================================\n")

  out_tbl
}

#--------------------------------------------------------------------------------------
#--------------------------------------------------------------------------------------
