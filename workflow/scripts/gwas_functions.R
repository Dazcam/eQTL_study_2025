#--------------------------------------------------------------------------------------
#
#    GWAS helper functions (shared across pipelines)
#
#--------------------------------------------------------------------------------------
#
# Functions: read_gwas_hg38()          Read a 09PREP-GWAS {gwas}_hg38.tsv (CHR and
#                                      alleles as text, known numeric columns numeric)
#            clean_gwas()              Drop non-rsIDs, duplicate rsIDs (keeps first),
#                                      SNPs with no CHR and SNPs on 'alt' contigs
#            is_strand_ambiguous()     TRUE for A/T and C/G SNPs
#            check_snp_frq()           QC status per SNP against a reference: alleles,
#                                      strand-ambiguous SNPs and frequency difference
#            report_snp_qc()           Log how many SNPs each QC step removes
#            qc_snps_against_ref()     Join a reference .frq by rsID, run check_snp_frq()
#                                      and log the counts; adds qc_status only
#
# Packages:  dplyr and stringr must be loaded by the calling script; knitr (installed)
#            for report_snp_qc()
#
# Used in:   smr_format_gwas.R, smr_create_query.R (12SMR),
#            twas_weights_make_snplist.R (13TWAS-WEIGHTS), ctwas_run.R (14CTWAS),
#            check_gwas_mismatched_snps.R (one-off check)
#
#--------------------------------------------------------------------------------------

## Read the hg38 GWAS  -----------------------------------------------------------------
# Reads a 09PREP-GWAS {gwas}_hg38.tsv. Every column is read as text, then the numeric
# columns used downstream are converted with as.numeric():
# - CHR stays text, so clean_gwas() finds alt contigs even when the file starts with
#   numeric chromosomes (readr's type guessing had turned them into NA)
# - Alleles stay text (readr's guessing can read T or F as logical)
# - as.numeric() gives the same values as before in SMR (readr's own number parser can
#   differ in the last binary digit)
# Other columns (e.g. DIRECTION) stay text. Used by smr_format_gwas.R and ctwas_run.R.
gwas_numeric_cols <- c("BP", "PVAL", "P", "FRQ", "Z", "N", "OR", "BETA", "SE", "INFO",
                       "NCA", "NCO", "NCAS", "NCON")

read_gwas_hg38 <- function(path) {
  readr::read_tsv(path, col_types = readr::cols(.default = "c"), progress = FALSE) |>
    dplyr::mutate(dplyr::across(dplyr::any_of(gwas_numeric_cols), as.numeric))
}

## GWAS cleaning  -----------------------------------------------------------------------
# Removes non-rsID SNPs, duplicate rsIDs (keeps first), SNPs with no CHR and SNPs on
# 'alt' contigs. Expects SNP and CHR columns, with CHR as text (stops otherwise).
# Returns the cleaned GWAS table.
clean_gwas <- function(gwas_tbl) {

  # Alt contigs are found by name, so CHR must be text. A numeric guess by readr turns
  # names like 7_KI270803v1_alt into NA, and the alt check would find none
  if (!is.character(gwas_tbl$CHR)) {
    stop("CHR must be read as character so alt contigs can be detected ",
         "(read the GWAS with read_gwas_hg38() or col_types CHR = \"c\")")
  }

  # non-rsIDs
  non_rsids <- gwas_tbl |>
    filter(!str_starts(SNP, "rs")) |>
    distinct(SNP) |>
    nrow()
  if (non_rsids > 0) {
    message(str_glue("Found {non_rsids} non-rsID SNPs. Removing them ..."))
    gwas_tbl <- gwas_tbl |> filter(str_starts(SNP, "rs"))
  } else {
    message("No non-rsID SNPs found.")
  }

  # duplicate rsIDs
  duplicate_rsids <- gwas_tbl |>
    group_by(SNP) |>
    filter(n() > 1) |>
    distinct(SNP) |>
    nrow()
  if (duplicate_rsids > 0) {
    message(str_glue("Found {duplicate_rsids} duplicate rsIDs. Keeping first occurrence ..."))
    gwas_tbl <- gwas_tbl |> distinct(SNP, .keep_all = TRUE)
  } else {
    message("No duplicate rsIDs found.")
  }

  # Missing CHR (can't be checked for alt contigs)
  n_no_chr <- sum(is.na(gwas_tbl$CHR) | gwas_tbl$CHR == "")
  if (n_no_chr > 0) {
    message(str_glue("Found {n_no_chr} SNPs with no CHR. Removing them ..."))
    gwas_tbl <- gwas_tbl |> filter(!is.na(CHR), CHR != "")
  } else {
    message("No SNPs with missing CHR found.")
  }

  # Alt Chrs
  message("Checking GWAS chromosomes ...\n")
  gwas_tbl |>
    group_by(CHR) |>
    count() |>
    print(n = Inf)

  alt_chroms <- gwas_tbl |>
    filter(str_ends(CHR, "alt")) |>
    distinct(CHR) |>
    pull(CHR)

  if (length(alt_chroms) > 0) {
    message("\nChromosomes ending with 'alt' found: ", paste(alt_chroms, collapse = ", "))
    message("\nCount of SNPs with 'alt' chromosomes: ",
            nrow(gwas_tbl |> filter(str_ends(CHR, "alt"))))
    message("Removing SNPs with 'alt' chromosomes ... ")
    gwas_tbl <- gwas_tbl |> filter(!str_ends(CHR, "alt"))
  } else {
    message("No chromosomes ending with 'alt' found.")
  }

  gwas_tbl
}

## Strand-ambiguous SNPs  ---------------------------------------------------------------
# A strand-ambiguous SNP has complementary alleles (A/T or C/G), so it reads the same on
# both strands and its labels can't show which strand a dataset used.
is_strand_ambiguous <- function(a1, a2) {
  paste0(a1, a2) %in% c("AT", "TA", "CG", "GC")
}

# SNP QC against a reference (e.g. 1000G .frq), one status per SNP. Each SNP gets the
# first step it fails, in this order (snp_qc_steps):
#   not_in_ref              no reference row
#   allele_mismatch         alleles are neither identical to nor swapped from the
#                           reference's
#   no_frq                  a frequency is missing (all SNPs if max_diff < 1, otherwise
#                           strand-ambiguous SNPs only)
#   ambiguous_high_maf      A/T or C/G with MAF >= maf_max in either dataset: frequency
#                           can't show the strand
#   ambiguous_strand_clash  A/T or C/G whose frequency of the reference A1 is closer to
#                           the reference's complement: opposite strand
#   frq_diff                |dataset - reference frequency of the reference A1| > max_diff
#   pass                    keep
# Arguments are vectors of the same length:
#   a1, a2          the dataset's alleles
#   frq             the dataset's frequency of a1
#   ref_a1, ref_a2  the reference's alleles
#   ref_frq         the reference's frequency of ref_a1 (e.g. the .frq MAF column)
#   maf_max         MAF cut-off for A/T and C/G SNPs (0 drops them all)
#   max_diff        frequency-difference cut-off (1 switches the check off)
snp_qc_steps <- c("not_in_ref", "allele_mismatch", "no_frq", "ambiguous_high_maf",
                  "ambiguous_strand_clash", "frq_diff", "pass")

check_snp_frq <- function(a1, a2, frq, ref_a1, ref_a2, ref_frq,
                          maf_max = 0.4, max_diff = 0.2) {

  ambiguous     <- is_strand_ambiguous(a1, a2)
  swapped       <- a1 == ref_a2 & a2 == ref_a1
  matched       <- (a1 == ref_a1 & a2 == ref_a2) | swapped
  frq_of_ref_a1 <- if_else(swapped, 1 - frq, frq)
  maf_data      <- pmin(frq, 1 - frq)
  maf_ref       <- pmin(ref_frq, 1 - ref_frq)
  frq_diff      <- abs(frq_of_ref_a1 - ref_frq)
  strand_clash  <- frq_diff > abs(frq_of_ref_a1 - (1 - ref_frq))
  missing_frq   <- is.na(frq) | is.na(ref_frq)

  case_when(
    is.na(ref_a1)                                       ~ "not_in_ref",
    !matched                                            ~ "allele_mismatch",
    missing_frq & (ambiguous | max_diff < 1)            ~ "no_frq",
    ambiguous & (maf_data >= maf_max | maf_ref >= maf_max) ~ "ambiguous_high_maf",
    ambiguous & strand_clash                            ~ "ambiguous_strand_clash",
    !missing_frq & frq_diff > max_diff                  ~ "frq_diff",
    TRUE                                                ~ "pass"
  )
}

# Prints how many SNPs each QC step removes, in step order, with the number left after
# each step, and how many A/T and C/G SNPs pass. `status` is check_snp_frq() output;
# `ambiguous` is is_strand_ambiguous() for the same SNPs.
report_snp_qc <- function(status, ambiguous, label = "", maf_max, max_diff) {

  step_desc <- c(
    not_in_ref             = "Not in the 1000G reference",
    allele_mismatch        = "Alleles differ from 1000G",
    no_frq                 = "Frequency missing",
    ambiguous_high_maf     = paste0("A/T or C/G with MAF >= ", maf_max),
    ambiguous_strand_clash = "A/T or C/G on the opposite strand to 1000G",
    frq_diff               = paste0("Frequency differs from 1000G by > ", max_diff)
  )

  qc_tbl <- tibble::tibble(step = names(step_desc), description = unname(step_desc),
                           removed = vapply(names(step_desc),
                                            function(x) sum(status == x), integer(1),
                                            USE.NAMES = FALSE)) |>
    mutate(remaining = length(status) - cumsum(removed))

  message("\n=== ", label, " SNP QC against 1000G (", length(status), " SNPs in) ===")
  qc_tbl |> knitr::kable(format = "simple") |> paste(collapse = "\n") |> message()
  message("SNPs passing: ", sum(status == "pass"), " (A/T or C/G: ",
          sum(status == "pass" & ambiguous), ")")
  message("========================================\n")

  invisible(qc_tbl)
}

## SNP QC against the reference  ------------------------------------------------------
# Joins the reference .frq (A1, A2, MAF = frequency of the reference A1) onto tbl by
# rsID (SNP) and runs check_snp_frq() with tbl's own frequency of its A1 (`frq_col`).
# rsIDs that appear more than once in the reference are not used (those SNPs become
# not_in_ref; the number is logged).
# Alleles, effects and frequencies in tbl are NOT changed.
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
