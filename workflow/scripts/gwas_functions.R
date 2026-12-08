#--------------------------------------------------------------------------------------
#
#    GWAS helper functions (shared across pipelines)
#
#--------------------------------------------------------------------------------------
#
# Functions: clean_gwas()              Drop non-rsIDs, duplicate rsIDs (keeps first) and
#                                      SNPs on 'alt' contigs
#            is_strand_ambiguous()     TRUE for A/T and C/G SNPs
#            check_ambiguous_strand()  Keep or drop each strand-ambiguous SNP by
#                                      comparing its frequency with the reference
#
# Packages:  dplyr and stringr must be loaded by the calling script
#
# Used in:   smr_format_gwas.R, smr_functions.R (12SMR), ctwas_run.R (14CTWAS),
#            twas_weights_make_snplist.R (13TWAS-WEIGHTS),
#            check_gwas_mismatched_snps.R (one-off check)
#
#--------------------------------------------------------------------------------------

## GWAS cleaning  -----------------------------------------------------------------------
# Removes non-rsID SNPs, duplicate rsIDs (keeps first) and SNPs on 'alt' contigs.
# Expects SNP and CHR columns. Returns the cleaned GWAS table.
clean_gwas <- function(gwas_tbl) {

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

# For strand-ambiguous SNPs only, compares a dataset's allele frequency with the
# reference's to decide whether both are on the same strand. All arguments are
# vectors of the same length:
#   a1, a2   the dataset's alleles
#   frq      the dataset's frequency of a1
#   ref_a1   the reference's A1 (e.g. the .frq A1)
#   ref_frq  the reference's frequency of ref_a1 (e.g. the .frq MAF column)
# Returns one status per SNP:
#   not_ambiguous           not A/T or C/G; keep (labels are checked elsewhere)
#   ambiguous_kept          MAF < maf_max in both datasets, and the dataset's frequency
#                           of ref_a1 is closer to the reference's than to its
#                           complement: same strand; keep
#   ambiguous_high_maf      MAF >= maf_max in either dataset: frequency can't show the
#                           strand; drop
#   ambiguous_strand_clash  frequency matches the complement: opposite strand; drop
#   ambiguous_no_frq        a frequency is missing; drop
check_ambiguous_strand <- function(a1, a2, frq, ref_a1, ref_frq, maf_max = 0.4) {

  ambiguous <- is_strand_ambiguous(a1, a2)

  # Dataset frequency of the reference A1, assuming the same strand. For an A/T or C/G
  # SNP, a1 is either ref_a1 or its complement (= the reference A2)
  frq_of_ref_a1 <- if_else(a1 == ref_a1, frq, 1 - frq)
  maf_data      <- pmin(frq, 1 - frq)
  maf_ref       <- pmin(ref_frq, 1 - ref_frq)
  strand_clash  <- abs(frq_of_ref_a1 - ref_frq) > abs(frq_of_ref_a1 - (1 - ref_frq))

  case_when(
    !ambiguous                               ~ "not_ambiguous",
    is.na(frq) | is.na(ref_frq) | is.na(ref_a1) ~ "ambiguous_no_frq",
    maf_data >= maf_max | maf_ref >= maf_max ~ "ambiguous_high_maf",
    strand_clash                             ~ "ambiguous_strand_clash",
    TRUE                                     ~ "ambiguous_kept"
  )
}

#--------------------------------------------------------------------------------------
#--------------------------------------------------------------------------------------
