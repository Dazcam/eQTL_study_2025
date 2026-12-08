#--------------------------------------------------------------------------------------
#
#    Prep eQTL for SMR
#
#--------------------------------------------------------------------------------------
#
# Pipeline:  12SMR | Rule: create_query (one job per cell type)
#            Upstream:   06PSEUDOTIME cat_tensorqtl_nom (tensorQTL nominal pairs);
#                        05TENSORQTL convert_genotypes (.pvar); cat_refs (1000G EUR
#                        hg38 .frq); calc_geno_freq (.afreq); 10SUSIE prep_susie_gene_meta
#            Downstream: create_besd
#
# Purpose:   Build the SMR query file for one cell type:
#            - Take SNP, gene, b, se and p from the tensorQTL nominal pairs
#            - Optionally drop extended MHC genes (remove_mhc in config)
#            - Add SNP position and alleles from the genotype .pvar: A1 = ALT (the allele
#              the tensorQTL slope refers to), A2 = REF
#            - Set Freq to the 1000G frequency of A1 (align_freq_to_ref()); drop SNPs
#              absent from 1000G or whose alleles do not match it
#            - Keep strand-ambiguous (A/T, C/G) SNPs only if MAF < ambig_maf_max and the
#              ALT frequency in the final 134 donors (calc_geno_freq) agrees with 1000G
#            - Add gene position and strand; drop rows with any missing value
#
# Inputs:    eqtl         Concatenated nominal pairs for the cell type (.tsv.gz)
#            pvar         Genotype .pvar used by tensorQTL (VCF ## header lines skipped)
#            genes        SuSiE gene metadata (chromosome, phenotype_pos, strand)
#            frq          1000G.EUR.hg38.frq
#            afreq        ALT allele frequencies in the final 134 donors (plink2 --freq)
#            gene_lookup  hg38 gene lookup (positions for the xMHC filter)
#            remove_mhc   TRUE/FALSE: drop xMHC genes; region from config mhc_region
#            ambig_maf_max  MAF threshold for strand-ambiguous SNPs (config: ambig_maf_max)
#
# Outputs:   query        SMR --qfile format
#            gene_lst     Genes in the query file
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

message('\n\nMunge eQTL, snp and gene level data for SMR input ...')

##  Load packages, functions and variables  -------------------------------------------
library(tidyverse)

# Load functions
source(file.path(snakemake@scriptdir, "functions.R"))
source(file.path(snakemake@scriptdir, "gwas_functions.R"))
source(file.path(snakemake@scriptdir, "smr_functions.R"))

# Input and output paths
eqtl_in <- snakemake@input[['eqtl']]
pvar_in <- snakemake@input[['pvar']]
genes_in <- snakemake@input[['genes']]
frq_in <- snakemake@input[['frq']]
afreq_in <- snakemake@input[['afreq']]
lookup_in <- snakemake@input[['gene_lookup']]
query_out <- snakemake@output[['query']]
genes_out <- snakemake@output[['gene_lst']]
remove_mhc <- isTRUE(snakemake@params[['remove_mhc']])
ambig_maf_max <- snakemake@params[['ambig_maf_max']]
mhc_chr <- snakemake@params[['mhc_chr']]
mhc_start <- snakemake@params[['mhc_start']]
mhc_end <- snakemake@params[['mhc_end']]

# Print what each variable is set to
message("\nVariables")
message("============================")
tibble(
  variable = c("eqtl_in", "pvar_in", "genes_in", "frq_in", "afreq_in", "lookup_in", "query_out",
               "genes_out", "remove_mhc", "ambig_maf_max", "mhc_region"),
  value    = c(eqtl_in, pvar_in, genes_in, frq_in, afreq_in, lookup_in, query_out,
               genes_out, remove_mhc, ambig_maf_max, paste0("chr", mhc_chr, ":", mhc_start, "-", mhc_end))) |>
  knitr::kable(format = "simple") |>
  cat(sep = "\n")
message("============================\n")

## Load data  -------------------------------------------------------------------------
message('Loading data ...')
eqtl_tbl <- read_tsv(eqtl_in, show_col_types = FALSE,
                     col_select = c(phenotype_id, variant_id, slope, slope_se, pval_nominal))
genes_tbl <- read_tsv(genes_in, show_col_types = FALSE) |>
  dplyr::rename(Probe_Chr = chromosome,
                Orientation = strand,
                Probe_bp = phenotype_pos,
                Gene = gene_id) |>
  dplyr::select(Probe_Chr, Probe_bp, Gene, Orientation)
frq_tbl <- read_table(frq_in, col_types = cols(.default = "c", MAF = "d", NCHROBS = "i"))
afreq_tbl <- read_tsv(afreq_in, col_types = cols(.default = "c", ALT_FREQS = "d")) |>
  dplyr::select(SNP = ID, REF, ALT, af = ALT_FREQS)

# plink2 keeps the VCF ## header lines in the .pvar
n_skip <- sum(startsWith(readLines(pvar_in, n = 1000), "##"))
message('Skipping ', n_skip, ' ## header lines in the .pvar')
pvar_tbl <- read_tsv(pvar_in, skip = n_skip, col_select = 1:5,
                     col_types = cols(.default = "c")) |>
  dplyr::rename(Chr = `#CHROM`, BP = POS, SNP = ID)

## Build query table  -----------------------------------------------------------------
# All nominal pairs are kept: SMR applies its own eQTL threshold (--peqtl-smr), and
# HEIDI needs several SNPs per gene
message('Extracting eQTL cols ...')
eqtl_filt_tbl <- eqtl_tbl |>
  dplyr::select(
    SNP = variant_id,
    Gene = phenotype_id,
    b = slope,
    se = slope_se,
    p = pval_nominal
  )
message('eQTL pairs: ', nrow(eqtl_filt_tbl), '; genes: ', n_distinct(eqtl_filt_tbl$Gene),
        '; SNPs: ', n_distinct(eqtl_filt_tbl$SNP))
rm(eqtl_tbl)

# Optionally drop extended MHC genes (config: smr: create_query: remove_mhc)
if (remove_mhc) {
  message('Removing xMHC genes (chr', mhc_chr, ':', mhc_start, '-', mhc_end, ') ...')
  lookup_tbl <- read_tsv(lookup_in, show_col_types = FALSE)
  mhc_genes <- get_mhc_genes(lookup_tbl, chr = mhc_chr, start = mhc_start, end = mhc_end)
  removed <- intersect(unique(eqtl_filt_tbl$Gene), mhc_genes)
  eqtl_filt_tbl <- eqtl_filt_tbl |> dplyr::filter(!Gene %in% mhc_genes)
  message('Removed ', length(removed), ' xMHC genes: ',
          paste(sort(removed), collapse = ', '))
} else {
  message('xMHC genes kept (remove_mhc: FALSE)')
}

# SNP position and alleles from the genotype .pvar; the tensorQTL slope is per ALT allele
message('Merging SNP data from the .pvar (A1 = ALT, A2 = REF) ...')
pvar_tbl <- pvar_tbl |> dplyr::filter(SNP %in% eqtl_filt_tbl$SNP)
n_dup <- sum(duplicated(pvar_tbl$SNP))
if (n_dup > 0) stop(n_dup, ' eQTL SNP IDs appear more than once in the .pvar')
n_missing <- length(setdiff(unique(eqtl_filt_tbl$SNP), pvar_tbl$SNP))
if (n_missing > 0) stop(n_missing, ' eQTL SNPs are not in the .pvar')

# One row per SNP: position and alleles from the .pvar, ALT frequency in the final
# 134 donors. The allele checks run per SNP, then the kept SNPs are joined back to the
# eQTL pairs (far less memory than checking every pair)
snp_tbl <- pvar_tbl |>
  dplyr::mutate(Chr = str_replace(Chr, '^chr', ''), BP = as.integer(BP),
                A1 = ALT, A2 = REF) |>
  dplyr::left_join(afreq_tbl, by = c("SNP", "A1" = "ALT", "A2" = "REF")) |>
  dplyr::select(SNP, Chr, BP, A1, A2, af)
rm(afreq_tbl)

# Set Freq to the 1000G frequency of A1; SNPs absent from 1000G or with other alleles
# are 'mismatched' and get no Freq. Strand-ambiguous SNPs are kept only if MAF <
# ambig_maf_max and the ALT frequency in the final 134 donors agrees with 1000G
message('Setting Freq to the 1000G frequency of A1 ...')
snp_tbl <- align_freq_to_ref(snp_tbl, frq_tbl, by = "SNP", freq_col = "Freq",
                             data_frq_col = "af", maf_max = ambig_maf_max,
                             keep_unmatched = FALSE, label = "eQTL")

snp_status <- snp_tbl |>
  dplyr::mutate(allele_status = if_else(allele_status == "mismatched" &
                                          !SNP %in% frq_tbl$SNP,
                                        "absent from 1000G", allele_status)) |>
  dplyr::count(allele_status, name = "n_snps")
message('SNPs by allele status against 1000G:')
snp_status |> knitr::kable(format = "simple") |> cat(sep = "\n")

snp_keep_tbl <- snp_tbl |>
  dplyr::filter(allele_status %in% c("aligned", "flipped")) |>
  dplyr::select(SNP, Chr, BP, A1, A2, Freq)
rm(snp_tbl)

snp_mrg_tbl <- eqtl_filt_tbl |>
  dplyr::inner_join(snp_keep_tbl, by = "SNP") |>
  dplyr::select(SNP, Chr, BP, A1, A2, Freq, Gene, b, se, p)
rm(eqtl_filt_tbl)
invisible(gc())
message('\nPairs kept after the 1000G allele check: ', nrow(snp_mrg_tbl))

# Merge with gene meta data
message('Merging Gene data ...')
smr_tbl <- snp_mrg_tbl |>
  left_join(genes_tbl, by = "Gene") |>
  mutate(Probe = Gene) |>
  dplyr::select(SNP, Chr, BP, A1, A2, Freq, Probe, Probe_Chr,
                Probe_bp, Gene, Orientation, b, se, p)

## Checks  ----------------------------------------------------------------------------
message('Running NA checks ...')
if (anyNA(smr_tbl)) {
  incomplete_n <- smr_tbl |> dplyr::filter(if_any(everything(), is.na)) |> nrow()

  message("\n=== Rows with missing values (n = ", incomplete_n, ") ===")

  smr_tbl |>
    summarise(across(everything(), ~ sum(is.na(.)))) |>
    pivot_longer(everything(), names_to = "column", values_to = "n_NA") |>
    arrange(desc(n_NA)) |>
    mutate(n_NA = scales::comma(n_NA)) |>
    print(n = Inf)

  message("======================================================\n")

  message("Dropping rows with any NA ...")
  smr_tbl <- smr_tbl |> drop_na()
} else {
  message("No missing values in the final table.\n")
}
message('Do SNP and Gene Chr annotations match? ',
        sum(smr_tbl$Chr == smr_tbl$Probe_Chr) == nrow(smr_tbl))

## Write outputs  ---------------------------------------------------------------------
message('Writing files ...')
write_tsv(smr_tbl, query_out)
gene_lst_tbl <- smr_tbl |>
  dplyr::select(Gene) |>
  distinct()
write_tsv(gene_lst_tbl, genes_out)
message('Done.')

#--------------------------------------------------------------------------------------
#--------------------------------------------------------------------------------------
