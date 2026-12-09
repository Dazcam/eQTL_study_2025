#--------------------------------------------------------------------------------------
#
#    test-gwas_clean_gwas.R
#      - Used in smr_format_gwas.R and ctwas_run.R (clean_gwas() and read_gwas_hg38()
#        in gwas_functions.R; both scripts read the GWAS with read_gwas_hg38())
#
#--------------------------------------------------------------------------------------

library(testthat)
suppressMessages({
  library(dplyr)
  library(tibble)
  library(stringr)
})

# Run without the function's log output (messages and the printed chromosome table)
clean_quiet <- function(gwas) {
  out <- NULL
  invisible(capture.output(out <- suppressMessages(clean_gwas(gwas))))
  out
}

clean_gwas_tbl <- tribble(
  ~SNP,  ~CHR, ~A1, ~A2, ~Z,
  "rs1", "1",  "A", "G", 1.0,
  "rs2", "2",  "C", "T", 2.0
)

test_that("a clean GWAS is returned unchanged", {
  expect_equal(clean_quiet(clean_gwas_tbl), clean_gwas_tbl)
})

test_that("non-rsID SNPs are removed", {
  gwas <- bind_rows(clean_gwas_tbl,
                    tibble(SNP = "1:12345:A:G", CHR = "1", A1 = "A", A2 = "G", Z = 3.0))
  expect_equal(clean_quiet(gwas)$SNP, c("rs1", "rs2"))
})

test_that("duplicate rsIDs keep only the first occurrence", {
  gwas <- bind_rows(clean_gwas_tbl,
                    tibble(SNP = "rs1", CHR = "1", A1 = "A", A2 = "C", Z = 9.0))
  out <- clean_quiet(gwas)
  expect_equal(out$SNP, c("rs1", "rs2"))
  expect_equal(out$Z[out$SNP == "rs1"], 1.0)
})

test_that("SNPs on alt contigs are removed", {
  gwas <- bind_rows(clean_gwas_tbl,
                    tibble(SNP = "rs3", CHR = "7_KI270803v1_alt", A1 = "A", A2 = "G", Z = 4.0))
  expect_equal(clean_quiet(gwas)$SNP, c("rs1", "rs2"))
})

test_that("SMR-style columns (b, se, p, N) are kept", {
  gwas <- tribble(
    ~SNP,  ~CHR, ~BP, ~A1, ~A2, ~b,  ~se,  ~p,    ~N,
    "rs1", "1",  100, "A", "G", 0.1, 0.05, 0.001, 1000,
    "rs1", "1",  100, "A", "G", 0.9, 0.05, 0.001, 1000
  )
  out <- clean_quiet(gwas)
  expect_equal(names(out), names(gwas))
  expect_equal(out$b, 0.1)
})

test_that("the log reports how many SNPs were removed for each reason", {
  gwas <- bind_rows(
    clean_gwas_tbl,
    tibble(SNP = c("1:12345:A:G", "rs1", "rs3"),
           CHR = c("1", "1", "7_KI270803v1_alt"),
           A1 = "A", A2 = "G", Z = 0)
  )
  invisible(capture.output({
    expect_message(clean_gwas(gwas), "Found 1 non-rsID SNPs")
    expect_message(clean_gwas(gwas), "Found 1 duplicate rsIDs")
    expect_message(clean_gwas(gwas), "Count of SNPs with 'alt' chromosomes: 1")
  }))
})

test_that("a numeric CHR stops with an error", {
  gwas <- clean_gwas_tbl |> mutate(CHR = as.numeric(CHR))
  expect_error(clean_quiet(gwas), "CHR must be read as character")
})

test_that("SNPs with a missing or blank CHR are removed and counted", {
  gwas <- bind_rows(clean_gwas_tbl,
                    tibble(SNP = c("rs3", "rs4"), CHR = c(NA, ""), A1 = "A", A2 = "G",
                           Z = 0))
  expect_equal(clean_quiet(gwas)$SNP, c("rs1", "rs2"))
  invisible(capture.output(
    expect_message(clean_gwas(gwas), "Found 2 SNPs with no CHR")
  ))
})

# A GWAS file with alt-contig SNPs among many numeric-chromosome rows
write_alt_gwas <- function() {
  gwas_file <- tempfile(fileext = ".tsv")
  tibble(SNP = c(paste0("rs", 1:1500), "rs9999"),
         CHR = c(rep("8", 1500), "7_KI270803v1_alt"),
         A1 = "A", A2 = "G", Z = 1) |>
    readr::write_tsv(gwas_file)
  gwas_file
}

test_that("read_gwas_hg38() keeps CHR as text, so alt contigs are removed", {
  gwas_file <- write_alt_gwas()
  gwas <- read_gwas_hg38(gwas_file)
  expect_type(gwas$CHR, "character")
  out <- clean_quiet(gwas)
  expect_false("rs9999" %in% out$SNP)
  expect_equal(nrow(out), 1500)
  expect_type(out$Z, "double")
  expect_type(out$A1, "character")
  unlink(gwas_file)
})

test_that("a GWAS read with CHR guessed as numeric is caught (the original bug)", {
  # readr guesses types from a sample of rows. In the ADHD, BPD and OCD GWAS the
  # sample held numeric chromosomes only, so CHR became a number and alt contig
  # names became NA; col_double() reproduces that guess
  gwas_file <- write_alt_gwas()
  gwas <- suppressWarnings(readr::read_tsv(gwas_file,
                                           col_types = readr::cols(CHR = readr::col_double(),
                                                                   .default = readr::col_guess())))
  expect_type(gwas$CHR, "double")
  expect_error(clean_quiet(gwas), "CHR must be read as character")
  unlink(gwas_file)
})

test_that("read_gwas_hg38() keeps alleles as text when they could read as logical", {
  gwas_file <- tempfile(fileext = ".tsv")
  tibble(SNP = c("rs1", "rs2"), CHR = "1", A1 = "T", A2 = "T", Z = 1) |>
    readr::write_tsv(gwas_file)
  gwas <- read_gwas_hg38(gwas_file)
  expect_type(gwas$A1, "character")
  expect_equal(gwas$A1, c("T", "T"))
  unlink(gwas_file)
})

test_that("read_gwas_hg38() converts numbers with as.numeric(), as SMR did", {
  gwas_file <- tempfile(fileext = ".tsv")
  writeLines(c("SNP\tCHR\tBP\tPVAL\tA1\tA2\tFRQ\tZ\tN\tDIRECTION",
               "rs1\t1\t100\t0.00586529\tA\tG\t0.12\t-1.5\t1000\t+-?"), gwas_file)
  gwas <- read_gwas_hg38(gwas_file)
  expect_identical(gwas$PVAL, as.numeric("0.00586529"))
  expect_type(gwas$BP, "double")
  expect_type(gwas$DIRECTION, "character")
  unlink(gwas_file)
})
