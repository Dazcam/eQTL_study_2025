#--------------------------------------------------------------------------------------
#
#    Concatenate and check tensorQTL nominal output for one cell type
#
#--------------------------------------------------------------------------------------
#
# Pipeline:  06PSEUDOTIME | Rule: cat_tensorqtl_nom (one job per cell type)
#            Upstream:   05TENSORQTL tensorqtl_nom, tensorqtl_perm (L1, L2);
#                        pseudotime_export_tensorqtl (Q4 bins, copied into 05)
#            Downstream: 07 pi1_enrich_internal, pi1_enrich_jang; 12 create_query;
#                        15 eqtl_effect_sizes, eqtl_effect_replication
#
# Purpose:   - Read the chr 1-22 nominal parquet files at the cell type's final expPC
#            - Drop rows whose variant ID is missing ('.'): they cannot be matched
#              by ID downstream
#            - Drop rows with a missing slope, slope_se or pval_nominal: tensorQTL
#              could not estimate the effect (count and pairs logged)
#            - Check the result and stop on: duplicated gene-variant pairs,
#              af outside [0, 1], p outside [0, 1]
#            - Compare the genes with the permutation output (logged)
#            - Write one gzipped TSV with every tensorQTL column, and a QC table
#
# Inputs:    --parquets  tensorQTL nominal parquet files in 05TENSORQTL, chr 1-22
#            --perm      tensorQTL permutation output in 05TENSORQTL (genes tested)
#            --cell_type cell type name
#
# Outputs:   --out       gzipped TSV in 05TENSORQTL/tensorqtl_cat_nom; tensorQTL
#                        nominal columns unchanged (af = ALT allele frequency)
#            --qc        one-row TSV: rows read, dropped and kept, genes, SNPs per
#                        gene, gene overlap with the permutation output
#
# Notes:     Run with python3 from a shell rule in the tensorQTL container (pyarrow);
#            stderr is redirected to the rule log.
#
#--------------------------------------------------------------------------------------

import argparse
import logging
import sys

import pandas as pd

## Set up logging (stderr goes to the rule log)
logging.basicConfig(stream=sys.stderr, level=logging.INFO,
                    format="%(asctime)s %(levelname)s %(message)s")
log = logging.getLogger()
sys.excepthook = lambda *exc: log.error("Uncaught exception", exc_info=exc)

log.info("Concatenating tensorQTL nominal output ...")

##  Variables  -------------------------------------------------------------------------
parser = argparse.ArgumentParser(description="Concatenate and check tensorQTL nominal output")
parser.add_argument("--parquets",  required=True, nargs="+", help="Nominal parquet files, chr 1-22")
parser.add_argument("--perm",      required=True, help="tensorQTL permutation output")
parser.add_argument("--out",       required=True, help="Output gzipped TSV")
parser.add_argument("--qc",        required=True, help="Output QC table")
parser.add_argument("--cell_type", required=True, help="Cell type name")
args = parser.parse_args()

parquets  = args.parquets
perm_file = args.perm
out_file  = args.out
qc_file   = args.qc
cell_type = args.cell_type

variables = {
    "cell_type":  cell_type,
    "n_parquets": len(parquets),
    "perm_file":  perm_file,
    "out_file":   out_file,
    "qc_file":    qc_file,
}
width = max(map(len, variables))
log.info("Variables")
log.info("============================")
for name, value in variables.items():
    log.info(f"{name:<{width}}  {value}")
log.info("============================")


def fail(msg):
    log.error(msg)
    sys.exit(msg)


##  Read  ------------------------------------------------------------------------------
if len(parquets) != 22:
    fail(f"Expected 22 parquet files (chr 1-22), got {len(parquets)}")

tables = []
for f in parquets:
    t = pd.read_parquet(f)
    log.info(f"{f}: {len(t):,} rows")
    tables.append(t)
nom = pd.concat(tables, ignore_index=True)
del tables
n_read = len(nom)
log.info(f"Rows read: {n_read:,}; columns: {', '.join(nom.columns)}")

##  Clean and check  -------------------------------------------------------------------
missing_id = nom["variant_id"] == "."
log.info(f"Rows with variant ID '.' dropped: {int(missing_id.sum()):,} "
         f"({nom.loc[missing_id, 'phenotype_id'].nunique():,} genes)")
nom = nom.loc[~missing_id].reset_index(drop=True)

stat_cols = ["slope", "slope_se", "pval_nominal"]
missing_stat = nom[stat_cols].isna().any(axis=1)
n_missing_stat = int(missing_stat.sum())
log.info(f"Rows with a missing slope, slope_se or pval_nominal dropped: {n_missing_stat:,}")
if n_missing_stat:
    log.info("Dropped pairs (first 20):\n" +
             nom.loc[missing_stat].head(20).to_string(index=False))
nom = nom.loc[~missing_stat].reset_index(drop=True)

n_dup = int(nom.duplicated(["phenotype_id", "variant_id"]).sum())
if n_dup:
    fail(f"{n_dup:,} duplicated phenotype_id-variant_id pairs")

if not nom["af"].between(0, 1).all():
    fail("af values outside [0, 1]")
if not nom["pval_nominal"].between(0, 1).all():
    fail("pval_nominal values outside [0, 1]")
log.info(f"Rows with pval_nominal = 0 (underflow): {int((nom['pval_nominal'] == 0).sum()):,}")
log.info("Checks passed: no duplicated pairs, af and p within [0, 1]")

##  Compare genes with the permutation output  -----------------------------------------
perm_genes = set(pd.read_csv(perm_file, sep="\t", usecols=["phenotype_id"])["phenotype_id"])
nom_genes  = set(nom["phenotype_id"])
only_perm  = perm_genes - nom_genes
only_nom   = nom_genes - perm_genes
log.info(f"Genes: nominal {len(nom_genes):,}, permutation {len(perm_genes):,}, "
         f"in permutation only {len(only_perm):,}, in nominal only {len(only_nom):,}")
for label, genes in [("permutation only", only_perm), ("nominal only", only_nom)]:
    if genes:
        log.info(f"First genes in {label}: {', '.join(sorted(genes)[:10])}")

##  Write  -----------------------------------------------------------------------------
snps_per_gene = nom.groupby("phenotype_id").size()
qc = pd.DataFrame([{
    "cell_type":          cell_type,
    "rows_read":          n_read,
    "rows_missing_id":    int(missing_id.sum()),
    "rows_missing_stat":  n_missing_stat,
    "rows_kept":          len(nom),
    "genes":              len(nom_genes),
    "genes_perm":         len(perm_genes),
    "genes_perm_only":    len(only_perm),
    "genes_nominal_only": len(only_nom),
    "snps_per_gene_mean": round(snps_per_gene.mean(), 1),
    "snps_per_gene_median": snps_per_gene.median(),
    "snps_per_gene_min":  snps_per_gene.min(),
    "snps_per_gene_max":  snps_per_gene.max(),
}])
qc.to_csv(qc_file, sep="\t", index=False)
log.info(f"QC table written to {qc_file}")

nom.to_csv(out_file, sep="\t", index=False, compression="gzip")
log.info(f"Wrote {len(nom):,} rows to {out_file}")
log.info("Done.")

#--------------------------------------------------------------------------------------
#--------------------------------------------------------------------------------------
