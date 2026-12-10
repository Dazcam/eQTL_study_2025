import re


##  Settings  ------------------------------------------------------------------------------
PT = config["pseudotime"]

# Pseudotime quantile schemes: Q4, Q5 and Q6 equal-cell-number bins per trajectory.
# Single source for the pseudobulk script (params), its declared CSV outputs and the
# report inputs below. The pseudobulk QC figure has one panel per Q value (3 panels).
PT_Q_VALUES = [4, 5, 6]

# Genotype PCs are fixed for pseudotime; same value as the tensorQTL pipeline
PT_GENO_PC = config["tensorQTL"]["geno_pcs"]

# Every pseudobulk CSV written per trajectory ({trajectory} left as a wildcard)
PT_PSEUDOBULK_CSVS = [
    csv
    for n in PT_Q_VALUES
    for csv in expand(PT["pseudobulk"]["csv"],
                      quantile_n=n, bin=range(1, n + 1), allow_missing=True)
]

# Reference cell types for the report's "Overlap with Full Paper" section:
# all cell types except the pseudotime bins (NPC-to-*)
PT_ORIG_CELL_TYPES = [ct for ct in config["cell_types"] if "-to-" not in ct]

# Q4 bins exported to 05TENSORQTL as pseudo cell types ({trajectory}-Q4-Bin{bin}) for
# downstream pipelines: 05 path templates with the 06 wildcards left in
PT_EXPORT_FMT = dict(cell_type="{trajectory}-Q4-Bin{bin}", norm_method="quantile",
                     geno_pc=PT_GENO_PC, exp_pc="{exp_pc}")
PT_EXPORT_BED  = config["tensorQTL"]["prep_tensorQTL_input"]["exp_out"].format(**PT_EXPORT_FMT)
PT_EXPORT_PERM = config["tensorQTL"]["tensorqtl_perm"]["output"].format(**PT_EXPORT_FMT)
PT_EXPORT_COV  = config["tensorQTL"]["split_covariates"]["output"].format(**PT_EXPORT_FMT)
PT_EXPORT_NOM  = [config["tensorQTL"]["tensorqtl_nom"]["prefix_out"].format(**PT_EXPORT_FMT)
                  + f".cis_qtl_pairs.{c}.parquet" for c in range(1, 23)]
PT_EXPORT_WC   = dict(trajectory="|".join(map(re.escape, config["trajectories"])),
                      bin="[1-4]", exp_pc="[0-9]+")

# Exported files at each Q4 bin's final expPC (exp_pc_map)
PT_Q4_EXPORT_TARGETS = [
    path.format(trajectory=t, bin=b, exp_pc=config["exp_pc_map"][f"{t}-Q4-Bin{b}"])
    for t in config["trajectories"] for b in range(1, 5)
    for path in [PT_EXPORT_BED, PT_EXPORT_PERM, PT_EXPORT_COV]]

# cat_tensorqtl_nom: one concatenated nominal file per cell type (L1, L2 and Q4 bins) at the
# final expPC, written to 05TENSORQTL; the single nominal source for downstream pipelines
PT_CAT_NOM_REGEX = "|".join(map(re.escape, config["cell_types"]))
PT_CAT_NOM = [PT["cat_tensorqtl_nom"]["output"].format(
                  cell_type=ct, norm_method=NORM_METHOD, geno_pc=GENO_PC,
                  exp_pc=config["exp_pc_map"][ct])
              for ct in config["cell_types"]]


##  Functions  -----------------------------------------------------------------------------
def get_pseudotime_perm(wildcards=None):
    """Permutation output for every trajectory, Q value, bin and expPC (report input)."""
    return [PT["tensorqtl_perm"]["output"].format(trajectory=t, quantile_n=n, bin=b,
                                                  geno_pc=PT_GENO_PC, exp_pc=pc)
            for t in config["trajectories"] for n in PT_Q_VALUES
            for b in range(1, n + 1) for pc in config["tensorQTL"]["exp_pcs"]]


def pt_export_src(wc):
    """06 files for one Q4 bin at the requested expPC (pseudotime_export_tensorqtl)."""
    src = dict(trajectory=wc.trajectory, quantile_n=4, bin=wc.bin,
               geno_pc=PT_GENO_PC, exp_pc=wc.exp_pc)
    prefix = PT["tensorqtl_nom"]["prefix_out"].format(**src)
    return {"nom":  [f"{prefix}.cis_qtl_pairs.{c}.parquet" for c in range(1, 23)],
            "perm": PT["tensorqtl_perm"]["output"].format(**src),
            "cov":  PT["split_covariates"]["output"].format(**src)}


def cat_nom_inputs(wc):
    """05 nominal parquets (chr 1-22) and perm output for one cell type. For the Q4 bins
    these are the files written by pseudotime_export_tensorqtl."""
    tq = config["tensorQTL"]
    prefix = tq["tensorqtl_nom"]["prefix_out"].format(**wc)
    return {"parquets": [f"{prefix}.cis_qtl_pairs.{c}.parquet" for c in range(1, 23)],
            "perm":     tq["tensorqtl_perm"]["output"].format(**wc)}


##  Rules  ---------------------------------------------------------------------------------

rule pseudotime_subset:
    input:  h5ad   = config["scanpy"]["clusters_h5ad"]
    output: h5ad   = PT["subset"]["h5ad"]
    conda:  conda_env(PT["env"])
    resources: threads = 2, mem_mb = 180000, time = "00:30:00"
    threads: 2
    log:    PT["subset"]["log"]
    benchmark: PT["subset"]["benchmark"]
    message: "Subsetting trajectory: {wildcards.trajectory}"
    script: PT["subset"]["script"]

rule pseudotime_palantir:
    input:  h5ad   = rules.pseudotime_subset.output.h5ad
    output: h5ad   = PT["palantir"]["h5ad"]
    params: n_neighbors   = PT["palantir"]["n_neighbors"],
            n_pcs         = PT["palantir"]["n_pcs"],
            n_dcs         = PT["palantir"]["n_dcs"],
            num_waypoints = PT["palantir"]["num_waypoints"],
            root_gene     = PT["palantir"]["root_gene"],
            terminal_markers = PT["palantir"]["terminal_markers"]
    conda:  conda_env(PT["env"])
    resources: threads = 4, mem_mb = 96000, time = "01:00:00"
    threads: 4
    log:    PT["palantir"]["log"]
    benchmark: PT["palantir"]["benchmark"]
    message: "Running Palantir pseudotime for trajectory: {wildcards.trajectory}"
    script: PT["palantir"]["script"]

rule pseudotime_pseudobulk:
    input:  h5ad     = rules.pseudotime_palantir.output.h5ad,
            geno     = config["geno_post_impute"]["get_sample_list"]["output"]
    output: sentinel = PT["pseudobulk"]["sentinel"],
            csvs     = PT_PSEUDOBULK_CSVS
    params: q_values = PT_Q_VALUES
    conda:  conda_env(PT["env"])
    resources: threads = 2, mem_mb = 90000, time = "00:15:00"
    threads: 2
    log:    PT["pseudobulk"]["log"]
    benchmark: PT["pseudobulk"]["benchmark"]
    message: "Generating pseudobulk quantile bins for trajectory: {wildcards.trajectory}"
    script: PT["pseudobulk"]["script"]

rule pseudotime_prep_tensorqtl:
    input:  cov_file    = config["geno_post_impute"]["calc_genotype_pcs"]["output"],
            sex_file    = config["scanpy"]["metadata_per_sample"],
            gene_lookup = config["gene_lookup"],
            pseudobulk  = PT["pseudobulk"]["csv"]
    output: exp_out     = PT["prep_tensorqtl"]["exp_out"],
            cov_out     = PT["prep_tensorqtl"]["cov_out"],
            report_rds  = PT["prep_tensorqtl"]["report_rds"]
    params: cell_type   = "{trajectory}-Q{quantile_n}-Bin{bin}",
            norm_method = "quantile"
    singularity: config["containers"]["r_eqtl"]
    resources: threads = 1, mem_mb = 6000, time = "2:00:00"
    log:    PT["prep_tensorqtl"]["log"]
    benchmark: PT["prep_tensorqtl"]["benchmark"]
    message: "Prepping tensorQTL inputs for {wildcards.trajectory} Q{wildcards.quantile_n} bin {wildcards.bin}"
    script: PT["prep_tensorqtl"]["script"]

rule pseudotime_split_covariates:
    input:  rules.pseudotime_prep_tensorqtl.output.cov_out
    output: PT["split_covariates"]["output"]
    params: cell_type = "{trajectory}-Q{quantile_n}-Bin{bin}"
    singularity: config["containers"]["r_eqtl"]
    resources: threads = 1, mem_mb = 6000, time = "1:00:00"
    log:    PT["split_covariates"]["log"]
    benchmark: PT["split_covariates"]["benchmark"]
    message: "Splitting covariates for {wildcards.trajectory} Q{wildcards.quantile_n} bin {wildcards.bin} genPC {wildcards.geno_pc} expPC {wildcards.exp_pc}"
    script: PT["split_covariates"]["script"]

rule pseudotime_zip_bed:
    input:  rules.pseudotime_prep_tensorqtl.output.exp_out
    output: PT["zip_bed"]["output"]
    envmodules: config["envmodules"]["htslib"]
    resources: threads = 1, mem_mb = 2000, time = "15:00"
    log:    PT["zip_bed"]["log"]
    benchmark: PT["zip_bed"]["benchmark"]
    message: "bgzip and tabix BED for {wildcards.trajectory} Q{wildcards.quantile_n} bin {wildcards.bin}"
    shell:
            """
            exec > {log} 2>&1
            bgzip -c {input} > {output}
            tabix -p bed {output}
            """

rule pseudotime_tensorqtl_nom:
    input:  genotypes  = config["tensorQTL"]["convert_genotypes"]["output"],
            counts     = rules.pseudotime_zip_bed.output,
            covariates = rules.pseudotime_split_covariates.output
    output: [PT["tensorqtl_nom"]["prefix_out"] + f".cis_qtl_pairs.{c}.parquet" for c in range(1, 23)]
    params: prefix_in  = config["tensorQTL"]["tensorqtl_nom"]["prefix_in"],
            prefix_out = PT["tensorqtl_nom"]["prefix_out"],
            window     = config["window"]
    singularity: config["containers"]["tensorqtl"]
    resources: threads = 4, mem_mb = 20000, time = "30:00"
    threads: 4
    log:    PT["tensorqtl_nom"]["log"]
    benchmark: PT["tensorqtl_nom"]["benchmark"]
    message: "tensorQTL nominal for {wildcards.trajectory} Q{wildcards.quantile_n} bin {wildcards.bin} expPC {wildcards.exp_pc}"
    shell:
            """
            python3 -m tensorqtl {params.prefix_in} {input.counts} {params.prefix_out} \
               --covariates {input.covariates} \
               --window {params.window} \
               --mode cis_nominal > {log} 2>&1
            """

rule pseudotime_tensorqtl_perm:
    input:  genotypes  = config["tensorQTL"]["convert_genotypes"]["output"],
            counts     = rules.pseudotime_zip_bed.output,
            covariates = rules.pseudotime_split_covariates.output
    output: PT["tensorqtl_perm"]["output"]
    params: prefix_in  = config["tensorQTL"]["tensorqtl_perm"]["prefix_in"],
            prefix_out = PT["tensorqtl_perm"]["prefix_out"],
            window     = config["window"]
    singularity: config["containers"]["tensorqtl"]
    resources: threads = 4, mem_mb = 20000, time = "2:00:00"
    threads: 4
    log:    PT["tensorqtl_perm"]["log"]
    benchmark: PT["tensorqtl_perm"]["benchmark"]
    message: "tensorQTL permutation for {wildcards.trajectory} Q{wildcards.quantile_n} bin {wildcards.bin} expPC {wildcards.exp_pc}"
    shell:
            """
            python3 -m tensorqtl {params.prefix_in} {input.counts} {params.prefix_out} \
               --covariates {input.covariates} \
               --window {params.window} \
               --mode cis > {log} 2>&1
            """

rule pseudotime_export_bed:
    input:  PT["prep_tensorqtl"]["exp_out"].format(trajectory="{trajectory}", quantile_n=4, bin="{bin}")
    output: PT_EXPORT_BED
    log:    PT["export_bed"]["log"]
    benchmark: PT["export_bed"]["benchmark"]
    wildcard_constraints: trajectory = PT_EXPORT_WC["trajectory"], bin = PT_EXPORT_WC["bin"]
    message: "Copy {wildcards.trajectory} Q4 bin {wildcards.bin} expression BED into 05TENSORQTL"
    shell:  "cp {input} {output} > {log} 2>&1"

rule pseudotime_export_tensorqtl:
    input:  unpack(pt_export_src)
    output: nom  = PT_EXPORT_NOM,
            perm = PT_EXPORT_PERM,
            cov  = PT_EXPORT_COV
    log:    PT["export_tensorqtl"]["log"]
    benchmark: PT["export_tensorqtl"]["benchmark"]
    wildcard_constraints: **PT_EXPORT_WC
    message: "Copy {wildcards.trajectory} Q4 bin {wildcards.bin} expPC {wildcards.exp_pc} tensorQTL output into 05TENSORQTL"
    shell:
            """
            exec > {log} 2>&1
            src=({input.nom})
            dst=({output.nom})
            for i in "${{!src[@]}}"; do cp "${{src[$i]}}" "${{dst[$i]}}"; done
            cp {input.perm} {output.perm}
            cp {input.cov} {output.cov}
            echo "Copied ${{#src[@]}} nominal parquets, perm and covariates"
            """

rule cat_tensorqtl_nom:
    input:  unpack(cat_nom_inputs)
    output: tsv = PT["cat_tensorqtl_nom"]["output"],
            qc  = PT["cat_tensorqtl_nom"]["qc"]
    params: script = PT["cat_tensorqtl_nom"]["script"]
    singularity: config["containers"]["tensorqtl"]
    resources: threads = 1, mem_mb = 40000, time = "2:00:00"
    log:    PT["cat_tensorqtl_nom"]["log"]
    benchmark: PT["cat_tensorqtl_nom"]["benchmark"]
    wildcard_constraints: cell_type = PT_CAT_NOM_REGEX
    message: "Concatenate and check tensorQTL nominal output for {wildcards.cell_type}"
    shell:
            """
            python3 {params.script} \
              --parquets {input.parquets} \
              --perm {input.perm} \
              --out {output.tsv} \
              --qc {output.qc} \
              --cell_type {wildcards.cell_type} > {log} 2>&1
            """

rule pseudotime_report:
    input:  perm           = get_pseudotime_perm(),
            gene_lookup    = config["gene_lookup"],
            rmd_script     = PT["report"]["script"]
    output: PT["report"]["html"]
    params: in_dir              = PT["report"]["in_dir"],
            cell_type_perm_dir  = PT["report"]["cell_type_perm_dir"],
            output_file         = PT["report"]["output_file"],
            bmark_dir           = PT["report"]["bmark_dir"],
            gene_lookup         = lambda wc, input: "../" + input.gene_lookup,
            trajectories        = ",".join(config["trajectories"]),
            q_values            = ",".join(map(str, PT_Q_VALUES)),
            exp_pcs             = ",".join(map(str, config["tensorQTL"]["exp_pcs"])),
            geno_pc             = PT_GENO_PC,
            window              = config["window"],
            orig_cell_types     = ",".join(PT_ORIG_CELL_TYPES),
            orig_exp_pcs        = ",".join(str(config["exp_pc_map"][ct]) for ct in PT_ORIG_CELL_TYPES),
            q4_exp_pcs          = ",".join(f"{t}-Q4-Bin{b}={config['exp_pc_map'][f'{t}-Q4-Bin{b}']}"
                                           for t in config["trajectories"] for b in range(1, 5)),
            n_neighbors         = PT["palantir"]["n_neighbors"],
            n_pcs               = PT["palantir"]["n_pcs"],
            n_dcs               = PT["palantir"]["n_dcs"],
            num_waypoints       = PT["palantir"]["num_waypoints"],
            root_gene           = PT["palantir"]["root_gene"],
            terminal_markers    = ",".join(f"{k}={v}" for k, v in PT["palantir"]["terminal_markers"].items()),
            subset_logs         = ",".join("../" + PT["subset"]["log"].format(trajectory=t) for t in config["trajectories"])
    singularity: config["containers"]["r_eqtl"]
    resources: threads = 1, mem_mb = 8000, time = "1:00:00"
    log:    PT["report"]["log"]
    benchmark: PT["report"]["benchmark"]
    message: "Generating pseudotime eQTL report"
    shell:
        """
        Rscript -e "rmarkdown::render('{input.rmd_script}', \
            output_file = '{params.output_file}', \
            params = list(
                in_dir             = '{params.in_dir}',
                cell_type_perm_dir = '{params.cell_type_perm_dir}',
                bmark_dir          = '{params.bmark_dir}',
                gene_lookup        = '{params.gene_lookup}',
                trajectories       = '{params.trajectories}',
                q_values           = '{params.q_values}',
                exp_pcs            = '{params.exp_pcs}',
                geno_pc            = '{params.geno_pc}',
                window             = '{params.window}',
                orig_cell_types    = '{params.orig_cell_types}',
                orig_exp_pcs       = '{params.orig_exp_pcs}',
                q4_exp_pcs         = '{params.q4_exp_pcs}',
                n_neighbors        = '{params.n_neighbors}',
                n_pcs              = '{params.n_pcs}',
                n_dcs              = '{params.n_dcs}',
                num_waypoints      = '{params.num_waypoints}',
                root_gene          = '{params.root_gene}',
                terminal_markers   = '{params.terminal_markers}',
                subset_logs        = '{params.subset_logs}'
            ))" > {log} 2>&1
        """


##  Final outputs, collected by rule all in the Snakefile  ---------------------------------
TARGETS = globals().setdefault("TARGETS", {})
TARGETS["06pseudotime"] = [PT["report"]["html"], PT_Q4_EXPORT_TARGETS, PT_CAT_NOM]
