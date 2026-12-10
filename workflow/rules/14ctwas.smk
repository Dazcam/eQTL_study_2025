import os

localrules: ctwas_report


##  Settings  ------------------------------------------------------------------------------
CTW = config["ctwas"]

# Job message for copy_fusion_weights (lasso_cv_p null switches the filter off)
LASSO_CV_P = CTW["copy_fusion_weights"]["lasso_cv_p"]
LASSO_CV_LABEL = "off" if LASSO_CV_P is None else f"lasso CV p < {LASSO_CV_P}"


##  Rules  ---------------------------------------------------------------------------------

rule create_ld_matrices:
    output: CTW["create_ld_matrices"]["output"]
    params: ld_ref_dir = os.path.dirname(config["setup"]["get_hg38_refs"]["bim"]) + "/",
            out_dir    = CTW["create_ld_matrices"]["out_dir"]
    resources: threads = 1, mem_mb = 10000, time="5:30:00"
    singularity: config["containers"]["twas"]
    message:  "Creating LD matrices and variant info files for causal TWAS"
    benchmark: CTW["create_ld_matrices"]["benchmark"]
    log:       CTW["create_ld_matrices"]["log"]
    script:    CTW["create_ld_matrices"]["script"]


rule copy_fusion_weights:
    """
    Copy the real .wgt.RDat files (listed in the .pos file) whose lasso CV p-value is
    below lasso_cv_p into a clean directory for cTWAS. The directory is emptied first,
    because cTWAS loads every file in it.
    Note: Keep stub files in separate directory from weights or cTWAS chokes
    """
    input:   pos = config["twas_weights"]["make_pos_file"]["output"]
    output:  done = touch(CTW["copy_fusion_weights"]["output"]),
             qc = CTW["copy_fusion_weights"]["qc"]
    params:  src_dir    = config["twas_weights"]["compute_weights"]["outdir"],
             dest_dir   = CTW["copy_fusion_weights"]["dest_dir"],
             lasso_cv_p = CTW["copy_fusion_weights"]["lasso_cv_p"]
    singularity: config["containers"]["r_eqtl"]
    message:  "Copying FUSION weights (lasso CV filter: " + LASSO_CV_LABEL + ") for {wildcards.cell_type} to {params.dest_dir}"
    log:       CTW["copy_fusion_weights"]["log"]
    benchmark: CTW["copy_fusion_weights"]["benchmark"]
    script:    CTW["copy_fusion_weights"]["script"]

rule run_ctwas:
    input:  ld_mat      = rules.create_ld_matrices.output,
            gwas        = config["prep_gwas"]["add_hg38_coords_to_gwas"]["output"],
            weights     = rules.copy_fusion_weights.output,
            bim_file    = config["smr"]["cat_refs"]["cat_bim"],
            frq_file    = config["smr"]["cat_refs"]["cat_frq"],
            gene_lookup = config["gene_lookup"]
    output: CTW["run_ctwas"]["output"]
    params: ld_dir        = CTW["create_ld_matrices"]["out_dir"],
            weights_dir   = CTW["run_ctwas"]["weights_dir"],
            run_weight_qc = CTW["run_ctwas"]["run_weight_qc"],
            remove_mhc    = CTW["run_ctwas"]["remove_mhc"],
            mhc_chr       = config["mhc_region"]["chr"],
            mhc_start     = config["mhc_region"]["start"],
            mhc_end       = config["mhc_region"]["end"],
            ambig_maf_max = config["ambig_maf_max"],
            max_frq_diff  = config["max_frq_diff"]
    resources: threads = 6, mem_mb = 100000, time="1:00:00" # max PSS ~73 GB (Glu-DL x BPD); 80 GB was too low
    threads: 6
    singularity: config["containers"]["twas"]
    message:     "Running cTWAS"
    benchmark:   CTW["run_ctwas"]["benchmark"]
    log:         CTW["run_ctwas"]["log"]
    script:      CTW["run_ctwas"]["script"]

rule ctwas_report:
    # Note diff paths for output and out_file; Rmarkdown needs outfile to be relative to Rmd file
    input:
            ctwas_res   = expand(rules.run_ctwas.output, cell_type = config['cell_types'], gwas = config['gwas']),
            gene_lookup = config["gene_lookup"],
            rmd_script  = CTW["ctwas_report"]["script"]
    output: CTW["ctwas_report"]["output"]
    params: in_dir      = CTW["ctwas_report"]["in_dir"],
            bmark_dir   = CTW["ctwas_report"]["bmark_dir"],
            gene_lookup = lambda wc, input: "../" + input.gene_lookup,
            cell_types  = ",".join(config["cell_types"]),
            gwas        = ",".join(config["gwas"].keys()),
            pip_thresh  = CTW["sig_pip_thresh"],
            bf_thresh   = CTW["sig_bf_thresh"],
            output_file = CTW["ctwas_report"]["output_file"]
    singularity: config["containers"]["r_eqtl"]
    message:     "Generate cTWAS report"
    benchmark:   CTW["ctwas_report"]["benchmark"]
    log:         CTW["ctwas_report"]["log"]
    shell:
        """
        Rscript -e "rmarkdown::render('{input.rmd_script}', \
            output_file = '{params.output_file}', \
            params = list(in_dir = '{params.in_dir}', \
                          bmark_dir = '{params.bmark_dir}', \
                          gene_lookup = '{params.gene_lookup}', \
                          cell_types = '{params.cell_types}', \
                          gwas = '{params.gwas}', \
                          pip_thresh = {params.pip_thresh}, \
                          bf_thresh = {params.bf_thresh}))" > {log} 2>&1
        """


##  Final outputs, collected by rule all in the Snakefile  ---------------------------------
TARGETS = globals().setdefault("TARGETS", {})
TARGETS["14ctwas"] = [CTW["ctwas_report"]["output"]]
