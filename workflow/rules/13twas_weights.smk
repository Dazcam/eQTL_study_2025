##  Settings  ------------------------------------------------------------------------------
TW = config["twas_weights"]

# Gene coordinates for the cis window: gene_body (start/end) or tss (strand-aware TSS)
COORD_MODE = TW["prep_exp_data"]["coord_mode"]
if COORD_MODE not in ("gene_body", "tss"):
    raise ValueError(f"twas_weights prep_exp_data coord_mode must be gene_body or tss, not {COORD_MODE}")
TW_COORD = TW["prep_exp_data"]["coord"].format(cell_type="{cell_type}", coord_mode=COORD_MODE)


##  Functions  -----------------------------------------------------------------------------
def tw_exp_bed(w):
    """05 expression BED (prep_tensorQTL_input) for the final norm method."""
    return config["tensorQTL"]["prep_tensorQTL_input"]["exp_out"].format(
        cell_type=w.cell_type, norm_method=NORM_METHOD)


def tw_covar(key):
    """prepare_covar output (or its tensorQTL input) at the cell type's exp_pc_map value."""
    def f(w):
        exp_pc = config["exp_pc_map"][w.cell_type]
        if key == "tensorqtl":
            return config["tensorQTL"]["split_covariates"]["output"].format(
                cell_type=w.cell_type, norm_method=NORM_METHOD, geno_pc=GENO_PC, exp_pc=exp_pc)
        return TW["prepare_covar"]["output"].format(cell_type=w.cell_type, exp_pc=exp_pc)
    return f


##  Rules  ---------------------------------------------------------------------------------

rule prep_exp_data:
    input:  expr = tw_exp_bed,
            gene_lookup = config["gene_lookup"]
    output: exp = TW["prep_exp_data"]["exp"],
            coord = TW_COORD
    params: run_test = config['twas_run_test'],
            coord_mode = COORD_MODE
    singularity: config["containers"]["r_eqtl"]
    message: "Creating plink ready expression data and gene coordinate file for FUSION weight calculation"
    benchmark: TW["prep_exp_data"]["benchmark"]
    log:    TW["prep_exp_data"]["log"]
    script: TW["prep_exp_data"]["script"]

rule convert_vcf:
    input: config["geno_post_impute"]["exclude_SNPs"]["output"]
    output: bed = TW["convert_vcf"]["bed"],
            bim = TW["convert_vcf"]["bim"],
            fam = TW["convert_vcf"]["fam"]
    params: prefix = TW["convert_vcf"]["prefix"]
    envmodules: config["envmodules"]["plink"]
    message: "Converting autosomal genotypes from VCF to PLINK binary (bed/bim/fam) format for FUSION weight calculation"
    benchmark: TW["convert_vcf"]["benchmark"]
    log:    TW["convert_vcf"]["log"]
    shell:  """plink2 --vcf {input} --autosome --make-bed --out {params.prefix} > {log} 2>&1"""

rule make_snplist:
    # Same 1000G QC as SMR and cTWAS. The frequencies come from 12SMR calc_geno_freq and
    # cat_refs (read by path, so 13 runs without 12 included once those files exist)
    input:  afreq = config["smr"]["calc_geno_freq"]["afreq"],
            frq = config["smr"]["cat_refs"]["cat_frq"]
    output: TW["make_snplist"]["snp_lst"]
    params: ambig_maf_max = config["ambig_maf_max"],
            max_frq_diff = config["max_frq_diff"]
    resources: mem_mb = 30000
    singularity: config["containers"]["r_eqtl"]
    message: "List the genotype SNPs that pass the 1000G QC, for FUSION"
    benchmark: TW["make_snplist"]["benchmark"]
    log:    TW["make_snplist"]["log"]
    script: TW["make_snplist"]["script"]

rule prepare_covar:
    input:  tw_covar("tensorqtl")
    output: TW["prepare_covar"]["output"]
    message: "Prepare covariate gene expression data for FUSION"
    singularity: config["containers"]["r_eqtl"]
    benchmark: TW["prepare_covar"]["benchmark"]
    log:  TW["prepare_covar"]["log"]
    script:   TW["prepare_covar"]["script"]

rule compute_weights:
    input:  bed = rules.convert_vcf.output.bed,
            bim = rules.convert_vcf.output.bim,
            fam = rules.convert_vcf.output.fam,
            expr_file = rules.prep_exp_data.output.exp,
            coord_file = rules.prep_exp_data.output.coord,
            snp_lst = rules.make_snplist.output,
            covar = tw_covar("fusion")
    output: touch(TW["compute_weights"]["output"])
    params: prefix_in = TW["convert_vcf"]["prefix"],
            outdir = TW["compute_weights"]["outdir"],
            tmp_dir = TW["compute_weights"]["tmp_dir"],
            fusion_script = config["tools"]["fusion"],
            gcta = config["tools"]["gcta"],
            gemma = config["tools"]["gemma"],
            plink = TW["compute_weights"]["plink"],
            plink2 = TW["compute_weights"]["plink2"],
            cis_window = config["window"],
            hsq_p = TW["compute_weights"]["hsq_p"],
            crossval = TW["compute_weights"]["crossval"],
            models = TW["compute_weights"]["models"]
    singularity: config["containers"]["twas"]
    resources: threads = 16, mem_mb = 32000, time = "1-00:00:00"
    threads: 16
    message: "Running FUSION weights for ALL genes in {wildcards.cell_type}"
    benchmark: TW["compute_weights"]["benchmark"]
    log: TW["compute_weights"]["log"]
    shell:
        r"""
        echo "Starting weight computation for {wildcards.cell_type}" > {log}

        # Stop now rather than write empty weights if either PLINK cannot run
        {params.plink} --version >> {log} 2>&1 || {{ echo "ERROR: cannot run {params.plink}" >> {log}; exit 1; }}
        {params.plink2} --version >> {log} 2>&1 || {{ echo "ERROR: cannot run {params.plink2}" >> {log}; exit 1; }}

        export COORD={input.coord_file}
        export EXPR={input.expr_file}
        export SNPLIST={input.snp_lst}
        export COVAR={input.covar}
        export GENOPREFIX={params.prefix_in}
        export OUTDIR={params.outdir}
        export GENE_LOG_DIR={params.tmp_dir}/{wildcards.cell_type}_gene_logs

        mkdir -p $OUTDIR
        rm -rf $GENE_LOG_DIR
        mkdir -p $GENE_LOG_DIR

        # One gene, with the same steps as a serial loop. Its log lines go to its own
        # file (GLOG) so that genes running at the same time do not interleave
        run_gene() {{
            CHR=$1; START=$2; END=$3; GENE=$4
            GLOG="$GENE_LOG_DIR/${{GENE}}.log"
            echo "Processing $GENE" > $GLOG

            WORKDIR="{params.tmp_dir}/{wildcards.cell_type}/${{GENE}}"
            mkdir -p $WORKDIR

            CIS_START=$((START - {params.cis_window}))
            CIS_END=$((END + {params.cis_window}))
            [ $CIS_START -lt 0 ] && CIS_START=0

            # Extract cis SNPs
            {params.plink2} --bfile $GENOPREFIX \
                   --chr $CHR \
                   --from-bp $CIS_START \
                   --to-bp $CIS_END \
                   --extract $SNPLIST \
                   --force-intersect \
                   --make-bed \
                   --out $WORKDIR/cis || true

            for ext in bed bim fam; do
                [[ -s "$WORKDIR/cis.$ext" ]] || touch "$WORKDIR/cis.$ext"
            done

            # Extract expression column
            COL=$(head -1 $EXPR | tr '\t' '\n' | grep -n -w $GENE | cut -d: -f1)
            cut -f1,2,$COL $EXPR > $WORKDIR/pheno.txt

            # Run FUSION if SNPs exist; remove weights left by an earlier run first
            OUTPREFIX="$OUTDIR/${{GENE}}"
            rm -f "$OUTPREFIX.wgt.RDat"
            if [ -s "$WORKDIR/cis.bed" ]; then
                Rscript {params.fusion_script} \
                    --bfile $WORKDIR/cis \
                    --pheno $WORKDIR/pheno.txt \
                    --covar $COVAR \
                    --hsq_p {params.hsq_p} \
                    --crossval {params.crossval} \
                    --tmp $OUTPREFIX.tmp \
                    --PATH_gemma {params.gemma} \
                    --PATH_gcta {params.gcta} \
                    --PATH_plink {params.plink} \
                    --verbose 2 \
                    --models {params.models} \
                    --out $OUTPREFIX >> $GLOG 2>&1 || true
            fi

            [ -f "$OUTPREFIX.wgt.RDat" ] || touch "$OUTPREFIX.wgt.RDat"

            rm -rf $WORKDIR
            if [ ! -d "$WORKDIR" ]; then
              echo "$WORKDIR removed" >> $GLOG
            else
              echo "WARNING: Failed to remove $WORKDIR" >> $GLOG
            fi
        }}
        export -f run_gene

        # One thread per program (R/OpenBLAS, GCTA), as in a single-CPU serial run; the
        # libraries otherwise start a thread per CPU in every gene and oversubscribe the job
        export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

        # Up to {threads} genes at a time, one line of the coordinate file each
        tail -n +2 $COORD | xargs -P {threads} -L 1 bash -c 'run_gene "$@"' _

        # Gene logs into the rule log in coordinate-file order
        tail -n +2 $COORD | cut -f 4 | while read GENE; do
            cat "$GENE_LOG_DIR/${{GENE}}.log" >> {log}
        done
        rm -rf $GENE_LOG_DIR

        echo "All genes completed" >> {log}
        """

rule make_pos_file:
    input:  weights = rules.compute_weights.output,
            coord = rules.prep_exp_data.output.coord,
            expr = rules.prep_exp_data.output.exp
    output: TW["make_pos_file"]["output"]
    params: cis_window = config["window"]
    message:  "Generate FUSION .pos file for {wildcards.cell_type}"
    benchmark: TW["make_pos_file"]["benchmark"]
    log:      TW["make_pos_file"]["log"]
    script:   TW["make_pos_file"]["script"]

rule twas_weights_report:
    input:  pos = expand(rules.make_pos_file.output, cell_type = config['cell_types']),
            coord = expand(rules.prep_exp_data.output.coord, cell_type = config['cell_types']),
            rmd_script = TW["twas_weights_report"]["script"],
            functions = TW["twas_weights_report"]["functions"]
    output: TW["twas_weights_report"]["output"]
    params: cell_types = ",".join(config["cell_types"]),
            weights_dir = lambda w: TW["compute_weights"]["outdir"],
            pos_file = lambda w: TW["make_pos_file"]["output"],
            coord_file = lambda w: TW_COORD,
            coord_mode = COORD_MODE,
            weights_log = lambda w: TW["compute_weights"]["log"],
            bmark_dir = TW["twas_weights_report"]["bmark_dir"],
            cis_window = config["window"],
            hsq_p = TW["compute_weights"]["hsq_p"],
            crossval = TW["compute_weights"]["crossval"],
            models = TW["compute_weights"]["models"],
            ambig_maf_max = config["ambig_maf_max"],
            max_frq_diff = config["max_frq_diff"]
    singularity: config["containers"]["r_eqtl"]
    message:  "Generate TWAS weights report"
    benchmark: TW["twas_weights_report"]["benchmark"]
    log: TW["twas_weights_report"]["log"]
    shell:
        """
        Rscript -e "wd <- getwd(); rmarkdown::render('{input.rmd_script}', \
            output_file = file.path(wd, '{output}'), \
            knit_root_dir = wd, \
            params = list(cell_types = '{params.cell_types}', \
                          weights_dir = '{params.weights_dir}', \
                          pos_file = '{params.pos_file}', \
                          coord_file = '{params.coord_file}', \
                          weights_log = '{params.weights_log}', \
                          bmark_dir = '{params.bmark_dir}', \
                          cis_window = '{params.cis_window}', \
                          coord_mode = '{params.coord_mode}', \
                          hsq_p = '{params.hsq_p}', \
                          crossval = '{params.crossval}', \
                          models = '{params.models}', \
                          ambig_maf_max = '{params.ambig_maf_max}', \
                          max_frq_diff = '{params.max_frq_diff}'))" > {log} 2>&1
        """


##  Final outputs, collected by rule all in the Snakefile  ---------------------------------
TARGETS = globals().setdefault("TARGETS", {})
TARGETS["13twas_weights"] = [TW["twas_weights_report"]["output"]]
