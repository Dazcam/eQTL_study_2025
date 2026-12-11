##  Settings  ------------------------------------------------------------------------------
SUS = config["susie"]


##  Functions  -----------------------------------------------------------------------------
def susie_exp_bed(w):
    """05 expression BED (prep_tensorQTL_input) for the final norm method."""
    return config["tensorQTL"]["prep_tensorQTL_input"]["exp_out"].format(
        cell_type=w.cell_type, norm_method=NORM_METHOD)


def susie_covar(w):
    """05 covariates (split_covariates) at the cell type's exp_pc_map value."""
    return config["tensorQTL"]["split_covariates"]["output"].format(
        cell_type=w.cell_type, norm_method=NORM_METHOD, geno_pc=GENO_PC,
        exp_pc=config["exp_pc_map"][w.cell_type])


def susie_perm(w):
    """05 permutation results at the cell type's exp_pc_map value."""
    return perm_files([w.cell_type])[0]


def susie_ready(key):
    """prep_susie_input output at the cell type's exp_pc_map value."""
    return lambda w: SUS["prep_susie_input"][key].format(
        cell_type=w.cell_type, exp_pc=config["exp_pc_map"][w.cell_type])


def susie_batch_files(w):
    return expand(rules.run_susie.output.cs_hp_out,
                  cell_type     = w.cell_type,
                  batch_index   = range(1, config["susie_batches"] + 1),
                  susie_batches = config["susie_batches"])


##  Rules  ---------------------------------------------------------------------------------

rule prep_susie_gene_meta:
    input:  bed         = susie_exp_bed,
            gene_lookup = config["gene_lookup"]
    output: SUS["prep_susie_gene_meta"]["output"]
    singularity: config["containers"]["r_eqtl"]
    message:     "Create gene metadata file for {wildcards.cell_type} for SuSiE"
    benchmark:   SUS["prep_susie_gene_meta"]["benchmark"]
    log:         SUS["prep_susie_gene_meta"]["log"]
    script: SUS["prep_susie_gene_meta"]["script"]

rule vcf_to_dosage:
    input:  config["geno_post_impute"]["exclude_SNPs"]["output"]
    output: dosage = SUS["vcf_to_dosage"]["out_dosage"],
            idx    = SUS["vcf_to_dosage"]["out_idx"]
    envmodules: config["envmodules"]["bcftools"]
    message:    "Generate an allele dosage file from the genotype VCF for SuSiE"
    benchmark:  SUS["vcf_to_dosage"]["benchmark"]
    log:        SUS["vcf_to_dosage"]["log"]
    shell:  """
            set -euo pipefail
            exec 2> {log}

            # Header (CHROM POS REF ALT + sample IDs), then dosages with 'chr' removed
            (
              printf 'CHROM\tPOS\tREF\tALT'
              bcftools query -l {input} | awk '{{printf "\t%s", $0}}'
              printf '\n'
              bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%DS]\n' {input} | sed 's/^chr//'
            ) | bgzip > {output.dosage}
            tabix -s1 -b2 -e2 -S1 {output.dosage}
            """

rule prep_susie_input:
    input:  exp_bed  = susie_exp_bed,
            covar    = susie_covar
    output: exp_bed  = SUS["prep_susie_input"]["out_exp"],
            covar    = SUS["prep_susie_input"]["out_covar"],
            samp_lst = SUS["prep_susie_input"]["out_samp_lst"]
    message:   "Prepare expression, covariate and sample files for {wildcards.cell_type} for SuSiE"
    benchmark: SUS["prep_susie_input"]["benchmark"]
    log:       SUS["prep_susie_input"]["log"]
    script: SUS["prep_susie_input"]["script"]

rule run_susie:
    input:  exp_mat     = susie_ready("out_exp"),
            gene_meta   = rules.prep_susie_gene_meta.output,
            smpl_lst    = susie_ready("out_samp_lst"),
            eqt_to_test = susie_perm,
            covar       = susie_ready("out_covar"),
            geno_mat    = rules.vcf_to_dosage.output.dosage,
            geno_idx    = rules.vcf_to_dosage.output.idx
    output: cs_hp_out   = SUS["run_susie"]["cs_hp_out"],
            cs_out      = SUS["run_susie"]["cs_out"],
            snp_out     = SUS["run_susie"]["snp_out"]
    params: chunk       = lambda w: f"{w.batch_index} {config['susie_batches']}",
            cis_window  = config["window"],
            fdr         = config["eqtl_fdr"],
            script      = SUS["run_susie"]["script"]
    singularity: config["containers"]["susie"]
    resources:   time = "0:30:00" 
    message:     "Run SuSiE fine-mapping for {wildcards.cell_type}, batch {wildcards.batch_index}"
    benchmark:   SUS["run_susie"]["benchmark"]
    log:         SUS["run_susie"]["log"]
    shell:  """
            set -euo pipefail
            echo "Running run_susie for {wildcards.cell_type}, batch {wildcards.batch_index}" > {log}
            Rscript {params.script} \
              --expression_matrix {input.exp_mat} \
              --phenotype_meta {input.gene_meta} \
              --sample_meta {input.smpl_lst} \
              --phenotype_list {input.eqt_to_test} \
              --fdr {params.fdr} \
              --covariates {input.covar} \
              --genotype_matrix {input.geno_mat} \
              --chunk '{params.chunk}' \
              --cisdistance {params.cis_window} \
              --out_cred_hp {output.cs_hp_out} \
              --out_cred {output.cs_out} \
              --out_snp {output.snp_out} \
              >> {log} 2>&1
            echo "Completed run_susie for {wildcards.cell_type}, batch {wildcards.batch_index}" >> {log}
            """

rule merge_susie:
    input:      susie_batch_files
    output:     SUS["merge_susie"]["output"]
    envmodules: config["envmodules"]["htslib"]
    message:    "Merge SuSiE credible sets into a single file for {wildcards.cell_type}"
    benchmark:  SUS["merge_susie"]["benchmark"]
    log:        SUS["merge_susie"]["log"]
    shell:  """
            set -euo pipefail
            echo "Merging SuSiE cred.hp.txt for {wildcards.cell_type}" > {log}
            awk 'NR==1 || FNR>1{{print}}' {input} | bgzip -c > {output}
            echo "Completed merge of SuSiE cred.hp.txt for {wildcards.cell_type}" >> {log}
            """

rule sort_susie:
    input:      rules.merge_susie.output
    output:     SUS["sort_susie"]["output"]
    envmodules: config["envmodules"]["htslib"]
    message:    "Sort SuSiE credible sets by chromosome and position for {wildcards.cell_type}"
    benchmark:  SUS["sort_susie"]["benchmark"]
    log:        SUS["sort_susie"]["log"]
    shell:  """
            set -euo pipefail
            echo "Sorting SuSiE cred.hp.txt for {wildcards.cell_type}" > {log}
            gunzip -c {input} | (
              IFS= read -r header
              printf '%s\n' "$header"
              LC_ALL=C sort -t$'\t' -k3,3V -k4,4n
            ) | bgzip > {output}
            echo "Completed sorting SuSiE cred.hp.txt for {wildcards.cell_type}" >> {log}
            """

rule susie_report:
    # Note diff paths for output and out_file; Rmarkdown needs outfile to be relative to Rmd file
    input:  susie_files     = expand(rules.sort_susie.output, cell_type = config["cell_types"]),
            gene_meta_files = expand(rules.prep_susie_gene_meta.output, cell_type = config["cell_types"]),
            gene_lookup     = config["gene_lookup"],
            rmd_script      = SUS["susie_report"]["script"]
    output: SUS["susie_report"]["html"]
    params: cell_types    = ",".join(config["cell_types"]),
            in_dir        = SUS["susie_report"]["in_dir"],
            gene_meta_dir = SUS["susie_report"]["gene_meta_dir"],
            gene_lookup   = lambda wc, input: "../" + input.gene_lookup,
            bmark_dir     = SUS["susie_report"]["bmark_dir"],
            cis_window    = config["window"],
            n_batches     = config["susie_batches"],
            eqtl_fdr      = config["eqtl_fdr"],
            output_file   = SUS["susie_report"]["output_file"]
    singularity: config["containers"]["r_eqtl"]
    message:     "Generate SuSiE report"
    benchmark:   SUS["susie_report"]["benchmark"]
    log:         SUS["susie_report"]["log"]
    shell:  """
            Rscript -e "rmarkdown::render('{input.rmd_script}', \
                output_file = '{params.output_file}', \
                params = list(cell_types = '{params.cell_types}', \
                              in_dir = '{params.in_dir}', \
                              gene_meta_dir = '{params.gene_meta_dir}', \
                              gene_lookup = '{params.gene_lookup}', \
                              bmark_dir = '{params.bmark_dir}', \
                              cis_window = {params.cis_window}, \
                              n_batches = {params.n_batches}, \
                              eqtl_fdr = {params.eqtl_fdr}))" > {log} 2>&1
            """


##  Final outputs, collected by rule all in the Snakefile  ---------------------------------
TARGETS = globals().setdefault("TARGETS", {})
TARGETS["10susie"] = [SUS["susie_report"]["html"]]
