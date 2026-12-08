import os


##  Settings  ------------------------------------------------------------------------------
SMR = config["smr"]


##  Functions  -----------------------------------------------------------------------------
def smr_query(w):
    """create_query output at the cell type's exp_pc_map value."""
    return SMR["create_query"]["query"].format(cell_type=w.cell_type,
                                                exp_pc=config["exp_pc_map"][w.cell_type])


##  Rules  ---------------------------------------------------------------------------------

rule calc_geno_freq:
    # ALT allele frequency (hard calls) in the final 134 donors, for the strand-ambiguous
    # SNP check in SMR, TWAS weights and cTWAS. First needed here; move to 05 tensorQTL
    # if the project is rerun from 02
    input:  vcf = config["geno_post_impute"]["exclude_SNPs"]["output"],
            samples = config["final_samples"]
    output: SMR["calc_geno_freq"]["afreq"]
    params: prefix = SMR["calc_geno_freq"]["prefix"]
    envmodules: config["envmodules"]["plink"]
    message: "ALT allele frequencies in the final samples"
    benchmark: SMR["calc_geno_freq"]["benchmark"]
    log:    SMR["calc_geno_freq"]["log"]
    shell:  """
            plink2 --vcf {input.vcf} --keep {input.samples} --autosome \
                   --freq --out {params.prefix} > {log} 2>&1
            """

rule cat_refs:
    input:  frq = expand(config["setup"]["get_hg38_refs"]["frq"], chr = range(1, 23)),
            bed = expand(config["setup"]["get_hg38_refs"]["bed"], chr = range(1, 23)),
            bim = expand(config["setup"]["get_hg38_refs"]["bim"], chr = range(1, 23)),
            fam = expand(config["setup"]["get_hg38_refs"]["fam"], chr = range(1, 23))
    output: frq = SMR["cat_refs"]["cat_frq"],
            bed = SMR["cat_refs"]["cat_bed"],
            bim = SMR["cat_refs"]["cat_bim"],
            fam = SMR["cat_refs"]["cat_fam"]
    params: prefix = strip_suffix(SMR["cat_refs"]["cat_bed"], ".bed")
    envmodules: config["envmodules"]["plink1"]
    resources: mem_mb = 20000, time = "02:00:00"
    message: "Merge the per-chromosome hg38 1000G EUR references into one PLINK set"
    benchmark: SMR["cat_refs"]["benchmark"]
    log: SMR["cat_refs"]["log"]
    shell:
        """
        set -euo pipefail
        exec > {log} 2>&1

        head -n 1 {input.frq[0]} > {output.frq}
        for file in {input.frq}; do
            tail -n +2 $file >> {output.frq}
        done

        rm -f {params.prefix}.merge_list.txt
        for bed in {input.bed}; do
            echo ${{bed%.bed}} >> {params.prefix}.merge_list.txt
        done
        plink --merge-list {params.prefix}.merge_list.txt --keep-allele-order \
          --make-bed --out {params.prefix}

        # plink sorts variants by position, and the per-chromosome files are not all in
        # position order, so both checks compare sorted contents
        SORT="sort -S 2G -T $(dirname {output.bed})"
        echo "Check: merged .bim has the same variants as the per-chromosome .bim files (chr, SNP, bp, alleles)"
        cmp <(cat {input.bim} | awk '{{print $1, $2, $4, $5, $6}}' | LC_ALL=C $SORT) \
            <(awk '{{print $1, $2, $4, $5, $6}}' {output.bim} | LC_ALL=C $SORT)

        echo "Check: allele frequencies of the merged set match the per-chromosome sets"
        plink --bfile {params.prefix} --keep-allele-order --freq --out {params.prefix}.check
        for bed in {input.bed}; do
            plink --bfile ${{bed%.bed}} --keep-allele-order --freq \
              --out {params.prefix}.check_$(basename ${{bed%.bed}})
        done
        cmp <(awk 'NR > 1 {{print $1, $2, $3, $4, $5, $6}}' {params.prefix}.check.frq | LC_ALL=C $SORT) \
            <(for bed in {input.bed}; do
                awk 'NR > 1 {{print $1, $2, $3, $4, $5, $6}}' \
                  {params.prefix}.check_$(basename ${{bed%.bed}}).frq
              done | LC_ALL=C $SORT)
        rm {params.prefix}.merge_list.txt {params.prefix}.check* {params.prefix}.nosex
        echo "Done."
        """

rule create_query:
    input:  eqtl = lambda w: nom_file(w.cell_type, exp_pc=w.exp_pc),
            pvar = config["tensorQTL"]["convert_genotypes"]["pvar"],
            genes = config["susie"]["prep_susie_gene_meta"]["output"],
            frq = rules.cat_refs.output.frq,
            afreq = rules.calc_geno_freq.output,
            gene_lookup = config["gene_lookup"]
    output: query = SMR["create_query"]["query"],
            gene_lst = SMR["create_query"]["gene_lst"]
    params: remove_mhc = SMR["create_query"]["remove_mhc"],
            ambig_maf_max = config["ambig_maf_max"],
            max_frq_diff = config["max_frq_diff"],
            mhc_chr = config["mhc_region"]["chr"],
            mhc_start = config["mhc_region"]["start"],
            mhc_end = config["mhc_region"]["end"]
    singularity: config["containers"]["r_eqtl"]
    resources: mem_mb = 60000
    message: "Create query file for SMR"
    benchmark: SMR["create_query"]["benchmark"]
    log: SMR["create_query"]["log"]
    script: SMR["create_query"]["script"]

rule create_besd:
    input:  query = smr_query
    output: SMR["create_besd"]["besd"]
    params: smr = config["tools"]["smr"],
            prefix = SMR["create_besd"]["prefix"],
            n_samples = config["smr_n_samples"]
    resources: mem_mb = 20000
    message: "Create besd file for SMR"
    benchmark: SMR["create_besd"]["benchmark"]
    log: SMR["create_besd"]["log"]
    shell:
        """
        {params.smr} --qfile {input.query} --add-n {params.n_samples} --make-besd --out {params.prefix} > {log} 2>&1
        """

rule format_gwas:
    input:  gwas = config["prep_gwas"]["add_hg38_coords_to_gwas"]["output"],
            frq  = rules.cat_refs.output.frq
    output: SMR["format_gwas"]["ma"]
    params: ambig_maf_max = config["ambig_maf_max"],
            max_frq_diff = config["max_frq_diff"]
    resources: mem_mb = 20000
    singularity: config["containers"]["r_eqtl"]
    message: "Prep GWAS into .ma format for SMR"
    benchmark: SMR["format_gwas"]["benchmark"]
    log: SMR["format_gwas"]["log"]
    script: SMR["format_gwas"]["script"]

rule smr:
    input:  gwas = rules.format_gwas.output,
            besd = rules.create_besd.output,
            ref_bed = rules.cat_refs.output.bed,
            ref_bim = rules.cat_refs.output.bim,
            ref_fam = rules.cat_refs.output.fam
    output: SMR["smr"]["smr"]
    params: smr = config["tools"]["smr"],
            geno_prefix = SMR["smr"]["geno_prefix"],
            besd_prefix = SMR["create_besd"]["prefix"],
            out_prefix = SMR["smr"]["smr_prefix"],
            peqtl_smr = config["peqtl_smr"]
    resources: mem_mb = 20000
    message: "Run SMR"
    benchmark: SMR["smr"]["benchmark"]
    log:    SMR["smr"]["log"]
    shell:  """
            {params.smr} --bfile {params.geno_prefix} \
                --gwas-summary {input.gwas} \
                --beqtl-summary {params.besd_prefix} \
                --out {params.out_prefix} \
                --peqtl-smr {params.peqtl_smr} > {log} 2>&1
            """

rule smr_report:
    input:  smr_files = expand(rules.smr.output, cell_type = config["cell_types"], gwas = config["gwas"]),
            gene_lookup = config["gene_lookup"],
            rmd_script = SMR["smr_report"]["script"]
    output: SMR["smr_report"]["html"]
    params: cell_types = ",".join(config["cell_types"]),
            gwas = ",".join(config["gwas"]),
            in_dir = SMR["smr_report"]["in_dir"],
            log_dir = SMR["smr_report"]["log_dir"],
            bmark_dir = SMR["smr_report"]["bmark_dir"],
            p_smr = config["p_smr"],
            p_heidi = config["p_heidi"],
            peqtl_smr = config["peqtl_smr"],
            smr_n_samples = config["smr_n_samples"]
    resources: mem_mb = 20000
    singularity: config["containers"]["r_eqtl"]
    message: "Generate SMR report"
    benchmark: SMR["smr_report"]["benchmark"]
    log: SMR["smr_report"]["log"]
    shell:
        """
        Rscript -e "wd <- getwd(); rmarkdown::render('{input.rmd_script}', \
            output_file = file.path(wd, '{output}'), \
            knit_root_dir = wd, \
            params = list(cell_types = '{params.cell_types}', \
                          gwas = '{params.gwas}', \
                          in_dir = '{params.in_dir}', \
                          log_dir = '{params.log_dir}', \
                          gene_lookup = '{input.gene_lookup}', \
                          bmark_dir = '{params.bmark_dir}', \
                          p_smr = '{params.p_smr}', \
                          p_heidi = '{params.p_heidi}', \
                          peqtl_smr = '{params.peqtl_smr}', \
                          smr_n_samples = '{params.smr_n_samples}'))" > {log} 2>&1
        """


##  Final outputs, collected by rule all in the Snakefile  ---------------------------------
TARGETS = globals().setdefault("TARGETS", {})
TARGETS["12smr"] = [SMR["smr_report"]["html"]]
