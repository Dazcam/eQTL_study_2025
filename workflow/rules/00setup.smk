import os
import re

localrules: create_parse_json, get_container, build_env, get_liftover, get_ldsc,
            get_fusion, get_python_convert, get_genotypeqc2hrc, get_smr_binary, get_gemma,
            get_refs, get_dbsnp_ref, get_hg38_refs, get_hg19_refs, get_gwas_sumstats,
            get_mitocarta, get_jang_singlebrain, get_obrien_supp, get_obrien_eqtl, get_obrien_eqtl_gene,
            get_ziffra,
            get_li_2023


##  Settings  ------------------------------------------------------------------------------
SET    = config["setup"]
PLATES = list(config["fastq"].keys())
ENVS   = list(SET["build_env"]["envs"].keys())
CONTAINERS = list(SET["get_container"]["images"].keys())


##  Functions  -----------------------------------------------------------------------------
def ref_dir(build):
    """Top-level LDSC reference directory for a build (parent of baseline_v1.2/)."""
    return os.path.dirname(os.path.dirname(SET[f"get_{build}_refs"]["baseline"]))

def env_check(wildcards):
    """Command that checks a built env works; tool paths filled from the tools block."""
    return SET["build_env"]["check"][wildcards.env].format(**config["tools"])

def env_channel_priority(wildcards):
    """Channel priority to build an env with, or an empty string for the conda default."""
    return SET["build_env"]["channel_priority"].get(wildcards.env, "")

def env_pip_dir(wildcards):
    """Local package installed into the env after it is built, or an empty string."""
    return SET["build_env"]["pip_local"].get(wildcards.env, {}).get("dir", "")

def env_pip_md5(wildcards):
    """md5sum checks for the local package files, or a no-op."""
    local = SET["build_env"]["pip_local"].get(wildcards.env)
    if not local:
        return "true"
    return " && ".join(f'echo "{md5}  {local["dir"]}/{f}" | md5sum -c -' for f, md5 in local["md5"].items())


##  Rules: sample sheets  ------------------------------------------------------------------

rule create_parse_json:
    output:  SET["create_parse_json"]["output"]
    params:  dirs = lambda wildcards: config["fastq"][wildcards.plate],
             script = SET["create_parse_json"]["script"]
    message: "Create json to map fastq files to sample IDs for Parse alignment"
    benchmark: SET["create_parse_json"]["benchmark"]
    log:     SET["create_parse_json"]["log"]
    shell:
             """
             exec > {log} 2>&1
             python3 {params.script} \
             --plate {wildcards.plate} \
             --fastq_dirs {params.dirs}
             """

##  Rules: software environments  ----------------------------------------------------------

rule get_container:
    # Pulls a container if missing, retrying failed downloads, then checks its md5
    output:  SET["get_container"]["output"]
    params:  uri = lambda wildcards: SET["get_container"]["images"][wildcards.container]["uri"],
             md5 = lambda wildcards: SET["get_container"]["images"][wildcards.container]["md5"],
             sif = lambda wildcards: config["containers"][wildcards.container],
             attempts = SET["get_container"]["attempts"]
    wildcard_constraints: container = "|".join(re.escape(c) for c in CONTAINERS)
    resources: net = 1
    message: "Pull container {wildcards.container}"
    benchmark: SET["get_container"]["benchmark"]
    log:     SET["get_container"]["log"]
    shell:
             """
             exec > {log} 2>&1
             if [ ! -s {params.sif} ]; then
                 mkdir -p $(dirname {params.sif})
                 ok=0
                 for attempt in $(seq 1 {params.attempts}); do
                     rm -f {params.sif}
                     if apptainer pull --disable-cache {params.sif} {params.uri}; then
                         ok=1
                         break
                     fi
                     echo "Pull attempt $attempt of {params.attempts} failed"
                 done
                 if [ $ok = 0 ]; then
                     echo "ERROR: could not pull {params.uri}"
                     exit 1
                 fi
             fi
             echo "{params.md5}  {params.sif}" | md5sum -c -
             touch {output}
             """

rule build_env:
    # Builds a named conda env from its spec if missing; an existing env is only checked, never rebuilt
    output:  SET["build_env"]["output"]
    params:  yml = lambda wildcards: SET["build_env"]["envs"][wildcards.env],
             check = env_check,
             priority = env_channel_priority,
             pip_dir = env_pip_dir,
             pip_md5 = env_pip_md5
    wildcard_constraints: env = "|".join(re.escape(e) for e in ENVS)
    envmodules: config["envmodules"]["miniforge"]
    resources: net = 1
    message: "Build conda env {wildcards.env}"
    benchmark: SET["build_env"]["benchmark"]
    log:     SET["build_env"]["log"]
    shell:
             """
             exec > {log} 2>&1
             if conda env list | cut -d" " -f1 | grep -x "{wildcards.env}" > /dev/null; then
                 echo "{wildcards.env} already exists: checking it, not rebuilding"
             else
                 if [ -n "{params.pip_dir}" ]; then
                     if [ ! -d "{params.pip_dir}" ]; then
                         echo "ERROR: {params.pip_dir} is missing. Download the package from the"
                         echo "Parse Biosciences customer portal, unpack it there and rerun."
                         exit 1
                     fi
                     {params.pip_md5}
                 fi
                 tmp=$(mktemp --suffix=.yml)
                 grep -v "^prefix:" {params.yml} > $tmp
                 if [ -n "{params.priority}" ]; then
                     export CONDA_CHANNEL_PRIORITY={params.priority}
                 fi
                 conda env create -n {wildcards.env} -f $tmp
                 rm -f $tmp
                 if [ -n "{params.pip_dir}" ]; then
                     conda run -n {wildcards.env} pip install --no-deps {params.pip_dir}
                 fi
             fi
             conda run --no-capture-output -n {wildcards.env} {params.check}
             conda list -n {wildcards.env}
             touch {output}
             """

##  Rules: tools  --------------------------------------------------------------------------

rule get_liftover:
    output:  SET["get_liftover"]["output"]
    params:  outdir = SET["get_liftover"]["outdir"],
             chain = SET["get_liftover"]["chain"],
             chain_md5 = SET["get_liftover"]["chain_md5"]
    resources: net = 1
    message: "Download liftOver and the hg19 to hg38 chain file"
    benchmark: SET["get_liftover"]["benchmark"]
    log:     SET["get_liftover"]["log"]
    shell:
             """
             exec > {log} 2>&1
             wget -nc -P {params.outdir} http://hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64/liftOver
             wget -nc -P {params.outdir} http://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz
             chmod +x {params.outdir}/liftOver
             md5sum {params.outdir}/liftOver
             echo "{params.chain_md5}  {params.chain}" | md5sum -c -
             touch {output}
             """

rule get_ldsc:
    # Clones ldsc at the pinned commit; an existing clone is checked out at that commit
    output:  SET["get_ldsc"]["output"]
    params:  repo = SET["get_ldsc"]["repo"],
             commit = SET["get_ldsc"]["commit"],
             dir = SET["get_ldsc"]["dir"]
    resources: net = 1
    message: "Clone ldsc"
    benchmark: SET["get_ldsc"]["benchmark"]
    log:     SET["get_ldsc"]["log"]
    shell:
             """
             exec > {log} 2>&1
             if [ ! -d {params.dir}/.git ]; then
                 git clone {params.repo} {params.dir}
             fi
             git -C {params.dir} checkout {params.commit}
             git -C {params.dir} log -1 --format="%H %ad %s"
             touch {output}
             """

rule get_fusion:
    # Clones FUSION at the pinned commit; an existing clone is checked out at that commit
    output:  SET["get_fusion"]["output"]
    params:  repo = SET["get_fusion"]["repo"],
             commit = SET["get_fusion"]["commit"],
             dir = SET["get_fusion"]["dir"]
    resources: net = 1
    message: "Clone FUSION"
    benchmark: SET["get_fusion"]["benchmark"]
    log:     SET["get_fusion"]["log"]
    shell:
             """
             exec > {log} 2>&1
             if [ ! -d {params.dir}/.git ]; then
                 if [ -n "$(ls -A {params.dir} 2>/dev/null)" ]; then
                     echo "ERROR: {params.dir} exists but is not a git clone; move it aside and rerun"
                     exit 1
                 fi
                 git clone {params.repo} {params.dir}
             fi
             git -C {params.dir} checkout {params.commit}
             git -C {params.dir} log -1 --format="%H %ad %s"
             touch {output}
             """

rule get_python_convert:
    # Clones python_convert at the pinned commit; an existing clone is checked out at that commit
    output:  SET["get_python_convert"]["output"]
    params:  repo = SET["get_python_convert"]["repo"],
             commit = SET["get_python_convert"]["commit"],
             dir = SET["get_python_convert"]["dir"]
    resources: net = 1
    message: "Clone python_convert"
    benchmark: SET["get_python_convert"]["benchmark"]
    log:     SET["get_python_convert"]["log"]
    shell:
             """
             exec > {log} 2>&1
             if [ ! -d {params.dir}/.git ]; then
                 git clone {params.repo} {params.dir}
             fi
             git -C {params.dir} checkout {params.commit}
             git -C {params.dir} log -1 --format="%H %ad %s"
             touch {output}
             """

rule get_genotypeqc2hrc:
    # Clones GenotypeQCtoHRC into the 03 work folder at the pinned commit; an existing copy is only checked
    output:  SET["get_genotypeqc2hrc"]["output"]
    params:  repo = SET["get_genotypeqc2hrc"]["repo"],
             commit = SET["get_genotypeqc2hrc"]["commit"],
             dir = config["geno_pre_impute"]["genotype-qc2hrc"]["workdir"]
    resources: net = 1
    message: "Clone GenotypeQCtoHRC"
    benchmark: SET["get_genotypeqc2hrc"]["benchmark"]
    log:     SET["get_genotypeqc2hrc"]["log"]
    shell:
             """
             exec > {log} 2>&1
             if [ ! -d {params.dir} ]; then
                 git clone {params.repo} {params.dir}
                 git -C {params.dir} checkout {params.commit}
             fi
             head=$(git -C {params.dir} rev-parse HEAD)
             if [ "$head" != "{params.commit}" ]; then
                 echo "ERROR: {params.dir} is at $head, not the pinned {params.commit}"
                 exit 1
             fi
             git -C {params.dir} log -1 --format="%H %ad %s"
             touch {output}
             """

rule get_smr_binary:
    # The 1.4.0 zip contains the binary used, which reports its version as 1.3.2
    output:  SET["get_smr_binary"]["output"]
    params:  url = SET["get_smr_binary"]["url"],
             member = SET["get_smr_binary"]["member"],
             md5 = SET["get_smr_binary"]["md5"],
             smr = config["tools"]["smr"]
    resources: net = 1
    message: "Download the smr binary file"
    benchmark: SET["get_smr_binary"]["benchmark"]
    log:     SET["get_smr_binary"]["log"]
    shell:
             """
             exec > {log} 2>&1
             if [ ! -s {params.smr} ]; then
                 tmp=$(mktemp -d)
                 wget -q -O $tmp/smr.zip "{params.url}"
                 unzip -q -o $tmp/smr.zip "{params.member}" -d $tmp
                 mkdir -p $(dirname {params.smr})
                 mv $tmp/{params.member} {params.smr}
                 rm -rf $tmp
             fi
             chmod +x {params.smr}
             echo "{params.md5}  {params.smr}" | md5sum -c -
             touch {output}
             """

rule get_gemma:
    output:  SET["get_gemma"]["output"]
    params:  url = SET["get_gemma"]["url"],
             md5 = SET["get_gemma"]["md5"],
             gemma = config["tools"]["gemma"]
    resources: net = 1
    message: "Download gemma binary for FUSION"
    benchmark: SET["get_gemma"]["benchmark"]
    log:     SET["get_gemma"]["log"]
    shell:
             """
             exec > {log} 2>&1
             if [ ! -s {params.gemma} ]; then
                 mkdir -p $(dirname {params.gemma})
                 wget -q -O {params.gemma}.gz "{params.url}"
                 gunzip -f {params.gemma}.gz
             fi
             chmod +x {params.gemma}
             echo "{params.md5}  {params.gemma}" | md5sum -c -
             touch {output}
             """

##  Rules: references  ---------------------------------------------------------------------

rule get_refs:
    output:  fa = SET["get_refs"]["fa_out"],
             gtf = SET["get_refs"]["gtf_out"]
    params:  outdir = SET["get_refs"]["outdir"],
             fa_link = SET["get_refs"]["fa_link"],
             gtf_link = SET["get_refs"]["gtf_link"],
             fa_md5 = SET["get_refs"]["fa_md5"],
             gtf_md5 = SET["get_refs"]["gtf_md5"]
    resources: net = 1
    message: "Downloading genome reference files"
    benchmark: SET["get_refs"]["benchmark"]
    log:     SET["get_refs"]["log"]
    shell:
             r"""
             exec > {log} 2>&1
             wget {params.fa_link} -P {params.outdir}
             wget {params.gtf_link} -P {params.outdir}
             echo "{params.fa_md5}  {output.fa}" | md5sum -c -
             echo "{params.gtf_md5}  {output.gtf}" | md5sum -c -
             """

rule get_dbsnp_ref:
    output:  SET["get_dbsnp_ref"]["output"]
    params:  web_link = SET["get_dbsnp_ref"]["web_link"],
             md5 = SET["get_dbsnp_ref"]["md5"],
             tbi_md5 = SET["get_dbsnp_ref"]["tbi_md5"]
    resources: net = 1
    message: "Download dbSNP reference"
    benchmark: SET["get_dbsnp_ref"]["benchmark"]
    log:     SET["get_dbsnp_ref"]["log"]
    shell:
             """
             exec > {log} 2>&1
             wget {params.web_link} -O {output}
             wget {params.web_link}.tbi -O {output}.tbi
             echo "{params.md5}  {output}" | md5sum -c -
             echo "{params.tbi_md5}  {output}.tbi" | md5sum -c -
             """

rule get_mitocarta:
    output:  SET["get_mitocarta"]["output"]
    params:  web_link = SET["get_mitocarta"]["web_link"],
             md5 = SET["get_mitocarta"]["md5"]
    resources: net = 1
    message: "Download the MitoCarta 3.0 human gene list"
    benchmark: SET["get_mitocarta"]["benchmark"]
    log:     SET["get_mitocarta"]["log"]
    shell:
             """
             exec > {log} 2>&1
             wget -O {output} {params.web_link}
             echo "{params.md5}  {output}" | md5sum -c -
             """

rule get_hg38_refs:
    output:  baseline = expand(SET["get_hg38_refs"]["baseline"], chr=range(1, 23)),
             weights = expand(SET["get_hg38_refs"]["weights"], chr=range(1, 23)),
             frq = expand(SET["get_hg38_refs"]["frq"], chr=range(1, 23)),
             bim = expand(SET["get_hg38_refs"]["bim"], chr=range(1, 23)),
             bed = expand(SET["get_hg38_refs"]["bed"], chr=range(1, 23)),
             fam = expand(SET["get_hg38_refs"]["fam"], chr=range(1, 23)),
             snps = SET["get_hg38_refs"]["snps"]
    params:  out_dir = ref_dir("hg38"),
             script  = SET["get_hg38_refs"]["script"]
    resources: net = 1
    message: "Download the hg38 LDSC reference files"
    benchmark: SET["get_hg38_refs"]["benchmark"]
    log:     SET["get_hg38_refs"]["log"]
    shell:   "{params.script} {params.out_dir} > {log} 2>&1"

rule get_hg19_refs:
    output:  baseline = expand(SET["get_hg19_refs"]["baseline"], chr=range(1, 23)),
             weights = expand(SET["get_hg19_refs"]["weights"], chr=range(1, 23)),
             frq = expand(SET["get_hg19_refs"]["frq"], chr=range(1, 23)),
             bim = expand(SET["get_hg19_refs"]["bim"], chr=range(1, 23)),
             snps = SET["get_hg19_refs"]["snps"]
    params:  out_dir = ref_dir("hg19"),
             script  = SET["get_hg19_refs"]["script"]
    resources: net = 1
    message: "Download the hg19 LDSC reference files"
    benchmark: SET["get_hg19_refs"]["benchmark"]
    log:     SET["get_hg19_refs"]["log"]
    shell:   "{params.script} {params.out_dir} > {log} 2>&1"

rule make_hm3_snplist:
    # HapMap3 no-MHC SNPs in the hg38 weights, with A1 and A2 from the hg38 bim files
    input:   bim = expand(SET["get_hg38_refs"]["bim"], chr=range(1, 23)),
             weights = expand(SET["get_hg38_refs"]["weights"], chr=range(1, 23))
    output:  SET["make_hm3_snplist"]["output"]
    message: "Make the HapMap3 no-MHC SNP list for munge_sumstats"
    benchmark: SET["make_hm3_snplist"]["benchmark"]
    log:     SET["make_hm3_snplist"]["log"]
    shell:
             """
             exec 2> {log}
             cat {input.bim} | awk 'BEGIN {{OFS="\t"; print "SNP", "A1", "A2"}} {{print $2, $5, $6}}' > {output}.bim_tmp
             first=1
             for f in {input.weights}; do
                 if [ $first = 1 ]; then zcat $f; first=0; else zcat $f | tail -n +2; fi
             done > {output}.weights_tmp
             awk 'NR==FNR {{snp[$2]; next}} $1 in snp' {output}.weights_tmp {output}.bim_tmp > {output}
             rm {output}.bim_tmp {output}.weights_tmp
             """

##  Rules: GWAS  ---------------------------------------------------------------------------

rule get_gwas_sumstats:
    output:  SET["get_gwas_sumstats"]["output"]
    wildcard_constraints: gwas = "|".join(config["gwas"])
    params:  url        = lambda w: config["gwas"][w.gwas]["url"],
             file       = lambda w: config["gwas"][w.gwas]["file"],
             md5        = lambda w: config["gwas"][w.gwas]["md5"],
             dir        = SET["get_gwas_sumstats"]["dir"],
             token_file = SET["get_gwas_sumstats"]["figshare_token"]
    resources: net = 1
    message: "Download {wildcards.gwas} GWAS summary statistics from figshare"
    benchmark: SET["get_gwas_sumstats"]["benchmark"]
    log:     SET["get_gwas_sumstats"]["log"]
    shell:
             """
             exec > {log} 2>&1
             if [ ! -s {params.token_file} ]; then
                 echo "ERROR: figshare token file {params.token_file} missing or empty"
                 exit 1
             fi
             mkdir -p {params.dir}
             curl -fsSL -H "Authorization: token $(cat {params.token_file})" \
                  -o {params.dir}/{params.file} "{params.url}"
             ls -lh {params.dir}/{params.file}
             md5sum {params.dir}/{params.file}
             echo "{params.md5}  {params.dir}/{params.file}" | md5sum -c -
             touch {output}
             """

##  Rules: public datasets  ----------------------------------------------------------------

rule get_jang_singlebrain:
    output:  SET["get_jang_singlebrain"]["output"]
    params:  outdir = SET["get_jang_singlebrain"]["outdir"],
             record = SET["get_jang_singlebrain"]["record"]
    conda:   conda_env(config["scanpy"]["env"])
    resources: net = 1
    message: "Downloading Jang et al. SingleBrain eQTL summary statistics from Zenodo"
    benchmark: SET["get_jang_singlebrain"]["benchmark"]
    log:     SET["get_jang_singlebrain"]["log"]
    shell:
             """
             exec > {log} 2>&1
             mkdir -p {params.outdir}
             zenodo_get {params.record} -o {params.outdir}
             touch {output}
             """

rule get_obrien_supp:
    output:  SET["get_obrien_supp"]["output"]
    params:  web_link = SET["get_obrien_supp"]["web_link"],
             md5 = SET["get_obrien_supp"]["md5"]
    resources: net = 1
    message: "Download bulk eQTL supp tables for from O'Brien 2018, PMID:30419947"
    benchmark: SET["get_obrien_supp"]["benchmark"]
    log:     SET["get_obrien_supp"]["log"]
    shell:
             """
             exec > {log} 2>&1
             wget -O {output} {params.web_link}
             echo "{params.md5}  {output}" | md5sum -c -
             """

rule get_obrien_eqtl:
    output:  SET["get_obrien_eqtl"]["output"]
    params:  url = SET["get_obrien_eqtl"]["url"],
             md5 = SET["get_obrien_eqtl"]["md5"],
             token_file = SET["get_obrien_eqtl"]["figshare_token"]
    resources: net = 1
    message: "Download O'Brien 2018 transcript-level bulk eQTL from figshare, PMID:30419947"
    benchmark: SET["get_obrien_eqtl"]["benchmark"]
    log:     SET["get_obrien_eqtl"]["log"]
    shell:
             """
             exec > {log} 2>&1
             if [ ! -s {params.token_file} ]; then
                 echo "ERROR: figshare token file {params.token_file} missing or empty"
                 exit 1
             fi
             curl -fsSL -H "Authorization: token $(cat {params.token_file})" -o {output} "{params.url}"
             ls -lh {output}
             echo "{params.md5}  {output}" | md5sum -c -
             """

rule get_obrien_eqtl_gene:
    output:  SET["get_obrien_eqtl_gene"]["output"]
    params:  url = SET["get_obrien_eqtl_gene"]["url"],
             md5 = SET["get_obrien_eqtl_gene"]["md5"],
             token_file = SET["get_obrien_eqtl_gene"]["figshare_token"]
    resources: net = 1
    message: "Download O'Brien 2018 gene-level bulk eQTL (all tests) from figshare, PMID:30419947"
    benchmark: SET["get_obrien_eqtl_gene"]["benchmark"]
    log:     SET["get_obrien_eqtl_gene"]["log"]
    shell:
             """
             exec > {log} 2>&1
             if [ ! -s {params.token_file} ]; then
                 echo "ERROR: figshare token file {params.token_file} missing or empty"
                 exit 1
             fi
             curl -fsSL -H "Authorization: token $(cat {params.token_file})" -o {output} "{params.url}"
             ls -lh {output}
             echo "{params.md5}  {output}" | md5sum -c -
             """

rule get_ziffra:
    output:  SET["get_ziffra"]["output"]
    params:  web_link = SET["get_ziffra"]["web_link"],
             md5 = SET["get_ziffra"]["md5"]
    resources: net = 1
    message: "Download snATAC-seq peaks file from Ziffra 2021, PMID:34616060"
    benchmark: SET["get_ziffra"]["benchmark"]
    log:     SET["get_ziffra"]["log"]
    shell:
             """
             exec > {log} 2>&1
             wget -O {output} {params.web_link}
             echo "{params.md5}  {output}" | md5sum -c -
             """

rule get_li_2023:
    # science.org blocks scripted downloads, so the tables are downloaded by hand; this rule checks them
    output:  SET["get_li_2023"]["output"]
    params:  url = SET["get_li_2023"]["url"],
             dir = SET["get_li_2023"]["dir"],
             s6 = SET["get_li_2023"]["s6"],
             s6_md5 = SET["get_li_2023"]["s6_md5"],
             s7 = SET["get_li_2023"]["s7"],
             s7_md5 = SET["get_li_2023"]["s7_md5"]
    message: "Check the hand-downloaded Li et al. 2023 cCRE tables S6 and S7"
    benchmark: SET["get_li_2023"]["benchmark"]
    log:     SET["get_li_2023"]["log"]
    shell:
             """
             exec > {log} 2>&1
             if [ ! -s {params.s6} ] || [ ! -s {params.s7} ]; then
                 echo "ERROR: Li et al. 2023 tables missing. Download {params.url} in a browser,"
                 echo "extract Tables S6 and S7 into {params.dir} as"
                 echo "  {params.s6}"
                 echo "  {params.s7}"
                 echo "and rerun this rule."
                 exit 1
             fi
             echo "{params.s6_md5}  {params.s6}" | md5sum -c -
             echo "{params.s7_md5}  {params.s7}" | md5sum -c -
             touch {output}
             """


##  Final outputs, collected by rule all in the Snakefile  ---------------------------------
TARGETS = globals().setdefault("TARGETS", {})
TARGETS["00setup"] = [expand(rules.create_parse_json.output, plate = PLATES),
                      expand(rules.get_container.output, container = CONTAINERS),
                      expand(rules.build_env.output, env = ENVS),
                      rules.get_liftover.output,
                      rules.get_ldsc.output,
                      rules.get_fusion.output,
                      rules.get_python_convert.output,
                      rules.get_genotypeqc2hrc.output,
                      rules.get_smr_binary.output,
                      rules.get_gemma.output,
                      rules.get_refs.output,
                      rules.get_dbsnp_ref.output,
                      rules.get_mitocarta.output,
                      rules.get_hg38_refs.output,
                      rules.get_hg19_refs.output,
                      rules.make_hm3_snplist.output,
                      expand(rules.get_gwas_sumstats.output, gwas = config["gwas"]),
                      rules.get_jang_singlebrain.output,
                      rules.get_obrien_supp.output,
                      rules.get_obrien_eqtl.output,
                      rules.get_obrien_eqtl_gene.output,
                      rules.get_ziffra.output,
                      rules.get_li_2023.output]
