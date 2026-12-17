import os


##  Settings  ------------------------------------------------------------------------------
SCP = config["scanpy"]
SCP_PLATES = list(config["fastq"])  # all plates; config plate is the 01 run list
SCP_L2_TYPES = [ct for ct in config["cell_types"]
                if "-to-" not in ct and ct not in config["fetal_l1_types"]]
SCP_L2_POPS = [ct for ct in config["fetal_l1_types"]
               if any(t.startswith(ct + "-") for t in SCP_L2_TYPES)]
GENO_SAMPLES = config["geno_post_impute"]["get_sample_list"]["output"]


##  Rules  ---------------------------------------------------------------------------------

rule scanpy_qc:
    input:   plate = SCP["qc"]["input"],
             mito = config["setup"]["get_mitocarta"]["output"],
             nb = SCP["qc"]["script"]
    output:  html = SCP["qc"]["output"],
             h5ad = SCP["qc"]["h5ad"]
    conda:   conda_env(SCP["env"])
    resources: threads = 16, mem_mb = 160000, time = "3:00:00"
    params:  input_dir = lambda w: os.path.dirname(SCP["qc"]["input"].format(plate = w.plate)),
             nb_out = SCP["qc"]["nb_out"],
             html_out = SCP["qc"]["html_out"]
    benchmark: SCP["qc"]["benchmark"]
    message: "Running Scanpy QC in Jupyter notebook and producing HTML output"
    log:     SCP["qc"]["log"]
    shell:
        """
        papermill {input.nb} {params.nb_out} --log-output -p plate {wildcards.plate} -p input_dir {params.input_dir} -p mito_xls {input.mito} -p out_h5ad {output.h5ad} > {log} 2>&1 &&
        jupyter nbconvert --to html {params.nb_out} --output {params.html_out} >> {log} 2>&1
        """

rule scanpy_clustering:
    input:   qc = expand(SCP["qc"]["h5ad"], plate = SCP_PLATES),
             meta = SCP["clustering"]["meta_xlsx"],
             sexcheck = config["geno_pre_impute"]["genotype-qc2hrc"]["sexcheck"],
             nb = SCP["clustering"]["script"]
    output:  html = SCP["clustering"]["output"],
             h5ad = SCP["clustering"]["h5ad"],
             sex_csv = SCP["clustering"]["sex_csv"],
             metadata = SCP["metadata_per_sample"]
    conda:   conda_env(SCP["env"])
    resources: threads = 16, mem_mb = 380000, time = "12:00:00"
    params:  qc_h5ads = lambda w, input: ",".join(input.qc),
             nb_out = SCP["clustering"]["nb_out"],
             html_out = SCP["clustering"]["html_out"]
    benchmark: SCP["clustering"]["benchmark"]
    message: "Running Scanpy clustering in Jupyter notebook and producing HTML output"
    log:     SCP["clustering"]["log"]
    shell:
        """
        papermill {input.nb} {params.nb_out} --log-output -p qc_h5ads {params.qc_h5ads} -p meta_xlsx {input.meta:q} -p sexcheck {input.sexcheck} -p sex_csv {output.sex_csv} -p metadata_tsv {output.metadata} -p out_h5ad {output.h5ad} > {log} 2>&1 &&
        jupyter nbconvert --to html {params.nb_out} --output {params.html_out} >> {log} 2>&1
        """

rule scanpy_clustering2:
    input:   h5ad = SCP["clustering"]["h5ad"],
             nb = SCP["clustering2"]["script"]
    output:  html = SCP["clustering2"]["output"],
             h5ad = SCP["clustering2"]["h5ad"]
    conda:   conda_env(SCP["env"])
    resources: threads = 16, mem_mb = 380000, time = "12:00:00"
    params:  nb_out = SCP["clustering2"]["nb_out"],
             html_out = SCP["clustering2"]["html_out"]
    message: "Running Scanpy clustering 2 in Jupyter notebook and producing HTML output"
    benchmark: SCP["clustering2"]["benchmark"]
    log:     SCP["clustering2"]["log"]
    shell:
        """
        papermill {input.nb} {params.nb_out} --log-output -p in_h5ad {input.h5ad} -p out_h5ad {output.h5ad} > {log} 2>&1 &&
        jupyter nbconvert --to html {params.nb_out} --output {params.html_out} >> {log} 2>&1
        """

rule scanpy_clustering3:
    input:   h5ad = SCP["clustering2"]["h5ad"],
             nb = SCP["clustering3"]["script"]
    output:  html = SCP["clustering3"]["output"],
             h5ad = SCP["clusters_h5ad"]
    conda:   conda_env(SCP["env"])
    resources: threads = 16, mem_mb = 380000, time = "1-00:00:00"
    params:  nb_out = SCP["clustering3"]["nb_out"],
             html_out = SCP["clustering3"]["html_out"]
    message: "Running Scanpy clustering 3 in Jupyter notebook and producing HTML output"
    benchmark: SCP["clustering3"]["benchmark"]
    log:     SCP["clustering3"]["log"]
    shell:
        """
        papermill {input.nb} {params.nb_out} --log-output -p in_h5ad {input.h5ad} -p out_h5ad {output.h5ad} > {log} 2>&1 &&
        jupyter nbconvert --to html {params.nb_out} --output {params.html_out} >> {log} 2>&1
        """

rule scanpy_annotation:
    input:   h5ad = SCP["clusters_h5ad"],
             nb = SCP["annotation"]["script"]
    output:  html = SCP["annotation"]["output"],
             counts = SCP["l1_cell_counts"]
    conda:   conda_env(SCP["env"])
    resources: threads = 10, mem_mb = 200000, time = "1:00:00"
    params:  nb_out = SCP["annotation"]["nb_out"],
             html_out = SCP["annotation"]["html_out"]
    message: "Running Scanpy annotation in Jupyter notebook and producing HTML output"
    benchmark: SCP["annotation"]["benchmark"]
    log:     SCP["annotation"]["log"]
    shell:
        """
        papermill {input.nb} {params.nb_out} --log-output -p in_h5ad {input.h5ad} -p cell_counts {output.counts} > {log} 2>&1 &&
        jupyter nbconvert --to html {params.nb_out} --output {params.html_out} >> {log} 2>&1
        """

rule scanpy_pseudobulk:
    input:   h5ad = SCP["clusters_h5ad"],
             geno_samples = GENO_SAMPLES,
             nb = SCP["pseudobulk"]["script"]
    output:  html = SCP["pseudobulk"]["output"],
             csv = expand(SCP["pseudobulk_csv"], cell_type = config["fetal_l1_types"])
    conda:   conda_env(SCP["env"])
    resources: threads = 10, mem_mb = 100000, time = "12:00:00"
    params:  pseudobulk_dir = os.path.dirname(SCP["pseudobulk_csv"]),
             nb_out = SCP["pseudobulk"]["nb_out"],
             html_out = SCP["pseudobulk"]["html_out"]
    message: "Running Scanpy cell label and pseudobulk in Jupyter notebook and producing HTML output"
    benchmark: SCP["pseudobulk"]["benchmark"]
    log:     SCP["pseudobulk"]["log"]
    shell:
        """
        papermill {input.nb} {params.nb_out} --log-output -p in_h5ad {input.h5ad} -p geno_samples {input.geno_samples} -p pseudobulk_dir {params.pseudobulk_dir} > {log} 2>&1 &&
        jupyter nbconvert --to html {params.nb_out} --output {params.html_out} >> {log} 2>&1
        """

rule scanpy_subclustering:
    input:   h5ad = SCP["clusters_h5ad"],
             geno_samples = GENO_SAMPLES,
             nb = SCP["subclustering"]["script"]
    output:  html = SCP["subclustering"]["output"],
             h5ad = expand(SCP["subclusters_h5ad"], l1_pop = SCP_L2_POPS),
             csv = expand(SCP["pseudobulk_csv"], cell_type = SCP_L2_TYPES)
    conda:   conda_env(SCP["env"])
    resources: threads = 8, mem_mb = 180000, time = "6:00:00"
    params:  subcluster_dir = os.path.dirname(SCP["subclusters_h5ad"]),
             pseudobulk_dir = os.path.dirname(SCP["pseudobulk_csv"]),
             nb_out = SCP["subclustering"]["nb_out"],
             html_out = SCP["subclustering"]["html_out"]
    benchmark: SCP["subclustering"]["benchmark"]
    message: "Running Scanpy subclustering in Jupyter notebook and producing HTML output"
    log:     SCP["subclustering"]["log"]
    shell:
        """
        papermill {input.nb} {params.nb_out} --log-output -p in_h5ad {input.h5ad} -p geno_samples {input.geno_samples} -p subcluster_dir {params.subcluster_dir} -p pseudobulk_dir {params.pseudobulk_dir} > {log} 2>&1 &&
        jupyter nbconvert --to html {params.nb_out} --output {params.html_out} >> {log} 2>&1
        """

rule scanpy_lisi:
    input:  h5ad = SCP["clusters_h5ad"]
    output: csv  = SCP["lisi"]["csv"],
            plot = SCP["lisi"]["plot"]
    params: batch_col     = SCP["lisi"]["batch_col"],
            cell_type_col = SCP["lisi"]["cell_type_col"],
            random_seed   = SCP["lisi"]["random_seed"],
            perplexity    = SCP["lisi"]["perplexity"]
    conda:  conda_env(SCP["env"])
    resources: threads = 10, mem_mb = 200000, time = "2:00:00"
    threads: 10
    message:   "Running LISI (iLISI / cLISI) batch correction assessment pre- and post-Harmony"
    benchmark: SCP["lisi"]["benchmark"]
    log:       SCP["lisi"]["log"]
    script:    SCP["lisi"]["script"]


##  Final outputs, collected by rule all in the Snakefile  ---------------------------------
TARGETS = globals().setdefault("TARGETS", {})
TARGETS["02scanpy"] = [expand(rules.scanpy_qc.output.html, plate = SCP_PLATES),
                       rules.scanpy_annotation.output,
                       rules.scanpy_pseudobulk.output,
                       rules.scanpy_subclustering.output,
                       rules.scanpy_lisi.output]
