DB_NAME = get_uniCARD_db_wo_ext()


rule uniCARD_makeDB:
    input:
        db=get_uniCARD_db(),
    output:
        dmdb=f"{DB_NAME}.dmnd",
        #dmdb=touch("results/uniCARD_makeDB.done"),
    params:
        filename=lambda wildcards, input: Path(input.db).name,
        filename_wo_ext=Path(DB_NAME).name,
        folder=lambda wildcards, input: Path(input.db).parent,
    log:
        "logs/unicard_makeDB.log",
    threads: 60
    conda:
        "../envs/diamond.yaml"
    shell:
        "(cd {params.folder} && diamond makedb --in {params.filename} -d {params.filename_wo_ext}) > {log} 2>&1"


rule uniCARD_run:
    input:
        faa=get_proteins,
        dmdb=rules.uniCARD_makeDB.output.dmdb,
    output:
        tsv=temp("results/{project}/uniCARD/{sample}_out.tsv"),
    params:
        db_wo_ext=DB_NAME,
        max_targets=15,
    log:
        "logs/{project}/uniCARD/{sample}.log",
    threads: 60
    # ensure priority over potential contig classification
    priority: 1
    # to ensure only one of these commands are run at the same time
    resources:
        heavy=1,
    conda:
        "../envs/diamond.yaml"
    shell:
        "diamond blastp -q {input.faa} -d {params.db_wo_ext} "
        "-p {threads} --max-target-seqs {params.max_targets} "
        "-o {output.tsv} > {log} 2>&1"


rule gz_uniCARD_tsv:
    input:
        unicard_in=rules.uniCARD_run.output.tsv,
    output:
        tsv="results/{project}/uniCARD/{sample}_out.tsv.gz",
    threads: 20
    log:
        "logs/{project}/uniCARD/{sample}_gz.log",
    conda:
        "../envs/unix.yaml"
    shell:
        "(gzip -k {input.unicard_in}) > {log} 2>&1"


rule filter_uniCARD:
    input:
        tsv=rules.gz_uniCARD_tsv.output.tsv,
        json=get_CARD_hierarchy(),
    output:
        best="results/{project}/uniCARD/{sample}.csv",
    params:
        filter_window=get_uniCARD_filter(),
    log:
        "logs/{project}/uniCARD/{sample}_filter.log",
    threads: 20
    conda:
        "../envs/python.yaml"
    shell:
        "python uniCARD_filtering.py --infile {input.tsv} --card_hierarchy {input.json} "
        "--outfile {output.best} --filter_window {params.filter_window} > {log} 2>&1"
