"""
rule create_CARD_classes:
    input:
        json=get_CARD_drugs(),
    output:
        top10="results/{project}/uniCARD/{sample}_top10.csv",
        best="results/{project}/uniCARD/{sample}_besthit.csv",
    log:
        "logs/{project}/uniCARD/{sample}_filter.log",
    threads: 20
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/filter_uniCARD.py"

"""


rule uniCARD_makeDB:
    input:
        db=get_uniCARD_db(),
    output:
        dmdb=touch("results/uniCARD_makeDB.done"),
    params:
        filename=lambda wildcards, input: Path(input.db).name,
        filename_wo_ext=lambda wildcards, input: Path(input.db)
        .with_suffix("")
        .with_suffix("")
        .name,
        folder=lambda wildcards, input: Path(input.db).parent,
    log:
        "logs/uniCARD_makeDB.log",
    threads: 60
    conda:
        "../envs/diamond.yaml"
    shell:
        "(cd {params.folder} && diamond makedb --in {params.filename} -d {params.filename_wo_ext}) > {log} 2>&1"


rule uniCARD_run:
    input:
        faa=get_local_proteins,
        db=get_uniCARD_db(),
        dmdb=rules.uniCARD_makeDB.output.dmdb,
    output:
        tsv=temp("results/{project}/uniCARD/{sample}_out.tsv"),
    params:
        db_wo_ext=lambda wildcards, input: Path(input.db)
        .with_suffix("")
        .with_suffix(""),
        max_targets=15,
        e_value=1e-2,
    log:
        "logs/{project}/uniCARD/{sample}.log",
    threads: 60
    conda:
        "../envs/diamond.yaml"
    shell:
        "diamond blastp -q {input.faa} -d {params.db_wo_ext} -p {threads} "
        "--max-target-seqs {params.max_targets} --evalue {params.e_value} "
        "-o {output.tsv} > {log} 2>&1"


rule filter_uniCARD:
    input:
        tsv=rules.uniCARD_run.output.tsv,
        json=get_CARD_drugs(),
    output:
        top10="results/{project}/uniCARD/{sample}_top10.csv",
        best="results/{project}/uniCARD/{sample}_besthit.csv",
    log:
        "logs/{project}/uniCARD/{sample}_filter.log",
    threads: 20
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/filter_uniCARD.py"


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


rule resistance_abundances:
    input:
        best=rules.filter_uniCARD.output.best,
        json=get_CARD_drugs(),
    output:
        abd_class="results/{project}/uniCARD/resistance_abundance/{sample}_abundance_class.csv",
        abd_ARGs="results/{project}/uniCARD/resistance_abundance/{sample}_abundance_ARGs.csv",
    log:
        "logs/{project}/uniCARD/{sample}_abundance.log",
    threads: 5
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/uniCARD_abundance.py"


rule all_ARGs_abundances:
    input:
        contig_files=expand(
            "results/{{project}}/contig_classification/{sample}/{sample}_classified_contigs.csv",
            sample=get_samples(),
        ),
        abd_class_files=expand(
            "results/{{project}}/uniCARD/resistance_abundance/{sample}_abundance_class.csv",
            sample=get_samples(),
        ),
        abd_ARGs_files=expand(
            "results/{{project}}/uniCARD/resistance_abundance/{sample}_abundance_ARGs.csv",
            sample=get_samples(),
        ),
    output:
        abd_class_possible="results/{project}/resistance_class_abundance_all_possible.csv",
        abd_class_present="results/{project}/resistance_class_abundance_all_present.csv",
        abd_genes_possible="results/{project}/resistance_genes_abundance_all_possible.csv",
        abd_genes_present="results/{project}/resistance_genes_abundance_all_present.csv",
    log:
        "logs/{project}/uniCARD/all_abundances.log",
    threads: 5
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/all_abundances.py"
