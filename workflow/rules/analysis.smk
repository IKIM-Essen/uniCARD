rule resistance_abundances:
    input:
        best="results/{project}/uniCARD/{sample}.csv",
        json=get_CARD_hierarchy(),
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
