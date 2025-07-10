rule download_kaiju:
    output:
        db_files=get_kaiju_files(),
    params:
        download=config["kaiju"]["download"],
        db_folder=lambda wildcards, output: Path(output.db_files[0]).parent,
    log:
        "logs/kaiju_DB_download.log",
    conda:
        "../envs/unix.yaml"
    shell:
        "(mkdir -p {params.db_folder} && "
        "wget -c {params.download} -O - | "
        "tar -zxv -C {params.db_folder}) > {log} 2>&1"


rule run_kaiju:
    input:
        db_files=get_kaiju_files(),
        assembly=get_local_assemblies,
    output:
        report="results/{project}/contig_classification/{sample}/kaiju.out",
    threads: 60
    log:
        "logs/{project}/contig_classification/{sample}_kaiju_run.log",
    conda:
        "../envs/kaiju.yaml"
    shell:
        "kaiju -z {threads} -t {input.db_files[0]} -f {input.db_files[1]} "
        "-i {input.assembly} -o {output.report} > {log} 2>&1"


rule kaiju_table:
    input:
        db_files=get_kaiju_files(),
        report=rules.run_kaiju.output.report,
    output:
        summary="results/{project}/contig_classification/{sample}/kaiju_{level}_abundance.tsv",
    threads: 10
    log:
        "logs/{project}/contig_classification/{sample}_{level}_table.log",
    conda:
        "../envs/kaiju.yaml"
    shell:
        "(kaiju2table -t {input.db_files[0]} -n {input.db_files[2]} "
        "-r {wildcards.level} -o {output.summary} "
        "{input.report}) > {log} 2>&1"
        # -p to print full taxonomy


rule kaiju2krona:
    input:
        db_files=get_kaiju_files(),
        report=rules.run_kaiju.output.report,
    output:
        krona=temp(
            "results/{project}/output/classification/reads/{sample}/kaiju.out.krona"
        ),
        html="results/{project}/contig_classification/{sample}/{sample}_kaiju.out.html",
    log:
        "logs/{project}/contig_classification/{sample}_2krona.log",
    conda:
        "../envs/kaiju.yaml"
    shell:
        "(kaiju2krona -t {input.db_files[0]} -n {input.db_files[2]} "
        "-i {input.report} -o {output.krona} && "
        "ktImportText -o {output.html} {output.krona}) > {log} 2>&1"


rule extract_assembly_headers:
    input:
        assembly=get_local_assemblies,
    output:
        headers="results/{project}/contig_classification/{sample}/headers.txt",
    threads: 10
    log:
        "logs/{project}/contig_classification/{sample}_header.log",
    conda:
        "../envs/unix.yaml"
    shell:
        "(zgrep '>' {input.assembly} > {output.headers}) > {log} 2>&1"


rule contig_classification:
    input:
        out=rules.run_kaiju.output.report,
        genus="results/{project}/contig_classification/{sample}/kaiju_genus_abundance.tsv",
        species="results/{project}/contig_classification/{sample}/kaiju_species_abundance.tsv",
        headers=rules.extract_assembly_headers.output.headers,
    output:
        csv="results/{project}/contig_classification/{sample}/{sample}_classified_contigs.csv",
    log:
        "logs/{project}/contig_classification/{sample}_classified_contigs.log",
    threads: 5
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/contig_classification.py"
