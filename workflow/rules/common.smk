import os


configfile: "config/config.yaml"


def get_data_path():
    return config["data-handling"]["data"]


def get_resource_path():
    return config["data-handling"]["resources"]


def get_project():
    return config["project-name"]


def get_samples():
    return list(pep.sample_table["sample_name"].values)


# for copying
"""
def get_assemblies(wildcards):
    file_r1 = pep.sample_table.loc[wildcards.sample]["fq1"]
    folder = str(Path(file_r1).parent)
    filename_r1 = Path(file_r1).name
    filename_r2 = Path(pep.sample_table.loc[wildcards.sample]["fq2"]).name
    return [folder, filename_r1, filename_r2]
"""


def get_local_assemblies(wildcards):
    path = get_data_path()
    return "{data}{{project}}/{{sample}}_final.contigs.fa.gz".format(data=path)


def get_local_proteins(wildcards):
    path = get_data_path()
    return "{data}{{project}}/{{sample}}_proteins.faa".format(data=path)


def get_uniCARD_db():
    file = "{}{}".format(get_resource_path(), config["uniCARD"]["fasta"])
    return file


def get_CARD_drugs():
    file = "{}{}".format(get_resource_path(), config["uniCARD"]["drugs-json"])
    return file


def get_kaiju_files():
    file = "".join([get_resource_path(), config["kaiju"]["fmi-file"]])
    path = str(Path(file).parent)
    fmi = Path(file).name
    names = ["nodes.dmp", fmi, "names.dmp"]
    files = ["/".join([path, name]) for name in names]
    return files
