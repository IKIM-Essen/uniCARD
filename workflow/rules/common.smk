import os


configfile: "config/config.yaml"


def get_resource_path():
    return config["resources-folder"]


def get_project():
    return config["project-name"]


def get_samples():
    return list(pep.sample_table["sample_name"].values)


def get_assembly(wildcards):
    return pep.sample_table.loc[wildcards.sample]["assembly"]


def get_proteins(wildcards):
    return pep.sample_table.loc[wildcards.sample]["proteins"]


def get_uniCARD_db():
    # file = "{}{}".format(get_resource_path(), config["uniCARD"]["fasta"])
    # return file
    return config["uniCARD"]["fasta"]


def get_uniCARD_db_wo_ext():
    db_file = config["uniCARD"]["fasta"]
    db_wo_ext = str(Path(db_file).with_suffix("").with_suffix(""))
    return db_wo_ext


def get_CARD_hierarchy():
    # file = "{}{}".format(get_resource_path(), config["uniCARD"]["hierarchy-json"])
    # return file
    return config["uniCARD"]["hierarchy-json"]


def get_uniCARD_filter():
    return config["uniCARD"]["filter-window"]


def get_kaiju_files():
    file = "".join([get_resource_path(), config["kaiju"]["fmi-file"]])
    path = str(Path(file).parent)
    fmi = Path(file).name
    names = ["nodes.dmp", fmi, "names.dmp"]
    files = ["/".join([path, name]) for name in names]
    return files
