# UniCARD

A robust and reproducible workflow integrating **CARD** with **UniRef90** through MD5-based sequence merging into a deduplicated database for Antibiotic Resistance Gene (ARG) identification.

---

## Authors

- Josefa Welling (@josefawelling)
---

## Requirements

- Python 3.7+
- Standard Unix command-line utilities (like `gzip`, `sort`, `comm`, `cat`)

Create a UniCARD environment with [Biopython](https://biopython.org/) with [Conda](https://docs.conda.io):

```bash
conda create -n unicard biopython
conda activate unicard
```
Please make sure that the given dependencies are met.

---

## Usage

Please obtain a copy of this workflow by [cloning](https://docs.github.com/en/repositories/creating-and-managing-repositories/cloning-a-repository) this repository. For basic usage you will need these two python scripts:

- `uniCARD.py`
- `uniCARD_filtering.py`

### 1. UniCARD database creation

You can create a UniCARD database with your desired CARD and UniRef90 version. Please download the original databases before creating UniCARD (see [download database section](#database-downloads))

```bash
python uniCARD.py --card /path/to/card.json --uniref /path/to/uniref90.fasta.gz --outdir /output/folder/
```

#### Arguments

| Argument   | Description                              | Required          |
| ---------- | ---------------------------------------- | ----------------- |
| `--card`   | Path to `card.json`                      | ✅                 |
| `--uniref` | Path to UniRef90 FASTA (can be `.gz`)    | ✅                 |
| `--outdir` | Output directory for results             | ✅                 |
| `--cores`  | Number of CPU cores for parallel tasks   | ❌ (default: 4)    |
| `--batch`  | Number of sequences processed in a batch | ❌ (default: 6000) |

- Adjust `--cores` and `--batch` based on your system's CPU and RAM.

#### Output Files

All files are saved in `--outdir`:

| File                                  | Description                               |
| ------------------------------------- | ----------------------------------------- |
| `uniCARD.fasta.gz`                    | Final deduplicated UniCARD FASTA file     |
| `CARD_hierarchy_v{card_version}.json` | JSON file holding CARDs hierarchy         |
| `uniCARD_md5_annotation.tsv`          | MD5 hash → sequence description mapping   |
| `uniCARD_md5_seq.tsv`                 | MD5 hash → sequence mapping               |
| `md5_removed.tsv`                     | Sequences filtered out as duplicates      |
| `uniCARD.log`                         | Checkpoint log to resume interrupted runs |

#### Checkpointing

The script automatically logs completed steps to `uniCARD.log` in your `--outdir`.
If the pipeline is interrupted or gets killed — previously completed steps will be skipped when rerunning.

---

### 2A. Application of UniCARD for ARG identification

After creation the UniCARD database can be used for the annotation of ARGs in protein sequences of isolate or metagenomic genomes with [DIAMOND](https://github.com/bbuchfink/diamond) following these steps:

1. Create and activate an environment with [DIAMOND](https://github.com/bbuchfink/diamond) and [pandas](https://pandas.pydata.org/) installed:
   ```bash
    conda create -n unicard_filter diamond pandas
    conda activate unicard_filter
    ```
2. Make DIAMOND database for UniCARD fasta file (More details in [DIAMONDs documentation](https://github.com/bbuchfink/diamond/wiki)):
   `diamond makedb --in /path/to/uniCARD.fasta.gz -d /path/to/diamond/uniCARD`
3. Run DIAMOND in blastp mode (More details in [DIAMONDs documentation](https://github.com/bbuchfink/diamond/wiki)):
   Please make sure that the output folder already exists.
   `diamond blastp -q /path/to/genome/proteins.faa.gz -d /path/to/diamond/uniCARD.dmnd -o /path/to/output.tsv`
4. Run UniCARDs filtering script for final list of ARGs:
    ```bash
    python uniCARD_filtering.py --infile /path/to/diamond/output.tsv --card_hierarchy /path/to/CARD_hierarchy_v{card_version}.json --outfile /path/to/output/file.csv
    ```

#### Arguments of `uniCARD_filtering.py`

| Argument           | Description                                       | Required          |
| ------------------ | ------------------------------------------------- | ----------------- |
| `--infile`         | Path to UniCARD DIAMOND output tsv (can be `.gz`) | ✅                 |
| `--card_hierarchy` | Path to CARDs hierarchy json file                 | ✅                 |
| `--outfile`        | Output csv file to store final list of ARGs       | ✅                 |
| `--filter_window`  | Percent window used for filtering, default 1%     | ❌ (default: 0.01) |

#### Output of `uniCARD_filtering.py`

The resulting csv file of your ARG identification contains the following 16 fields (12 from standard DIAMOND output):
```
query,target,ARO_ID,%identity,length,#mismatches,#gaps,query_start,query_end,target_start,target_end,evalue,bitscore,classes,antibiotics,ARO_name
```

Additional information from CARD's hierarchy:
1. ARO_ID: ARO accession as CARD identifier
2. classes: semicolon-separated list of all associated antibiotic drug classes, e.g.: `aminocoumarin antibiotic; aminoglycoside antibiotic`
3. antibiotics: semicolon-separated list of associated antibiotics, e.g.: `amikacin; gentamicin; neomycin`
4. ARO_name: ARO name of ARG

---

### 2B. UniCARDs Analysis Snakemake Pipeline

Instead of manually completing the steps outlined under [2A.](#2a-application-of-unicard-for-arg-identification) you can also execute the [Snakemake](https://snakemake.github.io/) workflow integrated in this repository.
1. Create and activate snakemake environment
   ```bash
    conda create -c conda-forge -c bioconda -n snakemake snakemake
    conda activate snakemake
    ```
2. Configure workflow in `config/config.yaml`
    a. Specify a project name
    c. Specify the paths to your UniCARD database files
3. Specify samples in `config/pep/samples.csv`:
    a. Sample ID and a path to a gzipped file with protein sequences are required.
        `sample1,/path/to/proteins/sample1_proteins.faa.gz`
4. Execute the workflow
    a. To test the workflow you can start with a dry run by adding `--dry-run`
    b. Please specify the number of cores $N to use
    ```bash
    snakemake --use-conda --cores $N
    ```

#### Output Files

The pipeline will produce the `.dmnd` database file in the same directory as the given UniCARD.fasta.gz file.
All other files are saved under `results/{your_project_name}/uniCARD/`.
Per sample the following files will be saved:

| File                     | Description                                                                       |
| ------------------------ | --------------------------------------------------------------------------------- |
| `{sample_ID}.csv`        | csv file of ARGs, see [here](#output-of-unicard_filteringpy) for more information |
| `{sample_ID}_out.tsv.gz` | gzip compressed DIAMOND output tsv file                                           |

---

## Database Downloads

### CARD (Comprehensive Antibiotic Resistance Database)

1. Download CARD database ([https://card.mcmaster.ca/download](https://card.mcmaster.ca/download))

    ```bash
    wget https://card.mcmaster.ca/latest/data
    tar -xvf data ./card.json
    ```

### UniRef90

1. Download the `uniref90.fasta.gz` from UniProt:

    ```bash
    wget ftp://ftp.uniprot.org/pub/databases/uniprot/uniref/uniref90/uniref90.fasta.gz
    ```

---

## License

This project is licensed under the **BSD 2-Clause License**

---

## Contributions

Pull requests and feature suggestions are very welcome! Feel free to fork and submit improvements.

---

## Citation

A paper is on it's way!
If you use UniCARD in your work, don't forget to give credits to the authors by citing the URL of this repository.