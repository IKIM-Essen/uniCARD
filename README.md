# UniCARD

A robust and reproducible workflow integrating **CARD** with **UniRef90** through MD5-based sequence merging into a deduplicated database for Antibiotic Resistance Gene (ARG) identification.

---

## Authors

- Josefa Welling (@josefawelling)

---

## Requirements

- Python 3.10+
- Standard Unix command-line utilities (like `gzip`, `sort`, `comm`, `cat`)
- [Biopython](https://biopython.org/)
- [DIAMOND](https://github.com/bbuchfink/diamond)
- [pandas](https://pandas.pydata.org/)

Create a UniCARD environment with [Conda](https://docs.conda.io):

```bash
conda create -n unicard -c conda-forge -c bioconda biopython diamond pandas
conda activate unicard
```

Please make sure that the given dependencies are met.

---

## Usage

Please obtain a copy of this workflow by [cloning](https://docs.github.com/en/repositories/creating-and-managing-repositories/cloning-a-repository) this repository.

```bash
    git clone https://github.com/IKIM-Essen/uniCARD.git
```

For basic usage you will need these two python scripts:

- `uniCARD.py`: Construction of the integrated UniCARD reference database.
- `uniCARD_filtering.py`: Evaluation of DIAMOND alignments and identification of ARG-associated protein sequences.

If you would like to test the functionality of UniCARD after cloning you can follow the steps listed in the [Test case section](#test-case).

If you directly want to build your own UniCARD database and analyse your data start in section [UniCARD database creation](#unicard-database-creation).

### Test case

We have build a small test dataset which you can find in the `test/` folder. It contains the CARD v4.0.0 database and a very small subset (200 protein sequences) of the UniRef90 ’2025 03’ as well as a reduced fasta file of protein sequences from a wastwater shotgun metagenomic sample.

**Please be aware that the resulting UniCARD database of this test is not suitable for ARG indentification in biological datasets, as it does not represent the comprehensive protein sequence background required for competitive sequence matching.**

To test the functionality of UniCARD's scripts after you have cloned the repository, please run the following commands in your terminal:

1. Check that you have created and activated an environment which matches all requirements (see [Requirements section](#requirements))

2. Navigate into the uniCARD folder that was created during cloning:

    ```bash
    cd uniCARD
    ```

3. Build UniCARD test database:

    ```bash
    python uniCARD.py --card testdata/card.json --uniref testdata/uniref90_reduced.fasta.gz --outdir testdata/unicard_test
    ```

4. Make DIAMOND database for the UniCARD fasta file:

    ```bash
    diamond makedb --in testdata/unicard_test/uniCARD.fasta.gz -d testdata/unicard_test/uniCARD
    ```

5. Run DIAMOND in blastp mode:

    ```bash
    diamond blastp -q testdata/WWDI2431_reduced.faa.gz -d testdata/unicard_test/uniCARD.dmnd -o testdata/WWDI2431_reduced_output.tsv
    ```

6. Run UniCARDs filtering script for final list of ARGs:

    ```bash
    python uniCARD_filtering.py --infile testdata/WWDI2431_reduced_output.tsv --card_hierarchy testdata/unicard_test/CARD_hierarchy_v4.0.0.json --outfile testdata/WWDI2431_reduced.csv
    ```

**This was just a test run to demonstrate the functionality of UniCARD. Please make sure to not use the database or ARG annotations for biological interpretation.**

---

### UniCARD database creation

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

If database construction is interrupted, previously completed steps are skipped when the script is restarted using the same output directory.

When constructing a database using different source database versions or construction parameters, use a new output directory to avoid reusing incompatible intermediate files.

---

### Application of UniCARD for ARG identification

After creation the UniCARD database can be used for the annotation of ARGs in protein sequences of isolate or metagenomic genomes with [DIAMOND](https://github.com/bbuchfink/diamond) following these steps:

#### 1. Create a DIAMOND database

```bash
diamond makedb \
    --in /path/to/uniCARD.fasta.gz \
    -d /path/to/diamond/uniCARD
```

#### 2. Align protein sequences against UniCARD

Run DIAMOND in BLASTp mode using the predicted protein sequences of your isolate or metagenomic dataset.

Ensure that the output directory already exists.

```bash
diamond blastp \
    -q /path/to/genome/proteins.faa.gz \
    -d /path/to/diamond/uniCARD.dmnd \
    -o /path/to/output.tsv
```

Further information on DIAMOND parameters and alignment options is available in the [DIAMOND documentation](https://github.com/bbuchfink/diamond/wiki).

#### 3. Identify ARG-associated sequences

Run the UniCARD filtering script to evaluate the alignment results and obtain CARD-associated ARG annotations:

```bash
python uniCARD_filtering.py --infile /path/to/diamond/output.tsv --card_hierarchy /path/to/CARD_hierarchy_v{card_version}.json --outfile /path/to/output/file.csv
```

Use the CARD hierarchy JSON file generated during construction of the corresponding UniCARD reference database.

#### Arguments of `uniCARD_filtering.py`

| Argument           | Description                                       | Required          |
| ------------------ | ------------------------------------------------- | ----------------- |
| `--infile`         | Path to UniCARD DIAMOND output tsv (can be `.gz`) | ✅                 |
| `--card_hierarchy` | Path to CARDs hierarchy json file                 | ✅                 |
| `--outfile`        | Output csv file to store final list of ARGs       | ✅                 |
| `--filter_window`  | Percent window used for filtering, default 1%     | ❌ (default: 0.01) |

#### Output of `uniCARD_filtering.py`

The resulting csv file of your ARG identification contains the following 16 fields (12 from standard DIAMOND output):

```text
query,target,ARO_ID,%identity,length,#mismatches,#gaps,query_start,query_end,target_start,target_end,evalue,bitscore,classes,antibiotics,ARO_name
```

Additional information from CARD's hierarchy:

| Field         | Description                                                                                                                  |
| ------------- | ---------------------------------------------------------------------------------------------------------------------------- |
| `ARO_ID`      | Antibiotic Resistance Ontology accession associated with the annotation.                                                     |
| `classes`     | Semicolon-separated list of associated antibiotic drug classes, e.g., `aminocoumarin antibiotic; aminoglycoside antibiotic`. |
| `antibiotics` | Semicolon-separated list of associated individual antibiotics, e.g., `amikacin; gentamicin; neomycin`.                       |
| `ARO_name`    | Name of the associated ARO term.                                                                                             |

---

## Database Downloads

### CARD (Comprehensive Antibiotic Resistance Database)

CARD is available from the official [CARD download page](https://card.mcmaster.ca/download).

To download the latest available CARD release:

```bash
wget https://card.mcmaster.ca/latest/data
tar -xvf data ./card.json
```

For reproducibility, use the specific CARD release required for your analysis rather than the latest available version.

### UniRef90

UniRef90 is available from [UniProt](https://www.uniprot.org/).

To download the latest available UniRef90 release:

```bash
wget https://ftp.uniprot.org/pub/databases/uniprot/uniref/uniref90/uniref90.fasta.gz
```

Previous UniRef releases are available through the [UniProt previous releases archive](https://ftp.uniprot.org/pub/databases/uniprot/previous_releases/).

---

## Reference database reproducibility

The UniCARD reference database used in the associated manuscript was constructed using the following source database versions:

| Resource | Version |
| -------- | ------- |
| CARD     | 4.0.0   |
| UniRef90 | 2025_03 |
| DIAMOND  | 2.1.12  |
| UniCARD  | 1.0.1   |

The UniCARD database construction workflow, annotation scripts, and manuscript analysis resources are available in the versioned [UniCARD v1.0.1 release](https://github.com/IKIM-Essen/uniCARD/releases/tag/v1.0.1).

The merged UniCARD protein reference database, prebuilt DIAMOND database, and intermediate MD5-based mapping files are not redistributed. Instead, the versioned database construction scripts and source database information are provided to enable reconstruction of the reference database from the original resources.

MD5 checksums of the original reference database files and generated UniCARD reference resources are provided in `paper_analysis/database_checksums.md5` to support file integrity verification and database reproducibility.

The source databases can be obtained from their respective repositories (see [download database section](#database-downloads)).

For reproduction of the manuscript analyses, use the specified source database versions and the archived UniCARD software release rather than the latest available versions.

---

## License

This project is licensed under the **BSD 2-Clause License**

---

## Contributions

Pull requests and feature suggestions are very welcome! Feel free to fork and submit improvements.

---

## Citation

If you use UniCARD in your research, please cite the associated manuscript.

**Manuscript:** On it's way!

Please also cite the corresponding CARD and UniRef publications when using these resources in your research.
