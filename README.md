# uniCARD

A fast and fault-tolerant Python tool for combining protein sequences from **CARD** and **UniRef90** databases into a deduplicated, MD5-indexed FASTA file — with support for parallelization and checkpointing.

---

## Requirements

- Python 3.7+
- Unix environment (for `awk`, `sort`, `comm`, etc.)

Install Python dependencies with [Conda](https://docs.conda.io):

```bash
conda create -n unicard_env python=3.10 biopython
conda activate unicard_env
```

Alternatively, using `pip`:

```bash
pip install biopython
```

---

## Usage

```bash
python uniCARD.py \
    --card /path/to/card.json \
    --uniref /path/to/uniref90.fasta.gz \
    --outdir /output/folder \
    --cores 8
```

---

### Arguments

| Argument   | Description                              | Required          |
| ---------- | ---------------------------------------- | ----------------- |
| `--card`   | Path to `card.json`                      | ✅                 |
| `--uniref` | Path to UniRef90 FASTA (can be `.gz`)    | ✅                 |
| `--outdir` | Output directory for results             | ✅                 |
| `--cores`  | Number of CPU cores for parallel tasks   | ❌ (default: 4)    |
| `--batch`  | Number of sequences processed in a batch | ❌ (default: 6000) |

---

## Output Files

All files are saved in `--outdir`:

| File                         | Description                               |
| ---------------------------- | ----------------------------------------- |
| `uniCARD.fasta.gz`           | Final deduplicated FASTA                  |
| `uniCARD_md5_annotation.tsv` | MD5 hash → sequence description mapping   |
| `uniCARD_md5_seq.tsv`        | MD5 hash → sequence mapping               |
| `md5_removed.tsv`            | Sequences filtered out as duplicates      |
| `uniCARD.log`                | Checkpoint log to resume interrupted runs |

---

## Checkpointing

The script automatically logs completed steps to `uniCARD.log` in your `--outdir`.

If the pipeline is interrupted or gets killed (e.g. memory issue), just rerun it — previously completed steps will be skipped.

---

## Database Downloads

### CARD (Comprehensive Antibiotic Resistance Database)

1. Download the latest database of CARD ([https://card.mcmaster.ca/download](https://card.mcmaster.ca/download))

```bash
wget https://card.mcmaster.ca/latest/data
tar -xvf data ./card.json
```

---

### UniRef90

1. Download the `uniref90.fasta.gz` from UniProt:

```bash
wget ftp://ftp.uniprot.org/pub/databases/uniprot/uniref/uniref90/uniref90.fasta.gz
```

_⚠️ This file is large (~50 GBs) — use sufficient disk and memory._

---

## Application
uniCARD database can be used for the annotation of resistance genes in isolate genomes for which genes are already identified e.g. with diamond:
1. Make diamond database for uniCARD fasta file   
   `diamond makedb --in /path/to/uniCARD.fasta.gz -d /path/to/binary/uniCARD`
2. Run diamond in blastp mode   
   `diamond blastp -q /path/to/genome/proteins.faa -d /path/to/binary/uniCARD -o /path/to/output.tsv`

---

## 💡 Tips

- Adjust `--cores` and `--batch` based on your system's CPU and RAM.
- Make sure `awk`, `sort`, `comm`, and `cat` are available in your terminal environment.

---

## 📜 License

This project is licensed under the **BSD 2-Clause License**

---

## 🤝 Contributions

Pull requests and feature suggestions are very welcome! Feel free to fork and submit improvements.
