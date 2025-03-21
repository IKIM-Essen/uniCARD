from Bio import SeqIO
import hashlib
import gzip
import json
import os

## TODO: Add path where your database are stored
workdir = '/path/to/your/databases/'

## input databases
nr_fasta = f'{workdir}uniref90.fasta.gz'
card_json = f'{workdir}card.json'

## output
card_fasta = f'{workdir}card.fasta'
md5_annotation = f'{workdir}md5_uniref90_CARD_annotation.tsv'
md5_seq = f'{workdir}md5_uniref90_CARD_seq.tsv'
nr_card_fasta = f'{workdir}uniref90_CARD.fasta'

# get fasta file of protein sequences from CARD json file
def json_to_fasta(json_file, fasta_file):
    with open(json_file, 'r') as f:
        data = json.load(f)

    with open(fasta_file, 'w') as f:
        for entry in data.values():
            # skip version and timestamp entry in json
            if type(entry) == str:
                continue
            aro_accession = entry.get("ARO_accession")
            aro_name = entry.get("ARO_name")

            sequences = entry.get("model_sequences", {}).get("sequence", {})
            for seq_id, seq_data in sequences.items():
                protein_info = seq_data.get("protein_sequence", {})
                protein_accession = protein_info.get("accession", "UNKNOWN")
                protein_sequence = protein_info.get("sequence", "")

                if protein_sequence:
                    header = f">CARD:{aro_accession} {aro_name} {protein_accession}"
                    f.write(f"{header}\n{protein_sequence}\n")


# Create md5 to description and md5 to sequence files
def write_md5_tables(fasta,out,out_seq):
    for record in SeqIO.parse(fasta, "fasta"):
        md5_hash = hashlib.md5(str(record.seq).encode()).hexdigest()
        out.write(f"{md5_hash}\t{record.description}\n")
        out_seq.write(f"{md5_hash}\t{record.seq}\n")

# Produce CARD fasta file
json_to_fasta(card_json, card_fasta)

# Produce annotation and sequence md5 tables for CARD database
with open(f'{workdir}md5_card_annotation.tsv', "w") as out, open(f'{workdir}md5_card_seq.tsv','w') as out_seq:
    write_md5_tables(card_fasta,out,out_seq)

# Produce annotation and sequence md5 tables for uniref90 database
with gzip.open(nr_fasta, "rt") as handle, open(f'{workdir}md5_nr_annotation.tsv', "w") as out, open(f'{workdir}md5_nr_seq.tsv', "w") as out_seq:
    write_md5_tables(handle,out,out_seq)


# Combine both databases md5 files
# Starting with CARD, since the first occurence is kept during filtering
print(f'start concatenating CARD annotation and uniref90 annotation')
cmd = f'cat {workdir}md5_card_annotation.tsv {workdir}md5_nr_annotation.tsv > {workdir}md5_annotation.tsv'
os.system(cmd)
cmd = f'cat {workdir}md5_card_seq.tsv {workdir}md5_nr_seq.tsv > {workdir}md5_seq.tsv'
os.system(cmd)
print(f'finished concatenating CARD annotation and uniref90 annotation')

# Filter the combined database for unique md5 sums
print(f'start filtering for unique md5 entries')
cmd = f'sort -k1,1 {workdir}md5_annotation.tsv > {workdir}md5_annotation_sort.tsv && rm {workdir}md5_annotation.tsv'
os.system(cmd)
cmd = f'sort -k1,1 -u {workdir}md5_annotation_sort.tsv > {md5_annotation}'
os.system(cmd)
cmd = f'sort -k1,1 -u {workdir}md5_seq.tsv > {md5_seq}'
os.system(cmd)
# annotations of sequences filtered out are saved
cmd = f'comm -3 {workdir}md5_annotation_sort.tsv {md5_annotation} > {workdir}md5_removed.tsv'
os.system(cmd)
print(f'finished filtering for unique md5 entries')

# Write filtered new database as fasta file
print(f'start writing uniref90_CARD fasta file')
cmd = f"awk 'NR==FNR {{map[$1] = substr($0, index($0,$2)); next}} $1 in map {{print \">\" map[$1] \"\\n\" $2}}' {md5_annotation} {md5_seq} > {nr_card_fasta}"
os.system(cmd)
print(f'finished writing uniref90_CARD fasta file')

# gzip fasta file
