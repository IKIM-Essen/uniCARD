# uniCARD
A new uniCARD database can be created with the create_uniCARD.py script. Based on the protein sequence databases uniref90 and CARD.

To use this new database for the annotation of resistance genes in isolate genomes for which genes are already identified.
1. Make diamond database   
   `diamond makedb --in /path/to/uniCARD.fasta -d /path/to/binary/uniCARD`
2. Run diamon in blastp mode   
   `diamond blastp -q /path/to/genome/proteinseqs.faa -d /path/to/binary/uniCARD -o /path/to/output.tsv`
