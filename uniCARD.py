from Bio import SeqIO
import hashlib
import gzip
import json
import argparse
import subprocess
import multiprocessing
import os

AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"

# CARD models supported by UniCARD
VARIANT_MODEL_TYPES = [
    "protein variant model",
    "fungal protein variant model",
    "protein overexpression model",
]
HOMOLOG_MODEL_TYPES = [
    "protein homolog model",
    "fungal protein homolog model",
]
# Mutation types supported by UniCARD
MUTATION_TYPES = ["single resistance variant", "multiple resistance variants"]


# function for sequence alteration of CARD variants
def generate_single_mutants(sequence, snp, mutation_type, aro, problem_aros):
    """
    If mutation_type == 'single resistance variant': behaves as before (single mutation, supports 'Var')
    If mutation_type == 'multiple resistance variants': applies multiple SNPs (comma-separated) to the same sequence
    """
    variants = {}
    seq_list = list(sequence)

    # skip mutations starting with '-'
    if snp.find("-") >= 0:
        if aro not in problem_aros:
            problem_aros.append(aro)
        return variants

    # === CASE 1: AA (same as before) ===
    if mutation_type == "single resistance variant":
        ref = snp[0]
        pos = int("".join(filter(str.isdigit, snp))) - 1  # extract numeric position

        # don't continue when the sequence doesn't have the mutation position
        if pos >= len(seq_list):
            if aro not in problem_aros:
                problem_aros.append(aro)
            return variants

        # don't continue if the AA at mutation position is not as expected
        if seq_list[pos] != ref:
            if aro not in problem_aros:
                problem_aros.append(aro)

            return variants

        if "Var" in snp:
            # Generate all possible substitutions except the reference
            for aa in AMINO_ACIDS:
                if aa != ref:
                    label = f"Var_{ref}{pos+1}{aa}"
                    mutant = seq_list.copy()
                    mutant[pos] = aa
                    variants[label] = "".join(mutant)
        else:
            alt = snp[-1]
            label = snp
            mutant = seq_list.copy()
            mutant[pos] = alt
            variants[label] = "".join(mutant)

    # === CASE 2: BB (multi-mutation) ===
    elif mutation_type == "multiple resistance variants":
        # e.g. snp = "A15V,I144V,M66I"
        snp_list = [s.strip() for s in snp.split(",") if s.strip()]
        mutant_seq = seq_list.copy()

        for s in snp_list:
            ref = s[0]
            pos = int("".join(filter(str.isdigit, s))) - 1
            alt = s[-1]

            # don't continue when the sequence doesn't have the mutation position
            if pos >= len(mutant_seq):
                if aro not in problem_aros:
                    problem_aros.append(aro)
                return variants

            # don't continue if the AA at mutation position is not as expected
            if mutant_seq[pos] != ref:
                if aro not in problem_aros:
                    problem_aros.append(aro)
                return variants

            mutant_seq[pos] = alt

        label = snp.replace(",", "_")
        variants[label] = "".join(mutant_seq)

    else:
        raise ValueError(
            f"Unknown case mutation_type='{mutation_type}' (expected 'single resistance variant' or 'multiple resistance variants')"
        )

    return variants


# Logs a completed step in the checkpoint file
def log_checkpoint(outdir, step):
    with open(f"{outdir}/uniCARD.log", "a") as log:
        log.write(f"{step}\n")


# Checks if a step was already completed
def check_checkpoint(outdir, step):
    checkpoint_file = f"{outdir}/uniCARD.log"
    if os.path.exists(checkpoint_file):
        with open(checkpoint_file, "r") as log:
            completed_steps = log.read().splitlines()
            return step in completed_steps
    return False


# Extracts protein sequences from CARD JSON file and writes them to a FASTA file
def json_to_fasta(json_file, fasta_file, outdir):
    if check_checkpoint(outdir, "json_to_fasta"):
        print("Skipping json_to_fasta (already completed)")
        return

    try:
        # Load json data
        with open(json_file, "r") as f:
            data = json.load(f)

        # control counts
        all_card_entries = 0
        variant_counter = 0
        homolog_counter = 0
        # counts number of altered sequences written to fasta
        altered_seqs_counter = 0
        # saves if no altered sequence is written for this ARO
        non_altered_aros = []
        problem_aros = []

        with open(fasta_file, "w") as f:
            for entry in data.values():
                if isinstance(entry, str):  # Skip metadata entries
                    continue

                # counts number of entries in card.json
                all_card_entries += 1

                aro_accession = entry.get("ARO_accession")
                aro_name = entry.get("ARO_name")
                sequences = entry.get("model_sequences", {}).get("sequence", {})
                model_type = entry.get("model_type")

                # for protein variant models
                if model_type in VARIANT_MODEL_TYPES:

                    for seq_id, seq_data in sequences.items():

                        protein_info = seq_data.get("protein_sequence", {})
                        protein_accession = protein_info.get("accession", "UNKNOWN")
                        protein_sequence = protein_info.get("sequence", "")

                        # if there is a protein sequence
                        if protein_sequence:
                            # counts number of entries in variant model types with
                            variant_counter += 1
                            non_altered_aros.append(aro_accession)
                            # special case, where wild-type & altered sequences get into DB
                            if model_type == "protein overexpression model":
                                f.write(
                                    f">CARD:{aro_accession} {aro_name} {protein_accession}\n{protein_sequence}\n"
                                )
                            # wild-type sequence with different start of ID
                            else:
                                f.write(
                                    f">CARD_WT:{aro_accession} {aro_name} {protein_accession}\n{protein_sequence}\n"
                                )

                            mutation_variants = entry.get("model_param", {})

                            for mutation_variant in mutation_variants.values():

                                # extract param type of mutation, to handle differently
                                param_type = mutation_variant.get("param_type", {})

                                if param_type in MUTATION_TYPES:
                                    snps = mutation_variant.get("param_value", {})
                                    for snp in snps.values():

                                        alt_protein_seqs = generate_single_mutants(
                                            protein_sequence,
                                            snp,
                                            param_type,
                                            aro_accession,
                                            problem_aros,
                                        )
                                        # True if the dictionary is not empty
                                        if alt_protein_seqs:
                                            for alt_protein_label in alt_protein_seqs:

                                                alt_protein_seq = alt_protein_seqs[
                                                    alt_protein_label
                                                ]
                                                f.write(
                                                    f">CARD:{aro_accession}_snp_{alt_protein_label} {aro_name} mutated_sequence_of:{protein_accession}\n{alt_protein_seq}\n"
                                                )
                                                altered_seqs_counter += 1

                                            # remove ARO from a list if an altered sequence was written
                                            if aro_accession in non_altered_aros:
                                                non_altered_aros.remove(aro_accession)

                # for protein homolog models
                elif model_type in HOMOLOG_MODEL_TYPES:
                    homolog_counter += 1

                    for seq_id, seq_data in sequences.items():

                        protein_info = seq_data.get("protein_sequence", {})
                        protein_accession = protein_info.get("accession", "UNKNOWN")
                        protein_sequence = protein_info.get("sequence", "")

                        if protein_sequence:
                            f.write(
                                f">CARD:{aro_accession} {aro_name} {protein_accession}\n{protein_sequence}\n"
                            )

        # Print some key numbers of CARD ARG integration
        print(f"Number of all CARD entries: {all_card_entries}")
        print(f"Number of variant entries: {variant_counter}")
        print(f"Number of homolog entries: {homolog_counter}")

        # only for variant entries
        print(
            f"Number of altered variant sequences written to fasta: {altered_seqs_counter}"
        )
        print(
            f"Number of variant entries for which not all alterations were written: {len(problem_aros)}"
        )
        print(
            f"Number of variant entries for which no alterations were written: {len(non_altered_aros)}"
        )
        print(
            f"Number of entries retrieved from CARD in UniCARD: {homolog_counter+variant_counter-len(non_altered_aros)}"
        )

        log_checkpoint(outdir, "json_to_fasta")
    except Exception as e:
        print(f"Error processing JSON file: {e}")
        raise


# write CARDs drug and drug classes to json file
# file is used to combine associated drugs and classes with ARGs
def write_card_hierarchy(card_json, outdir):

    if check_checkpoint(outdir, "write_card_hierarchy"):
        print("Skipping write_card_hierarchy (already completed)")
        return

    try:
        # Load your JSON file
        with open(card_json, "r") as f:
            data = json.load(f)

        card_version = data["_version"]
        # Path to store output final drugs and classes JSON
        classes_json_out = f"{outdir}/CARD_hierarchy_v{card_version}.json"

        # This will store the output
        json_output_dict = {}

        # Go through each model
        for model_id, model_data in data.items():
            output_per_aro = {}

            if type(model_data) == str:
                continue

            aro_accession = model_data.get("ARO_accession")
            categories = model_data.get("ARO_category", {})

            # Collect 'category_aro_name' where 'category_aro_class_name' == 'Drug Class'
            antibiotic_classes = [
                cat_data["category_aro_name"]
                for cat_data in categories.values()
                if cat_data.get("category_aro_class_name") == "Drug Class"
            ]
            # Sort alphabetically
            antibiotic_classes.sort()
            # Join into a single string separated by '; '
            antibiotic_classes_str = "; ".join(antibiotic_classes)
            output_per_aro["classes"] = antibiotic_classes_str

            # Collect 'category_aro_name' where 'category_aro_class_name' == 'Antibiotic'
            antibiotics = [
                cat_data["category_aro_name"]
                for cat_data in categories.values()
                if cat_data.get("category_aro_class_name") == "Antibiotic"
            ]
            # Sort alphabetically
            antibiotics.sort()
            # Join into a single string separated by '; '
            antibiotics_str = "; ".join(antibiotics)
            output_per_aro["antibiotics"] = antibiotics_str

            output_per_aro["ARO_name"] = model_data.get("ARO_name")

            # Collect AMR gene families from CARD categories
            amr_gene_families = {
                cat_data["category_aro_name"]
                for cat_data in categories.values()
                if cat_data.get("category_aro_class_name") == "AMR Gene Family"
            }

            # Sort alphabetically and join into a single string
            output_per_aro["AMRGeneFamily"] = "; ".join(sorted(amr_gene_families))

            # Save to output dict
            if aro_accession:
                json_output_dict[aro_accession] = output_per_aro

        # Write the result to a new JSON file
        with open(classes_json_out, "w") as f:
            json.dump(json_output_dict, f, indent=2)

        log_checkpoint(outdir, "write_card_hierarchy")

    except Exception as e:
        print(f"Error processing CARD JSON file: {e}")
        raise


# Compute MD5 hash for a sequence record
def compute_md5(record):
    return (
        hashlib.md5(str(record.seq).encode()).hexdigest(),
        record.description,
        str(record.seq),
    )


def batch(iterable, size):
    """Yields batches of sequences"""
    batch = []
    for item in iterable:
        batch.append(item)
        if len(batch) == size:
            yield batch
            batch = []
    if batch:
        yield batch


# Create MD5 annotation and sequence tables for batches of sequences in parallel
def write_md5_tables_batch(
    fasta_file, annotation_file, sequence_file, workdir, num_workers, batch_size
):
    step_name = f"write_md5_tables_{os.path.basename(fasta_file)}"
    if check_checkpoint(workdir, step_name):
        print(f"Skipping {step_name} (already completed)")
        return

    try:
        with open(annotation_file, "w") as out, open(sequence_file, "w") as out_seq:
            with (
                gzip.open(fasta_file, "rt")
                if fasta_file.endswith(".gz")
                else open(fasta_file, "r")
            ) as handle:
                with multiprocessing.Pool(num_workers) as pool:
                    for record_batch in batch(SeqIO.parse(handle, "fasta"), batch_size):
                        results = pool.map(compute_md5, record_batch)
                        for md5_hash, description, sequence in results:
                            out.write(f"{md5_hash}\t{description}\n")
                            out_seq.write(f"{md5_hash}\t{sequence}\n")

        log_checkpoint(workdir, step_name)
    except Exception as e:
        print(f"Error processing FASTA file: {e}")
        raise


def write_fasta_from_md5(
    md5_annotation, md5_seq, output_path, outdir, chunk_size=500000
):
    if check_checkpoint(outdir, "write_final_fasta_gz"):
        print("Skipping write_final_fasta_gz (already completed)")
        return

    try:
        print("Loading annotation index...")
        annotation_map = {}
        with open(md5_annotation, "r") as annot_file:
            for line in annot_file:
                md5, desc = line.strip().split("\t", 1)
                annotation_map[md5] = desc

        print("Writing FASTA in chunks...")
        with gzip.open(output_path, "wt") as out_fasta, open(md5_seq, "r") as seq_file:
            for i, line in enumerate(seq_file):
                md5, seq = line.strip().split("\t")
                if md5 in annotation_map:
                    out_fasta.write(f">{annotation_map[md5]}\n{seq}\n")

                if (i + 1) % chunk_size == 0:
                    print(f"  Processed {i + 1} sequences...")
        log_checkpoint(outdir, "write_final_fasta_gz")
        print("FASTA writing complete.")

    except Exception as e:
        print(f"Error processing FASTA file: {e}")
        raise


# Execute a shell command
def run_command(cmd, outdir, step_name):
    if check_checkpoint(outdir, step_name):
        print(f"Skipping {step_name} (already completed)")
        return

    try:
        subprocess.run(cmd, shell=True, check=True)
        log_checkpoint(outdir, step_name)
    except subprocess.CalledProcessError as e:
        print(f"Command failed: {cmd}\nError: {e}")
        raise


def main():
    parser = argparse.ArgumentParser(
        description="Process UniRef and CARD to create UniCARD database"
    )
    parser.add_argument("--card", required=True, help="Path to CARDs card.json file")
    parser.add_argument(
        "--uniref", required=True, help="Path to UniRef90 fasta file, may be gz"
    )
    parser.add_argument("--outdir", required=True, help="Output directory")
    parser.add_argument(
        "--cores",
        type=int,
        default=4,
        help="Number of cores for parallel processes (default 4)",
    )
    parser.add_argument(
        "--batch",
        type=int,
        default=6000,
        help="Number of sequences processed in a batch (default 6000)",
    )
    args = parser.parse_args()

    outdir = args.outdir
    cores = args.cores
    batchsize = args.batch

    uniref_fasta = args.uniref
    card_json = args.card
    md5_annotation = os.path.join(outdir, "uniCARD_md5_annotation.tsv")
    md5_seq = os.path.join(outdir, "uniCARD_md5_seq.tsv")
    unicard_fasta = os.path.join(outdir, "uniCARD.fasta.gz")

    print("Generating CARD FASTA file...")
    run_command(f"mkdir -p {outdir}", outdir, "create output directory")
    json_to_fasta(card_json, f"{outdir}/card.fasta", outdir)

    print("Generating CARDs hierarchy json file...")
    write_card_hierarchy(card_json, outdir)

    print("Computing MD5 hashes...")
    write_md5_tables_batch(
        f"{outdir}/card.fasta",
        f"{outdir}/md5_card_annotation.tsv",
        f"{outdir}/md5_card_seq.tsv",
        outdir,
        cores,
        batchsize,
    )
    write_md5_tables_batch(
        uniref_fasta,
        f"{outdir}/md5_uniref_annotation.tsv",
        f"{outdir}/md5_uniref_seq.tsv",
        outdir,
        cores,
        batchsize,
    )

    print("Removing intermediate CARD fasta file...")
    run_command(f"rm {outdir}/card.fasta", outdir, "remove_intermediate_card")

    print("Concatenating MD5 annotation files...")
    run_command(
        f"cat {outdir}/md5_card_annotation.tsv {outdir}/md5_uniref_annotation.tsv > {outdir}/md5_annotation.tsv",
        outdir,
        "concatenate_md5_annotation",
    )

    print("Removing intermediate MD5 annotation files...")
    run_command(
        f"rm {outdir}/md5_card_annotation.tsv {outdir}/md5_uniref_annotation.tsv",
        outdir,
        "remove_intermediate_md5_annotation",
    )

    print("Concatenating MD5 sequence files...")
    run_command(
        f"cat {outdir}/md5_card_seq.tsv {outdir}/md5_uniref_seq.tsv > {outdir}/md5_seq.tsv",
        outdir,
        "concatenate_md5_sequence",
    )

    print("Removing intermediate MD5 sequence files...")
    run_command(
        f"rm {outdir}/md5_card_seq.tsv {outdir}/md5_uniref_seq.tsv",
        outdir,
        "remove_intermediate_md5_sequence",
    )

    print("Sorting and filtering unique MD5 entries...")
    run_command(
        f"sort -k1,1 {outdir}/md5_annotation.tsv > {outdir}/md5_annotation_sort.tsv",
        outdir,
        "sort_md5_annotation",
    )
    run_command(
        f"sort -k1,1 -u {outdir}/md5_annotation_sort.tsv > {md5_annotation}",
        outdir,
        "filter_for_unique_md5_annotation",
    )
    run_command(
        f"sort -k1,1 -u {outdir}/md5_seq.tsv > {md5_seq}",
        outdir,
        "filter_for_unique_md5_seq",
    )
    run_command(
        f"comm -3 {outdir}/md5_annotation_sort.tsv {md5_annotation} > {outdir}/md5_removed.tsv",
        outdir,
        "write_removed_md5_annotations",
    )

    print("Removing intermediate MD5 sequence files...")
    run_command(
        f"rm {outdir}/md5_annotation.tsv {outdir}/md5_annotation_sort.tsv {outdir}/md5_seq.tsv",
        outdir,
        "remove_intermediate_md5_files",
    )

    print("Generating final FASTA file...")
    write_fasta_from_md5(md5_annotation, md5_seq, unicard_fasta, outdir)

    print("Compressing final MD5 files...")
    run_command(f"gzip {md5_annotation} {md5_seq}", outdir, "compress_md5_files")

    print("Pipeline complete!")


if __name__ == "__main__":
    main()
