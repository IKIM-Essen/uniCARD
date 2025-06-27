import pandas as pd
import json
import sys

sys.stderr = open(snakemake.log[0], "w")

unicard_in = snakemake.input.tsv
card_drugs = snakemake.input.json
top10_out = snakemake.output.top10
besthit_out = snakemake.output.best

diamond_cols = [
    "query",
    "target",
    "%identity",
    "length",
    "#mismatches",
    "#gaps",
    "query_start",
    "query_end",
    "target_start",
    "target_end",
    "evalue",
    "bitscore",
]

# read in CARD drugs and classes json file
with open(card_drugs) as f:
    data = json.load(f)

card_df = pd.DataFrame.from_dict(data, orient="index")
card_df.index.name = "ARO_ID"
card_df = card_df.reset_index()


df_unicard = pd.read_table(unicard_in, names=diamond_cols)

## top 10 ##
# Step 1: Keep only 10 best hits per query
df_top10 = df_unicard[df_unicard.groupby("query").cumcount() < 10]
# Step 2: Keep all rows for a query **only if at least one Target contains 'CARD'**
df_top10 = df_top10[
    df_top10["query"].isin(
        df_top10[df_top10["target"].str.contains("CARD", case=False, na=False)]["query"]
    )
]
# Write top10 hits to outfile
df_top10.to_csv(top10_out, index=False)

## filter besthit CARDs
df_firsts = df_top10[df_top10.groupby("query").cumcount() < 1]
df_bests = df_firsts[
    df_firsts["query"].isin(
        df_firsts[df_firsts["target"].str.contains("CARD", case=False, na=False)][
            "query"
        ]
    )
]

# remove first hit CARD querys from df
df_firsts = df_firsts[~df_firsts["query"].isin(df_bests["query"])]

# print(f'cases to compare: {len(df_firsts)}')

df_filtered = df_top10[df_top10["query"].isin(df_firsts["query"])]

filtered_card_rows = []
for idx, row in df_firsts.iterrows():
    # get all rows with same query to compare
    compare_df = df_filtered[df_filtered["query"] == row["query"]]
    compare_df = compare_df[
        compare_df["target"].str.contains("CARD", case=False, na=False)
    ]
    # check for each row in this comparison df if the CARD entry has same values than first match
    for idx_card, row_card in compare_df.iterrows():
        if (
            row["%identity"] == row_card["%identity"]
            and row["bitscore"] == row_card["bitscore"]
        ):
            filtered_card_rows.append(row_card)
            break

filtered_card_df = pd.DataFrame(filtered_card_rows)


df_bests = pd.concat([df_bests, filtered_card_df])

# Adding contig column
df_bests.insert(1, "contig", df_top10["query"].map(lambda x: x.rsplit("_", 1)[0]))
df_bests.insert(3, "ARO_ID", df_top10["target"].map(lambda x: x.split("CARD:", 1)[-1]))

# Adding CARD drug info:
merged_df = pd.merge(df_bests, card_df, on="ARO_ID", how="left")

# Write besthits to output file
merged_df.to_csv(besthit_out, index=False)


""" TODO
## Write drug classes and ARO names abundance:
# Split semicolon-separated values into lists
card_df["classes"] = card_df["classes"].str.split("; ")


card_df["antibiotics"] = card_df["antibiotics"].str.split("; ")

# Flatten and get unique values
all_classes = pd.Series(
    [item for sublist in card_df["classes"].dropna() for item in sublist]
).unique()
all_classes.sort()
all_antibiotics = pd.Series(
    [item for sublist in card_df["antibiotics"].dropna() for item in sublist if item]
).unique()
all_aros = df_ccard_dfard["ARO_name"].unique()
all_aros.sort()
"""
