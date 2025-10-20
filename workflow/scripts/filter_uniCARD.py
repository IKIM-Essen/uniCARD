import pandas as pd
import json
import sys

sys.stderr = open(snakemake.log[0], "w")

unicard_in = snakemake.input.tsv
card_drugs = snakemake.input.json
top10_out = snakemake.output.top10
besthit_out = snakemake.output.best

WT_PREFIX = "WT_CARD:"
CARD_PREFIX = "CARD:"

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

# Step 2: Keep all rows for a query **only if at least one Target starts with CARD_PREFIX,
# so wild-type CARD entries are not kept (starting with WT_PREFIX)
df_top10 = df_top10[
    df_top10["query"].isin(
        df_top10[df_top10["target"].str.startswith(CARD_PREFIX)]["query"]
    )
]
# Write top10 hits to outfile
df_top10.to_csv(top10_out, index=False)

## filter besthit CARD entries

# filter for the first row per query
df_firsts = df_top10[df_top10.groupby("query").cumcount() < 1]
# 1. check if best hit is CARD wild-type -> remove from df
df_firsts_reduced = df_firsts[
    ~df_firsts["query"].isin(
        df_firsts[df_firsts["target"].str.startswith(WT_PREFIX)]["query"]
    )
]
# 2. from remaining save those, which are CARD hits
df_bests = df_firsts_reduced[
    df_firsts_reduced["query"].isin(
        df_firsts_reduced[df_firsts_reduced["target"].str.startswith(CARD_PREFIX)][
            "query"
        ]
    )
]

# remove first hit CARD queries from first row per query df
df_firsts_remaining = df_firsts_reduced[
    ~df_firsts_reduced["query"].isin(df_bests["query"])
]

df_filtered = df_top10[df_top10["query"].isin(df_firsts_remaining["query"])]

filtered_card_rows = []
# go through all remaining best hits and compare to CARD hits
for idx, row in df_firsts_remaining.iterrows():
    # get all rows with same query to compare
    compare_df = df_filtered[df_filtered["query"] == row["query"]]
    compare_df = compare_df[compare_df["target"].str.startswith(CARD_PREFIX)]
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
# extract ARO_ID, for variants it's eg 'CARD:3003394_snp_R123S'
df_bests.insert(
    3,
    "ARO_ID",
    df_top10["target"].map(lambda x: x.split(CARD_PREFIX, 1)[-1].split("_", 1)[0]),
)

# Adding CARD drug info:
merged_df = pd.merge(df_bests, card_df, on="ARO_ID", how="left")

# Write besthits to output file
merged_df.to_csv(besthit_out, index=False)
