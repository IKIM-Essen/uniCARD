# %% [markdown]
# Notebook to filter diamond output from new CARD-uniprot DB
# filter for the 3 best hits and then if a CARD hit is in 

# %%
import pandas as pd
import json

# %%

cols = ['query','target','%identity','length','#mismatches','#gaps','query_start','query_end','target_start','target_end','evalue','bitscore']
df = pd.read_table('test_new_ARG/CARD_new/109_out.tsv',names=cols)
df_filtered = df[df.groupby('query').cumcount() < 3]

# Step 2: Keep all 3 rows for a query **only if at least one Target contains 'CARD'**
df_final = df_filtered[df_filtered['query'].isin(
    df_filtered[df_filtered['target'].str.contains('CARD', case=False, na=False)]['query']
)]
df_CARD = df_filtered[df_filtered['target'].str.contains('CARD', na=False)]
#df_CARD = df_CARD[df_CARD.groupby('query').cumcount() < 1]
print(len(df_final))
df_final.to_csv('/local/work/josefa/metagenomics_res/test_new_ARG/CARD_new/109_CARD_top3.csv')

# %%
cols = ['query','target','%identity','length','#mismatches','#gaps','query_start','query_end','target_start','target_end','evalue','bitscore']
df = pd.read_table('test_new_ARG/CARD_new/109_out.tsv',names=cols)
df_filtered = df[df.groupby('query').cumcount() < 3]

# Step 2: Add a "Position" column (1st, 2nd, 3rd match)
df_filtered['Position'] = df_filtered.groupby('query').cumcount() + 1  # 1-based index

# Step 3: Count occurrences of 'CARD' at each position
card_counts = df_filtered[df_filtered['target'].str.contains('CARD', case=False, na=False)]['Position'].value_counts().sort_index()

# Step 2: Check if all 3 entries in a query contain 'CARD'
triplet_counts = df_filtered.groupby('query')['target'].apply(lambda x: all(x.str.contains('CARD', case=False, na=False)))

# Step 3: Count how many triplets are fully "CARD"
num_full_card_triplets = triplet_counts.sum()  # Sum of True values

print(card_counts)
print(num_full_card_triplets)

# %% [markdown]
# read in CARD RGI 

# %%
def add_filter_columns_to_df(txt_path, path_to_json):
    df= pd.read_table(txt_path,index_col="ORF_ID")
    cols=["Best_Hit_ARO","Best_Identities","Drug Class","Antibiotic","Resistance Mechanism","AMR Gene Family","ARO"]

    df_red=df[cols]
    #df_red.loc[:,'Contig'] = df_red['Contig'].map(lambda x: x.rsplit('_', 1)[0])
    '''
    with open(path_to_json, 'r') as f:
        data = json.load(f)
    '''
    cov_dict={}
    for orfid in df.index.to_list():
        '''reference_id=df.at[orfid,"ID"]

        #extract hit start and end from json
        hit_start= data[orfid][reference_id]["hit_start"]
        hit_end= data[orfid][reference_id]["hit_end"]
        #calculate hit length on aminoacids
        hit_len = (hit_end-hit_start)/3
        if (hit_end-hit_start)%3 != 0:
            print(f'suspicious hit_len, non divisible with 3')

        #extract reference (aminoacids) length from json
        target_str = data[orfid][reference_id]["sequence_from_broadstreet"]
        target_len = len(target_str)

        #calculate coverage
        coverage=round(((hit_len/target_len)*100),2)

        if coverage > 100:
            print(f'suspicious coverage above 100%')
        '''
        cov_dict[orfid]=df.at[orfid,"Percentage Length of Reference Sequence"]

    df_red.insert(2, '%identity', df_red.pop('Best_Identities'))
    df_red.insert(3, '%coverage', df_red.index.map(cov_dict))

    return(df_red)

def filter_df(df,min_identity, min_coverage):
    # Apply filter conditions for coverage and identity
    df_filt = df[df['%identity'] >= min_identity]
    df_filt = df_filt[df_filt['%coverage'] >= min_coverage]

    # sort ARGs by %coverage and %identity
    df_filt=df_filt.sort_values(["%coverage","%identity"], ascending=[False,False])

    return(df_filt)

# %%
#['102','109','115']
all_summary = {}
for sample in ['13','62','66','91','102','109','115','120','129','167','169','265','281']:
    sample_sum=[]

    cols = ['query','target','%identity','length','#mismatches','#gaps','query_start','query_end','target_start','target_end','evalue','bitscore']
    df = pd.read_table(f'test_new_ARG/CARD_new/{sample}_out.tsv',names=cols)

    df_filtered = df[df.groupby('query').cumcount() < 3]
    df_CARD = df_filtered[df_filtered['target'].str.contains('CARD', na=False)]
    df_CARD = df_CARD[df_CARD.groupby('query').cumcount() < 1]
    sample_sum.append(len(df_CARD))

    df_filtered = df[df.groupby('query').cumcount() < 2]
    df_CARD = df_filtered[df_filtered['target'].str.contains('CARD', na=False)]
    df_CARD = df_CARD[df_CARD.groupby('query').cumcount() < 1]
    sample_sum.append(len(df_CARD))

    df_filtered = df[df.groupby('query').cumcount() < 1]
    df_CARD = df_filtered[df_filtered['target'].str.contains('CARD', na=False)]
    df_CARD = df_CARD[df_CARD.groupby('query').cumcount() < 1]
    sample_sum.append(len(df_CARD))

    in_txt = f'/local/work/josefa/metagenomics_res/test_new_ARG/rgi/{sample}.txt'
    in_json = f'/local/work/josefa/metagenomics_res/test_new_ARG/rgi/{sample}.json'
    df_rgi = add_filter_columns_to_df(in_txt,in_json)
    sample_sum.append(len(df_rgi))

    # min coverage and identity of 50
    df_rgi_filt50 = filter_df(df_rgi,50,50)
    sample_sum.append(len(df_rgi_filt50))

    # min coverage and identity of 80
    df_rgi_filt80 = filter_df(df_rgi,80,80)
    sample_sum.append(len(df_rgi_filt80))

    all_summary[sample]=sample_sum

df_all = pd.DataFrame.from_dict(all_summary,orient='index',columns=['#ARGs newDB top3','#ARGs newDB top2','#ARGs newDB top1','#ARGs CARD','#ARGs CARD50','#ARGs CARD80'])
df_all.index.name = 'sample'
df_all.to_csv('test_new_ARG/ARGs_newDB_all.csv')
df_all


