# UniCARD – Manuscript Analysis and Supplementary Material

This directory contains the analysis notebooks, numerical results, figures, and supplementary material associated with the UniCARD manuscript. The analyses include the comparison of UniCARD with CARD/RGI and DeepARG, genotype–phenotype concordance across 436 bacterial isolates, and ARG detection in wastewater metagenomes.

## Analysis notebooks

| File                                   | Description                                                                                                                                                                                                                         |
| -------------------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `unicard_analysis.ipynb`               | Main analysis notebook for the isolate benchmark, metagenomic comparisons, and generation of the main manuscript figures and selected supplementary figures.                                                                        |
| `unicard_supplementary_analysis.ipynb` | Additional analyses, including paired bootstrap comparisons, internal validation of the top-window parameter, absolute alignment threshold evaluation, phenotype interpretation sensitivity, and metagenomic threshold sensitivity. |

## Input and reference data

| File                                             | Description                                                                                                                                   |
| ------------------------------------------------ | --------------------------------------------------------------------------------------------------------------------------------------------- |
| `vitek_ii_cleaned_interpreted_01_26_reduced.csv` | Processed Vitek 2 antimicrobial susceptibility data and species information for the bacterial isolates included in the benchmark.             |
| `isolate_comparison_with_vitek.csv`              | Combined genotypic resistance predictions and phenotypic susceptibility results used for the statistical evaluation of the isolate benchmark. |
| `mg_samples.csv`                                 | Sample information for the wastewater metagenomes included in the analysis.                                                                   |
| `database_checksums.md5`                         | MD5 checksums of the reference database files used in this study, enabling integrity verification and supporting reproducibility.             |

## Analysis results

The `analysis_results/` directory contains the numerical results underlying the manuscript analyses.

### Isolate benchmark

| File                                          | Description                                                                                                                                  |
| --------------------------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------- |
| `category_per_antibiotic.csv`                 | Distribution of antimicrobial susceptibility categories for each antibiotic included in the isolate benchmark.                               |
| `classification_results_all.csv`              | Classification outcomes (TP, TN, FP, FN) for individual isolate–antibiotic combinations across CARD/RGI and both UniCARD decision functions. |
| `isolate_metrics.csv`                         | Genotype–phenotype concordance accuracy, precision and recall calculated for individual bacterial isolates.                                  |
| `isolate_performance_changes_per_species.csv` | Species-specific summary of isolates with improved, unchanged, or reduced classification accuracy, precision and recall.                     |
| `metrics_all.csv`                             | Overall genotype–phenotype concordance metrics for CARD/RGI, UniCARD best-hit, and UniCARD top-window.                                       |
| `metrics_per_antbiotic_all.csv`               | Antibiotic-specific genotype–phenotype concordance metrics for all three methods.                                                            |
| `metrics_per_sample_all.csv`                  | Isolate-specific genotype–phenotype concordance metrics for all three methods.                                                               |
| `resistance_0.0025.csv`                       | Binary genotypic resistance predictions obtained using a 0.25% top-window threshold.                                                         |
| `resistance_0.005.csv`                        | Binary genotypic resistance predictions obtained using a 0.5% top-window threshold.                                                          |
| `resistance_0.02.csv`                         | Binary genotypic resistance predictions obtained using a 2% top-window threshold.                                                            |
| `resistance_0.05.csv`                         | Binary genotypic resistance predictions obtained using a 5% top-window threshold.                                                            |
| `resistance_CARD.csv`                         | Binary genotypic resistance predictions derived from CARD/RGI annotations.                                                                   |
| `resistance_uniCARD_bh.csv`                   | Binary genotypic resistance predictions derived from the UniCARD best-hit decision function.                                                 |
| `resistance_uniCARD_tw.csv`                   | Binary genotypic resistance predictions derived from the UniCARD top-window decision function.                                               |
| `top_window_threshold_test.csv`               | Benchmark performance across different relative identity and bitscore windows of the UniCARD top-window decision function.                   |

### Wastewater metagenome analysis

| File                                            | Description                                                                                            |
| ----------------------------------------------- | ------------------------------------------------------------------------------------------------------ |
| `mg_ARGs_antibiotics_classes_all.csv`           | Combined ARG, antibiotic, and drug-class annotations across the wastewater metagenomes.                |
| `mg_ARGs_antibiotics_classes_per_sample.csv`    | Sample-specific summary of ARG, antibiotic, and drug-class annotations.                                |
| `mg_UniCARD_CARD_number_ARGs_per_sample.csv`    | Comparison of ARG detection counts between UniCARD and CARD/RGI for individual wastewater metagenomes. |
| `mg_UniCARD_DeepARG_betalactam_number_ARGs.csv` | Comparison of beta-lactam resistance annotations between UniCARD and DeepARG.                          |
| `mg_UniCARD_DeepARG_number_ARGs.csv`            | Comparison of ARG detection counts between UniCARD and DeepARG in the selected wastewater metagenomes. |

## Manuscript figures

The `plots/` directory contains figures associated with the main manuscript.

| File                                        | Description                                                                                                                                                |
| ------------------------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `isolate_performance.pdf`                   | Overall genotype–phenotype concordance of CARD/RGI and both UniCARD decision functions, including confidence intervals and additional performance metrics. |
| `mg_UniCARD_CARD_number_ARGs.pdf`           | Comparison of ARG detection between UniCARD and CARD/RGI across wastewater metagenomes.                                                                    |
| `mg_deeparg_betalactam.pdf`                 | Comparison of beta-lactam resistance annotations obtained using UniCARD and DeepARG.                                                                       |
| `mg_venn_UniCARD_vs_CARD.pdf`               | Overlap and differences between ARG annotations obtained using UniCARD and CARD/RGI.                                                                       |
| `performance_change_counts_per_species.pdf` | Species-specific distribution of isolates with improved, unchanged, or reduced classification accuracy.                                                    |

## Supplementary material

The `supplementary/` directory contains the supplementary datasets, figures, and numerical results underlying the supplementary tables referenced in the manuscript.

### Supplementary datasets

| File                                         | Description                                                                                                                                          |
| -------------------------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------- |
| `Data_S1_ARO_antibiotic_mapping.csv`         | Mapping of Antibiotic Resistance Ontology (ARO) annotations to individual antibiotics used to derive genotypic resistance predictions.               |
| `Data_S2_confusion_counts.csv`               | Species- and antibiotic-specific confusion matrix counts for CARD/RGI, UniCARD best-hit, and UniCARD top-window.                                     |
| `Data_S3_CARD_exclusive_mapping.csv`         | CARD/RGI-exclusive ARO annotations and corresponding alternative UniCARD annotations.                                                                |
| `Data_S4_P_aeruginosa_contig_comparison.csv` | Comparison of UniCARD and DeepARG annotations on contigs classified as *Pseudomonas aeruginosa*, including additional Kaiju classification evidence. |

### Supplementary figures

| File                                   | Description                                                                                                                                                                                                 |
| -------------------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `Figure_S1_confusion_counts.pdf`       | Confusion matrix counts for the isolate benchmark across all three methods.                                                                                                                                 |
| `Figure_S2_window_sensitivity.pdf`     | Effect of different relative identity and bitscore windows on genotype–phenotype concordance.                                                                                                               |
| `Figure_S3_antibiotic_performance.pdf` | Antibiotic-specific genotype–phenotype concordance metrics across the three methods.                                                                                                                        |
| `Figure_S4_isolate_accuracy.pdf`       | Comparison of isolate-level classification accuracy across methods and bacterial species.                                                                                                                   |
| `Figure_S5_absolute_thresholds.pdf`    | Distribution of sequence identity and reference coverage of UniCARD annotations and the effect of additional absolute alignment thresholds on balanced accuracy and Matthews correlation coefficient (MCC). |

### Supplementary tables

| File                                     | Description                                                                                                                                                                         |
| ---------------------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `Table_S1_paired_bootstrap.csv`          | Paired differences in genotype–phenotype concordance metrics between methods, with 95% confidence intervals obtained through species-stratified isolate-level bootstrap resampling. |
| `Table_S2_internal_validation.csv`       | Internal validation of the top-window parameter using repeated species-stratified training/test splits, with parameter selection performed on the training data.                    |
| `Table_S3_absolute_thresholds.csv`       | Genotype–phenotype concordance metrics for different combinations of minimum sequence identity and reference coverage thresholds.                                                   |
| `Table_S4_phenotype_sensitivity.csv`     | Sensitivity analysis evaluating the effect of alternative interpretations of the intermediate antimicrobial susceptibility category (S vs. I/R, S/I vs. R, and exclusion of I).     |
| `Table_S5_metagenomic_thresholds.csv`    | Effect of additional absolute sequence identity and reference coverage thresholds on ARG detection in wastewater metagenomes.                                                       |
| `Table_S6_representative_validation.csv` | Detailed alignment statistics, ORF characteristics, BLASTp results, and manual assessment of twelve representative UniCARD-exclusive annotations.                                   |
| `Table_S7_PAU1_alignment.csv`            | Alignment characteristics and additional taxonomic classification evidence for PAU-1-associated sequences detected in wastewater metagenomes.                                       |

