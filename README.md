# NSCLC organ volumetrics analysis

Core analysis scripts for the NSCLC organ volumetrics study. Run the scripts from the repository root after supplying the inputs and study settings.

## 1. Organ segmentation and volume measurement

[segment.py](01_segmentation/segment.py) runs nnU-Net v2.6.2 on prepared CT NIfTI files using the [official TotalSegmentator v2.0.0 Dataset291 weights](https://github.com/wasserth/TotalSegmentator/releases/tag/v2.0.0-weights) (`3d_fullres`, fold 0). [measure_volumes.py](01_segmentation/measure_volumes.py) calculates organ volumes in cm³ from the masks. Install the [Python dependencies](01_segmentation/requirements.txt) and complete [segmentation.yaml](01_segmentation/segmentation.yaml).

## 2. Clinical analysis

[clinical.py](02_clinical/clinical.py) performs propensity score matching, Kaplan–Meier analysis, Cox regression and subgroup analysis. Multivariable Cox models are stratified by study center. Install the [Python dependencies](02_clinical/requirements.txt), complete [study.yaml](02_clinical/study.yaml) and follow the [X-tile instructions](02_clinical/XTILE.md) for clinical cutoffs.

## 3. Bulk RNA-seq analysis

[filter_and_combat.R](03_bulk_rna/filter_and_combat.R) filters low-expression genes and applies ComBat batch correction, and [transcriptomics.R](03_bulk_rna/transcriptomics.R) runs differential expression, gene set enrichment and immune infiltration scoring. Public-cohort samples are split into Small and Large groups separately at the median raw volume of the spleen, right adrenal gland and left adrenal gland. Use [install_r.R](03_bulk_rna/install_r.R) with R 4.3.1 and set the inputs in [filter_combat.yaml](03_bulk_rna/filter_combat.yaml) and [rna.yaml](03_bulk_rna/rna.yaml).

## 4. Figure generation

[clinical_figures.py](04_figures/clinical_figures.py) plots the saved clinical results. The [RNA plotting script](04_figures/reproduce_transcriptomic_figures.R) uses saved analysis outputs and [figure_panels.yaml](04_figures/figure_panels.yaml) to generate Figure 5 and Supplementary Figure 8.
