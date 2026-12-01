# NSCLC organ volumetrics analysis

The repository contains the core study scripts in four numbered sections. Run the commands from the repository root after supplying the inputs and completing the settings required by each section. The shipped configurations contain placeholders for study-specific settings that must be taken from the analysis records to reproduce the manuscript.

## 1. Organ segmentation and volume measurement

Run nnU-Net v2.6.2 in a dedicated Python 3.11 environment. Install the applicable PyTorch build, then run `python -m pip install -r 01_segmentation/requirements.txt`. Download the official TotalSegmentator v2.0.0 Dataset291 organ weights (`Dataset291_TotalSegmentator_part1_organs_1559subj.zip`) and extract them. Set `model_dir` to the `3d_fullres` model configuration directory that contains `dataset.json`, `plans.json` and `fold_0/checkpoint_final.pth`. The study used the released checkpoint directly for inference.

Supply externally prepared single-channel NIfTI files named `<case_id>_0000.nii.gz`. The prepared CTs in the study were resampled to 1 mm spacing in each direction. Enter the verified checkpoint SHA-256 and recorded inference settings in [segmentation.yaml](01_segmentation/segmentation.yaml). nnU-Net applies the model's built-in inference preprocessing and exports masks to the prepared CT grid. The segmentation script checks the exported mask grid against the corresponding prepared CT.

~~~bash
python 01_segmentation/segment.py --config 01_segmentation/segmentation.yaml
python 01_segmentation/measure_volumes.py --masks outputs/segmentation/predictions --labels outputs/segmentation/organ_labels.json --prepared-images inputs/imaging/prepared --out outputs/segmentation/PRIVATE_organ_volumes.csv
~~~

Measurement uses the NIfTI affine to convert label voxel counts to cm³. Empty organ masks are marked NA. Use the volume table to prepare the approved clinical and RNA inputs outside the scripts. The upstream weights are available from the [TotalSegmentator release](https://github.com/wasserth/TotalSegmentator/releases/tag/v2.0.0-weights).

## 2. Clinical analysis

Use Python 3.13 with `python -m pip install -r 02_clinical/requirements.txt`. Provide the approved data in the [cohort schema](02_clinical/cohort_template.csv). OS and PFS are recorded in months with event codes 1 for event and 0 for censored. The script calculates BSA and the seven volume/BSA indices from the raw input volumes.

~~~bash
python 02_clinical/clinical.py --config 02_clinical/study.yaml --stage prepare
python 02_clinical/clinical.py --config 02_clinical/study.yaml --stage all
~~~

Between these commands, run [X-tile 4.2.1](02_clinical/XTILE.md) on the WHUH OS exports and fill the [cutoff template](02_clinical/cutoffs_template.csv). Enter the archived matching distance scale, order and analysis scopes in [study.yaml](02_clinical/study.yaml). The analysis produces 1:1 PSM and balance summaries, Kaplan–Meier estimates, log-rank tests, Cox models and subgroup HRs. **Multivariable Cox models are stratified by study center.** KM curves and their two-group log-rank tests are calculated separately for the derivation and validation populations.

## 3. Bulk RNA-seq analysis

Use R 4.3.1 with Bioconductor 3.18. Supply the already harmonized expression table on the log2(TPM+1) scale with a `gene_id` column, one row per common human gene symbol and one column per sample. In the [sample schema](03_bulk_rna/expression_samples_template.csv), label each RNA source separately (TCGA_LUAD, TCGA_LUSC, CPTAC_LUAD, CPTAC_LSCC, GSE103584), and give its cohort label (TCGA, CPTAC or GEO). Record the original filter population using `use_for_filter=1`, including the TCGA samples used before primary-tumor selection, CPTAC tumor samples and the GEO screening samples. Set `include_in_analysis=1` for the final CT–RNA cases. Histology is required for the included cases. This input convention preserves the source-specific filter denominator.

~~~bash
Rscript 03_bulk_rna/install_r.R
Rscript 03_bulk_rna/filter_and_combat.R 03_bulk_rna/filter_combat.yaml
Rscript 03_bulk_rna/transcriptomics.R 03_bulk_rna/rna.yaml
~~~

The first analysis script retains genes positive in strictly more than 50% of the filtering samples in each source. It then runs parametric ComBat using cohort as batch and retaining histology. The second uses the [raw volume schema](03_bulk_rna/organ_volumes_template.csv) to calculate separate pooled public-cohort medians for SPV, RAGV and LAGV. Volumes above each organ's median enter Large. Ties and lower volumes enter Small. It saves cutoffs, membership and group counts, then runs limma, Hallmark and GO:BP GSEA, and TISIDB TIL ssGSEA. Exact GMT files, settings, seeds, effect sizes and multiplicity adjustments are specified or recorded by [rna.yaml](03_bulk_rna/rna.yaml) and the output tables.

The public configurations leave dataset-specific count checks off by default. To audit a previously analyzed dataset, set its verified cohort sizes, matched-pair count, gene count or eligible pathway counts in a separate configuration. The scripts derive these quantities from the inputs.

## 4. Figure generation

~~~bash
python -m pip install -r 04_figures/requirements.txt
python 04_figures/clinical_figures.py --input outputs/clinical --out outputs/figures/clinical
Rscript 04_figures/reproduce_transcriptomic_figures.R 04_figures/figure_panels.yaml
~~~

The plotting scripts read saved statistics. Clinical outputs include the PSM balance and distribution plots, continuous Cox plots, KM curves and subgroup forest plots. The R script writes Figure 5 and Supplementary Figure 8 as PDF and PNG. Confirm the figure pathway IDs in [figure_panels.yaml](04_figures/figure_panels.yaml). Figure 5 uses nominal P values for stars as specified, and the exported panel statistics include BH q values.

Keep input data, individual-level outputs and model files outside Git history. The study configuration, exact analysis inputs and archived model settings govern numerical reproduction.
