# Weight loss and dementia risk: cohorts and dietary interventions

Analysis and plotting code for the study of weight loss, incident dementia and Alzheimer's disease (AD), cognitive
decline, plasma biomarkers and brain structure in six prospective cohorts (UK Biobank, the Health and Retirement Study,
the English Longitudinal Study of Ageing, the Survey of Health, Ageing and Retirement in Europe, the China Health and
Retirement Longitudinal Study and the Singapore Chinese Health Study), and of plasma biomarkers and protein scores
during weight loss in two energy-restricted diet (ERD) studies.

## Requirements

Analyses were performed in R 4.3.1. Packages used by the scripts:

- Survival models and multiple imputation: survival, coxphf, mice, EValue, Hmisc
- Meta-analysis: metafor
- Mixed models: lme4, lmerTest
- Protein scores: glmnet, caret, riskRegression, prodlim
- Data handling: data.table
- Plotting: ggplot2, patchwork, ggseg

## Data

- UK Biobank data are available to approved researchers through the UK Biobank Access Management System
  (https://www.ukbiobank.ac.uk); this study used application 101169.
- HRS (https://hrs.isr.umich.edu), SHARE (https://share-eric.eu) and CHARLS (https://charls.pku.edu.cn) data are
  available to registered users from the study websites. ELSA data are available from the UK Data Service
  (https://ukdataservice.ac.uk).
- Data from the Singapore Chinese Health Study and the two ERD studies are available from the corresponding authors
  upon reasonable request and with approval from the study investigators.

The scripts expect the following harmonized files under `data/`:

- `cohorts/<UKB|HRS|ELSA|SHARE|CHARLS>.csv`: one row per participant with `id`; weight at the two measurements
  (`weight_1`, `weight_2`); `prevalent_disease` (dementia, depression, cardiovascular disease, diabetes or cancer by
  the second measurement; also digestive disease in UK Biobank); follow-up from the second measurement and events for
  dementia (`dementia_time`, `dementia_event`) and, in UK Biobank, HRS and ELSA, AD (`ad_time`, `ad_event`); events
  identified at the first follow-up wave (`first_wave_dementia`, `first_wave_ad`; survey cohorts); `death_time`;
  cognition at the start of follow-up (`cognition_start`); difficulty in >=1 basic activity of daily living
  (`adl_difficulty`; survey cohorts); major disease newly diagnosed early in follow-up (`new_disease_early`); the frailty
  index at the first weight measurement (`frailty_index`); `age_landmark`; `education_higher` and `ses_group`
  (subgroups); `diet_change_illness` (UK Biobank); and the covariates listed in `analysis/utils.R`
  (`COVARIATES`; `interval_years` is the interval between the weight measurements). Dementia and AD are defined as in
  the Methods.
- `cohorts/SCHS.csv`: weights at the first and third follow-up interviews, SM-MMSE scores at the third and sixth
  follow-up interviews (`cognition_start`, `cognition_end`), cognitive impairment at the sixth interview
  (`cognitive_impairment_end`) and the covariates in `SCHS_COVARIATES`.
- `cognition_long.csv`: repeated cognitive scores of HRS (`global`, 27-point scale), ELSA, SHARE and CHARLS (`memory`,
  `orientation`, `executive`), with `cohort`, `id` and `years` since the start of follow-up.
- `ukb_visits01.csv`: weight change between the baseline and first repeat visits, with outcomes from the repeat visit
  and baseline covariates.
- `ukb_negative_controls.csv`: benign skin neoplasms and glaucoma (`outcome`, `id`, `time`, `event`, `prevalent`).
- `ukb_biomarkers.csv`: plasma NfL, GFAP, pTau181, amyloid-beta 40 and 42 at the imaging visit, baseline creatinine
  (umol/L) and cystatin C (mg/L), and `female`.
- `ukb_brain.csv`: `imaging_centre`, the volumetric scaling factor (`scaling_factor`), 98 FreeSurfer regional volumes
  (`volume_<region>_<left|right>`, named as in the ggseg dk and aseg atlases) and regional cortical thickness
  (`thickness_<region>_<left|right>`).
- `ukb_proteomics.csv`: baseline Olink Explore 3072 NPX values after quality control and imputation, one column per
  protein named by gene symbol; `ukb_protein_outcomes.csv`: AD and cardiometabolic disease (first of type 2 diabetes,
  coronary heart disease or stroke) from baseline (`ad_time`, `ad_event`, `cmd_time`, `cmd_event`) and baseline
  covariates; `candidate_proteins.txt`: the 419 proteins measured in UK Biobank and in both interventions.
- `erd_visits.csv`: `study` (1 or 2), `id`, `visit` (weeks), weight, age, sex (1 = male), diet group, BMI and clinical
  measures; `erd_proteins.csv`: mass-spectrometry intensities at each visit, one column per protein named by gene
  symbol; `erd1_biomarkers.csv`: plasma biomarkers at weeks 0 and 24 in ERD study 1 with APOE genotype.

## Running the code

Run the scripts from the repository root in the following order; results are written to `results/` and figures to
`figures/`.

1. `analysis/00_cohort_data.R`
2. `analysis/Figure2_dementia_cognition.R`
3. `analysis/Figure3_robustness.R`
4. `analysis/Figure4_ukb_biology.R`
5. `analysis/protein_scores.R`
6. `analysis/Figure5_interventions.R`
7. `plotting/Figure2.R` to `plotting/Figure5.R` and `plotting/FigureS1.R`

Shared settings (number of imputations, weight-change cut-offs, bootstrap samples, random seed and model covariates)
are set at the top of `analysis/utils.R`. Parallel steps use at most `N_CORES` workers.

## Repository structure

```
analysis/
  utils.R                          Shared settings; weight-change exposures; multiple imputation and Rubin's rules;
                                   cohort-specific Firth Cox models; one-stage Cox models stratified by cohort with
                                   cohort-specific covariates; pooled Wald tests; random-effects meta-analysis
  00_cohort_data.R                 Analytic samples of the cohorts; imputation of covariates
  Figure2_dementia_cognition.R     Hazard ratios for dementia and AD (one-stage, cohort-specific, meta-analysis;
                                   Supplementary Tables 1-4); heterogeneity; restricted cubic splines (Supplementary
                                   Table 5); standardized cumulative incidence (Supplementary Table 6); cognitive
                                   trajectories (Supplementary Table 7)
  Figure3_robustness.R             Reverse causation and health status; Fine-Gray models; follow-up periods; baseline
                                   BMI; annual and measured weight change; subgroups and region; E-values; UK Biobank
                                   analyses and negative controls (Supplementary Tables 8-9)
  Figure4_ukb_biology.R            Plasma biomarkers, hippocampal volume, AD-signature cortical thickness and 98
                                   regional volumes in UK Biobank (Supplementary Tables 10-11)
  protein_scores.R                 AD and cardiometabolic disease protein scores: two-step selection, 10-fold
                                   cross-validation, discrimination and final weights (Supplementary Table 15)
  Figure5_interventions.R          Protein processing and scores in the ERD studies; changes over visits; within-person
                                   associations, protein contributions, random scores and leave-one-out analyses;
                                   plasma biomarkers and hemodilution in ERD study 1 (Supplementary Tables 12-14, 16-18)
plotting/
  plot_utils.R                     Palette, theme and forest panels
  Figure2.R ... Figure5.R          Figures 2-5
  FigureS1.R                       Supplementary Figure 1
```

Figure 1 (study design) and Supplementary Figure 2 (participant flow) were drawn manually. The plotting scripts draw
the content of each panel; the final panel arrangement and styling were edited manually.
