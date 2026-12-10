# SL-ASD-Developmental

Analysis code for a manuscript on **auditory statistical learning (SL) in autistic and neurotypical (NT) children and adults**, and how SL relates to language skills.

The project (internally "MOLA") combines two samples:

| Study | Age group | NT | ASD | Language measure |
|---|---|---|---|---|
| **BLAST** / **SPOLI** | Children (≈5–12 y) | 21 | 19 | RSR1 standard score |
| **CALLS** | Adults | 36 | 24 | Woodcock-Johnson fluency |

Counts are from `calls_blast_sl_beh.csv` before any exclusions (e.g., the hit-rate filter in the offline analyses).

## Task

Participants completed a web-based (Gorilla) auditory SL task built on syllable triplets:

- **Familiarization (online learning):** participants listen to a continuous stream and press a key when they hear a target syllable. Learning is indexed by the **scaled RT slope** (z-scored RT regressed on target trial number, 48 target trials). A more negative slope means faster responses as the structure is learned.
- **Test (offline learning):** a two-alternative forced-choice (2AFC) task between triplets and foils. Accuracy is split into **attended (target)** and **unattended (nontarget)** triplets. Chance is 0.5.

## Repository contents

### Main analysis
| File | Purpose |
|---|---|
| `Manuscript Script.Rmd` | Main manuscript analyses: Table 1 (demographics), online learning (Fig. 3A/B, Table 2A), offline 2AFC (Fig. 3C/D, Table 2B), attention effects (Fig. 6), language → SL (Table 3), SL → language (Table 4). Age group × diagnosis models with `emmeans` follow-ups. |
| `calls_blast_sl_beh.csv` | Participant-level summary data (one row per participant, 100 rows): demographics, standardized assessments, and SL outcomes. Input to the manuscript script. |

### Data cleaning (Gorilla → participant-level)
| File | Purpose |
|---|---|
| `gorilla_sl_cleaning_script.Rmd` | Merges raw Gorilla exports into `Mola_calls_ssl_raw.csv`, then computes RT slope, mean RT, hit rate, d′/A′, and 2AFC accuracy. |
| `gorilla_cleaning_calls.Rmd` | Same pipeline, starting from the merged `Mola_calls_ssl_raw.csv` (CALLS SSL task). |
| `Mola_calls_ssl_raw.csv` | Raw trial-level Gorilla export (~100 MB). |

### Supplementary / exploratory
| File | Purpose |
|---|---|
| `MOLA Analyses.R` | Earlier version of the BLAST/CALLS analyses, including bar plots and Cohen's d. |
| `Acc_by_trial.R` | Trial-by-trial 2AFC accuracy with a binomial mixed model (`lme4::glmer`). |
| `Untitled.Rmd` | BLAST data prep and propensity-score matching (`MatchIt`) into ASD-LI, ASD-NLI, and TD groups. |
| `corpora_analysis_code.Rmd` | Triplet-level accuracy correlated with corpus statistics (BP_sum, ND_mean). |
| `WD_2025.Rmd` | Separate Word Detectives 2025 project: correlations between SL accuracy, PLV, and assessments. Not part of the manuscript. |
| `Blast Data.Rproj` | RStudio project file. |

## Key variables (`calls_blast_sl_beh.csv`)

| Column | Description |
|---|---|
| `ID` | Participant ID (`blast_*`, `spoli_*` = children; `CALLS*` = adults) |
| `group` | `ASD` or `NT` (some older files use `TD`) |
| `Age_Group`, `age_numeric` | `Child`/`Adult`; age in years |
| `rsr1_std`, `scq_total` | Child reading (RSR1) and Social Communication Questionnaire |
| `wj_fluency`, `kbit_std` | WJ fluency and KBIT standard scores |
| `scaled_rt_slope`, `mean_rt`, `hit_rate` | Familiarization (online) measures |
| `subj_corr`, `target`, `nontarget` | 2AFC accuracy: overall, attended, unattended |
| `distance`, `weights`, `subclass` | `MatchIt` matching output |

Adult-only measures used in Table 1 (`cati_total`, `celf_fs`) are referenced in the script but are **not** in this CSV.

## Requirements

R (≥ 4.2) and:

```r
install.packages(c(
  "dplyr", "tidyr", "tidyverse", "ggplot2", "stringr", "readr", "data.table",
  "emmeans", "patchwork", "broom", "knitr", "kableExtra", "here",
  "lme4", "MatchIt", "psycho", "ppcor", "gridExtra"
))
```

## Running

1. Open `Blast Data.Rproj` in RStudio.
2. (Optional) Regenerate participant-level measures from raw data with the Gorilla cleaning scripts.
3. Knit `Manuscript Script.Rmd`.

## Status / known issues

The current commit says: *"Added all basic analyses. Figure code has not been included yet."* Before `Manuscript Script.Rmd` will knit from a clean session:

- **Undefined objects.** The script uses `blast_data`, `data`, `mola_data`, `adult_data_scaled`, `child_model1.0`, `attended`, and `unattended`, but never creates them. Only `all_data`, `child_data`, and `adult_data` are defined.
- **Missing files.** `here("data", "calls-ASD_t2l-NT.csv")` is not in the repo, and `library(here)` is never loaded.
- **Hard-coded paths.** Most supplementary scripts read from `/Users/ciriello.a/...` or a network volume. Switch to relative or `here()` paths.
- **Group labels.** `TD` and `NT` are both used, so some filters (e.g., `group == "TD"`) return empty vectors.
- **Duplicate chunk labels.** Labels such as `- children`, `- adults`, and `- age group x diagnosis` repeat, and knitr stops on duplicates.
- **Figures.** The Figure 3, 5, and 6 chunks are empty.

## Data privacy

These files contain individual-level data from autistic and neurotypical participants, including minors: diagnosis, age, and clinical/cognitive scores. `Mola_calls_ssl_raw.csv` also includes Gorilla private IDs, timestamps, and device/browser metadata. Before making this repository public, check your IRB protocol and data-use agreements. Consider removing raw data from the git history and sharing de-identified data through a controlled repository (e.g., OSF or NDA).

## Author

Anna Ciriello
