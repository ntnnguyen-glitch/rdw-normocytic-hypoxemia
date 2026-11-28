# Red cell distribution width and in-hospital mortality in hypoxemia with normal MCV

R code for the analyses reported in "Red Cell Distribution Width and In-Hospital Mortality in Hypoxemia with Normal Mean Corpuscular Volume" (submitted to Clinical Laboratory).

The study uses two de-identified critical care databases, analyzed separately:

- MIMIC-IV v3.1 (https://physionet.org/content/mimiciv/3.1/)
- eICU Collaborative Research Database v2.0 (https://physionet.org/content/eicu-crd/2.0/)

Both require credentialed access through PhysioNet. No patient-level data are included in this repository.

## Cohort in brief

Adults (one ICU stay per patient) whose first complete arterial blood gas within 24 h of ICU admission showed PaO2 < 80 mmHg, with MCV 80-100 fL and RDW-CV measured within 120 min of that gas. Exposure: RDW-CV per 2 percentage points (and < 14%, 14 to < 16%, >= 16%). Primary outcome: in-hospital death. Secondary outcome: death in the index ICU stay.

## Requirements

R 4.6.1 with DBI 1.3.0, duckdb 2.0.0, sandwich 3.1-3, mice 3.19.0, survival 3.8-6, ggplot2 4.0.4, patchwork 1.3.2 and ragg 1.5.2 (splines and survival ship with R); JPG figures use the cairo graphics device and TIFF figures use ragg.

```r
install.packages(c("DBI", "duckdb", "sandwich", "mice", "ggplot2", "patchwork", "ragg"))
```

## Running

```
Rscript run_all.R /path/to/mimic-iv-3.1 /path/to/eicu-crd-2.0 /path/to/private /path/to/output
```

`/path/to/mimic-iv-3.1` must contain the original `hosp/` and `icu/` folders with `.csv.gz` files (including `icu/outputevents`); `/path/to/eicu-crd-2.0` must contain the original `.csv.gz` tables. Patient-level extracts are written to the private folder only. The output folder receives aggregate CSV files, figures and formatted tables.

## Scripts

| Script | Content |
|---|---|
| `R/00_charlson.R` | Charlson comorbidity index (Quan coding) and diagnosis groups from ICD-9-CM/ICD-10-CM codes for MIMIC-IV |
| `R/01_extract.R` | Cohort construction, index arterial gas, paired laboratory values, transfusion and unit checks |
| `R/02_extract_additional.R` | SOFA score on ICU day 1 (MIMIC-IV), invasive ventilation and vasopressor definitions, FiO2 (-240 to +60 min), SpO2, RDW-SD, diagnosis groups (eICU-CRD), ICU death with a 6-hour grace period and 30-day mortality (MIMIC-IV) |
| `R/03_analysis.R` | Logistic and Cox models with robust or hospital-clustered standard errors, standardized risk difference, spline, sensitivity, subgroup, multiple imputation, discrimination, cross-database validation and E-values |
| `R/04_figures.R` | Figures 1-4 and Supplementary Figure S1 (JPG, TIFF and PDF) |
| `R/05_tables.R` | Tables 1-3 and supplementary tables |

## Notes on variable definitions

- MIMIC-IV arterial samples are identified by the specimen-type item (52033 = "ART."). eICU-CRD gases are formed from pH, PaO2 and PaCO2 recorded at the same offset; conflicting duplicate values are discarded.
- Ages above 89 years are set to 91 in both databases.
- eICU-CRD encounters are reduced to one per patient (earliest discharge year, then a deterministic hash of the health-system stay identifier).
- The MIMIC-IV transfusion check uses ICU input records only; transfusions before ICU admission cannot be seen.
- SOFA (MIMIC-IV, first 24 h of the ICU stay): lowest PaO2/FiO2 with ventilation status, lowest platelet count, highest bilirubin, lowest mean arterial pressure and vasopressor doses, lowest Glasgow Coma Scale (intubated patients without a verbal score are scored 15) and highest creatinine or 24-hour urine output; missing components score 0.
- Invasive ventilation (MIMIC-IV): procedure item 225792 or a charted endotracheal or tracheostomy tube (item 226732) during the first ICU day. Vasopressor (eICU-CRD): infusion records or treatment entries during the first ICU day.

## License

MIT (see LICENSE).
