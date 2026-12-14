# Burden of oral conditions in the Gulf Cooperation Council countries, 1990–2021 (GBD 2021)

Code for the study *Burden of Oral Conditions in the Gulf Cooperation Council Countries, 1990–2021: A Systematic Analysis of the Global Burden of Disease Study 2021*. It reproduces every table and figure of the paper from files downloaded from the GBD 2021 Results Tool.

The repository holds code only. The GBD estimates belong to the Institute for Health Metrics and Evaluation (IHME); download them yourself as described below and use them under IHME's terms.

## What the code does

| Step | Script | Output |
|---|---|---|
| 1 | `scripts/clean.py` | Cleaned GBD files in `02_clean/` |
| 2 | `scripts/qa.py` | Consistency checks (years, locations, sex and age sums, missing or negative values) |
| 3 | `scripts/make_sdi.py` | `02_clean/D5_SDI_clean.csv` |
| 4 | `scripts/analysis.py` | Levels, percentage change and EAPC (Tables 1–3), sex ratios, global ranks, age distribution; Figures 1–4 |
| 5 | `scripts/analysis2.py` | Recovered GBD standard-population weights (NNLS) and their validation, pooled GCC age-standardised rates, GOHAP progress (Table 4), Das Gupta decomposition (Table 5); Figure 5 |
| 6 | `scripts/analysis3.py` | Expected rates by Socio-demographic Index (LOESS), observed-to-expected ratios, Spearman correlation (Table 6); Figure 6 |
| 7 | `scripts/make_segmented_input.py` | `05_segmented/input_ASR_bothsexes.csv` |
| 8 | `scripts/segmented_regression.R` | Segmented log-linear regression: APC by segment and AAPC 1990–2021 |
| 9 | `scripts/build_workbook.py` | Adds APC/AAPC to `04_outputs/GCC_oral_GBD2021_results.xlsx` |

Run every script from the repository's top folder, in that order:

```bash
mkdir -p 01_raw 02_clean 04_outputs 05_segmented   # then put the downloads in 01_raw/
python scripts/clean.py
python scripts/qa.py
python scripts/make_sdi.py
python scripts/analysis.py
python scripts/analysis2.py
python scripts/analysis3.py
python scripts/make_segmented_input.py
Rscript scripts/segmented_regression.R
python scripts/build_workbook.py
```

## Data to download

Source: Global Burden of Disease Collaborative Network. Global Burden of Disease Study 2021 (GBD 2021) Results. Seattle, United States: Institute for Health Metrics and Evaluation (IHME), 2022. Use the archived GBD 2021 Results Tool (https://gbd2021.healthdata.org/gbd-results/; free registration). The default tool at vizhub.healthdata.org now serves a later GBD round. Save each download in `01_raw/` under the name below.

Causes, for D1, D2 and D4: Oral disorders; Caries of deciduous teeth; Caries of permanent teeth; Periodontal diseases; Edentulism; Other oral disorders.
GCC locations: Saudi Arabia, United Arab Emirates, Kuwait, Qatar, Oman, Bahrain.

| File in `01_raw/` | Measure | Metric | Age | Sex | Locations | Years |
|---|---|---|---|---|---|---|
| `D1_trends_allyears.csv` | Prevalence, Incidence, YLDs, DALYs | Number, Rate | All ages, Age-standardized | Both, Male, Female | 6 GCC, North Africa and Middle East, Global | 1990–2021 |
| `D2_agespecific_counts.csv` | Prevalence, YLDs | Number | 20 groups, <5 to 95+ years | Both | 6 GCC | 1990, 2019, 2021 |
| `D3_population.csv` | Population | Number | 20 groups, <5 to 95+ years | Both | 6 GCC | 1990, 2019, 2021 |
| `D4_allcountries_ASR.csv` | Prevalence, YLDs | Rate | Age-standardized | Both | All 204 countries and territories | 1990, 2019, 2021 |

SDI: download `IHME_GBD_SDI_2021_SDI_1950_2021_Y2024M05D16.CSV` from the GHDx record *Global Burden of Disease Study 2021 (GBD 2021) Socio-Demographic Index (SDI) 1950–2021* (free sign-in) and save it in `01_raw/`.

GBD 2021 does not estimate incidence for other oral disorders, so D1 has 52,992 rows rather than 55,296.

## Methods in brief

- **EAPC:** ln(ASR) regressed on year, 1990–2021; EAPC = 100 × (exp(β) − 1) with 95% CI.
- **Segmented regression:** R package `segmented`; ln(ASR) on year, weighted by 1/(SE/ASR)², with SE = (upper − lower)/(2 × 1.96); 0 to 5 breakpoints, lowest BIC, at least three observed years per segment; APC by segment and AAPC with 95% CI. DALYs equal YLDs for these causes and are not modelled separately.
- **Pooled GCC rates:** age-specific counts and populations summed across the six countries and standardised to the published GBD 2021 world population age standard (under-5 groups combined). Applied to each country, the weights reproduce GBD's own age-standardised rates to within 0.001% for permanent caries, periodontal diseases and edentulism, 0.4% for all oral disorders and 2.3% for deciduous caries. Point estimates only.
- **Decomposition:** three-factor Das Gupta (population size, age structure, age-specific rates).
- **SDI:** LOESS (span 0.5) of ASR on SDI across 204 countries in 1990, 2019 and 2021; observed-to-expected ratios; Spearman correlation in 2021.
- **GOHAP:** change in pooled GCC age-standardised prevalence from 2019 to 2021 against the −1.82% that a linear path to a 10% relative reduction by 2030 implies.

## Software

Python 3.13 with pandas 3.0, numpy 2.5, scipy 1.18, statsmodels 0.15, matplotlib 3.11 and openpyxl 3.1 (`requirements.txt`). R 4.5.3 with segmented 2.2.2.

## Licence

Code: MIT (see `LICENSE`). GBD data: not included; subject to IHME's terms of use.
