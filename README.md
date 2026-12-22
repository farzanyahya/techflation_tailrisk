# Techflation and tail risk: replication files

Replication code and data for *Techflation and tail risk: quantile connectedness, frequency spillovers, and portfolio implications for AI and clean-energy stocks*.

The script `techflation_replication.R` reproduces every table, figure and appendix item in the paper from public data sources.

## Repository contents

```
techflation_replication.R             the replication script
README.md                             this file
data/raw/                             raw monthly and daily series (see below)
data_for_submission/
    techflation_monthly_dataset.csv   every monthly series used in the estimates
    codebook.csv                      definition, unit and source of each variable
```

## Requirements

- R 4.x. RStudio is recommended but not required.
- The script installs the R packages it needs on the first run: ConnectednessApproach, xts, zoo, quantmod, ggplot2, patchwork, sandwich, lmtest, strucchange, quantreg, tseries, moments, readxl, vars, officer, flextable and png.
- An internet connection is needed only for raw files that are missing from `data/raw`.

## How to run

1. Download or clone the repository. The folder that holds the script is the project folder.
2. Open `techflation_replication.R` in RStudio and run it with **Source** (Ctrl+Shift+S). Alternatively, run `Rscript techflation_replication.R` from the project folder.
3. The first message gives the project folder and the output folder. All results are written to `final_analysis/` inside the project folder.

A complete run from scratch takes about 1.5 hours. Each quantile VAR is estimated in a separate R process, and the results are saved in `final_analysis/_cache`, so later runs are much faster. Random seeds are fixed, so every run on the same data gives the same results.

## Data

The sample is monthly, from January 2007 to November 2026 (239 months). The sample end is fixed in the script.

| Source | Files in `data/raw` | Series |
|---|---|---|
| FRED (Federal Reserve Bank of St. Louis) | `fred_<series id>.csv` | CPI for IT hardware and services (CUSR0000SEEE), PPI for data processing and related services (PCU51825182), headline CPI (CPIAUCSL), PPI all commodities (PPIACO), PPI for IT infrastructure (PCU5182105182105), semiconductors (PCU334413334413), electronic computers (PCU334111334111), industrial electric power (WPU0543), primary nonferrous metals (WPU1022), 2-year Treasury yield (GS2), 3-month Treasury bill (TB3MS), federal funds rate (FEDFUNDS), VIX (VIXCLS) |
| policyuncertainty.com | `epu_policyuncertainty.csv` | US Economic Policy Uncertainty index (Baker, Bloom and Davis, 2016) |
| matteoiacoviello.com | `gpr_historical.csv` | Geopolitical Risk index, historical series (Caldara and Iacoviello, 2022) |
| Yahoo Finance | `yahoo_<ticker>.csv` | Daily adjusted closes of NVDA, MSFT, GOOGL, AMZN, META, AVGO, ICLN, TAN, FSLR, ENPH, NEE, ^GSPC, IEF, GLD, USO, QQQ, XLK, SOXX |
| New York Fed, Kenneth French data library | `gscpi.csv`, `ff_factors.csv` | Optional; not used in the reported results |

Any file that is missing from `data/raw` is downloaded automatically on the first run and saved there. Data providers revise past values, and Yahoo Finance adjusts past prices for later dividends and splits. To reproduce the published numbers exactly, use the files in `data/raw`. The monthly series used in all estimates are also given in `data_for_submission/techflation_monthly_dataset.csv`.

The Bureau of Labor Statistics did not publish CPI data for October 2025 because of the federal government shutdown. The script fills those two index levels (CPI-tech and headline CPI) by log-linear interpolation (Table A3).

## Output

All output is written to `final_analysis/`:

| Folder | Contents |
|---|---|
| `Word_ready/` | `Main_tables.docx`, `Main_figures.docx` and `Appendix.docx`, formatted with titles and notes |
| `main_tables/`, `main_figures/` | Tables 1 to 7 (CSV) and Figures 1 to 7 (PNG) |
| `appendix/` | Appendix Tables A1 to A18 (CSV) and appendix figures (PNG) |
| `data_for_submission/` | The monthly dataset and codebook |
| `detailed_output/` | All intermediate results, including transaction-cost results for the portfolio analysis |
| `KEY_RESULTS.txt` | Run log with the main estimates |
| `sessionInfo.txt` | R and package versions used in the run |

## Citation

If you use this code or data, please cite the paper. Please also cite the original data sources listed above.
