# Empirical data and code

Start here. Run every script from `r_project/` with `LANG=en_US.UTF-8`, unless noted.

```
empirical/
├── prep_*.R              Main paper: build the Preqin sample and the factor files
├── data_in/              Raw data (git-ignored, on the author's machine only)
├── data_prepared_*/      Prepared inputs for the estimation
├── public/               Public datasets: one folder each, see public/README.md
└── archive/              Old scripts and figures, not used by the current paper
```

## Main paper (Preqin)

| Step | Script | Output |
|---|---|---|
| 1 | `prep_preqin.R` (needs the licensed export in `data_in/`) | `data_prepared_2026_c/`, `data_prepared_2026_c_allfunds/` |
| 2 | `prep_nav_threshold.R` | `data_prepared_2026_c_navtrim20/` |
| 3 | `prep_public.R` (run in RStudio; downloads q5) | `data_prepared_2026/q_factors.csv` |
| 4 | `prep_ff5.R` (raw files in `data_in/ff_2026-11-28/`) | `data_prepared_2026/ff5_factors.csv` |

Then estimate with `run_empirical_study.R`. Sample rules and the full order are in [`../ReadMe.md`](../ReadMe.md).

**Do not move or rename these scripts or the `data_prepared_*` folders.** Saved results store the file paths and reject
changed ones, and `2025 sdf paper/jbes/build_jbes_replication.sh` copies files by the same path.

## Prepared data

| Folder | Content | Used by |
|---|---|---|
| `data_prepared_2026` | Public factors: q5, FF3, FF5 plus momentum | Everything |
| `data_prepared_2026_c` | **Main sample:** Preqin funds with complete histories | Main paper |
| `data_prepared_2026_c_allfunds` | All funds, truncated ones flagged | Robustness |
| `data_prepared_2026_c_navtrim20` | Without funds that stop early with a large last NAV | Robustness |
| `data_prepared_2026_c_fwdrop`, `data_prepared_2026_c_fwmean` | Other treatments of missing fund sizes | `results/fw_imputation_sensitivity.R` |
| `data_prepared_2026_b` | Earlier pooling method | Before/after comparison only |
| `data_prepared_cutoff_2019`, `_2021`, `_2025` | PitchBook cash flows | Earlier papers |

`preqin_cashflows_*` and `pitchbook_cashflows_*` files **without** `VYP` in the name hold single funds (licensed data).
Files with `VYP` hold vintage-year portfolios.
