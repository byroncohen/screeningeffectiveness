# Routine screening for laboratory-acquired infections: model and analysis code

Simulation model and analysis code for:

> Cohen B, Hanage WP, Menzies NA, Croke K. **Epidemiologic moderators of the effectiveness of routine
> screening for laboratory-acquired infections in high-biosafety environments.** *Frontiers in
> Bioengineering and Biotechnology* (manuscript 1969099, under revision).

An individual-based stochastic network model of a high-biosafety laboratory and the surrounding
community, used to ask how the benefit of routinely screening laboratory workers depends on the
pathogen: its transmissibility, the share of infectious time before symptoms, the share of infections
that stay asymptomatic, and how readily symptomatic workers self-isolate. The design is a 625-scenario
Latin hypercube, 1,000 runs per scenario, analysed with a quasibinomial GAM metamodel, Sobol variance
decomposition, and a two-level bootstrap over scenarios, networks and runs.

Everything in the paper and its Supplementary Material is reproduced by one script (below).

## Requirements

- **R 4.2 or newer.** The model itself uses only base R plus `Matrix` and `parallel`. The analysis also
  needs `mgcv` and `ggplot2`, and `testthat` to run the tests.
- **Python 3 with `matplotlib`**, for Figure 1 (`analysis/fig_model.py`).
- The published results were produced with R 4.5.2 (main simulations), R 4.3.3 (sensitivity simulations)
  and R 4.5.3 with mgcv 1.9.4, Matrix 1.7.5 and ggplot2 4.0.3 (analysis).

## Quick start

    ./run_tests.sh                 # the test suite (no simulation output needed)
    QUICK=1 ./reproduce.sh         # fast end-to-end check of the whole pipeline

`QUICK=1` writes to `analysis/output_quick/` and its numbers will not match the paper; it exists to show
the pipeline runs end to end in a few minutes.

## Run the simulations

The simulation output is large and is archived separately (see *Data* below). To regenerate it:

1. **Pilot (5–10 minutes)**, to check the setup and project the main-run time:

        Rscript scripts/pilot_M2.R

   It ends with `PILOT OK`.

2. **Main run** (625 scenarios x 1,000 runs):

        Rscript scripts/run_main.R

   Results go to `output/main/scn_0001.rds … scn_0625.rds`. Each file records the code fingerprint and
   settings that produced it, and a resume refuses to mix results from different code versions. The run
   is **safe to stop and restart**: it skips finished scenarios. It is done when it prints
   `MAIN RUN: 625 of 625 scenario files present.` Progress is in `output/main/_progress.log`.

   On macOS, prefix with `caffeinate -i` and keep the lid open so the machine stays awake.

3. **Sensitivity, horizon and profile blocks**, after the main run — hub placement, peak sensitivity
   0.6/0.9, isolation delay 0/2, infectiousness while isolated 0/0.5, a 200-day horizon, and 36 archetype
   profile scenarios at 5,000 runs each (380,000 runs in all), also resumable:

        Rscript scripts/run_cloud_blocks.R

## Reproduce every table and figure

After the simulations above have finished, one script rebuilds every table and figure in the paper and its
Supplementary Material:

    LAI_RUNS=output ./reproduce.sh

- `LAI_RUNS` is the folder holding `main/`, `profiles/` and the sensitivity blocks (`output/` by default).
- Tables go to `analysis/output/tables/` and figures to `analysis/output/figures/`. The tables committed in
  this repository are the ones in the paper.
- The full analysis refits the metamodel 200 times per bootstrap, so it takes a while. `QUICK=1 ./reproduce.sh`
  is a fast end-to-end check that writes to `analysis/output_quick/` instead, with numbers that will not match
  the paper.
- It needs R with `mgcv`, `Matrix` and `ggplot2`, and Python 3 with `matplotlib` for Figure 1
  (`analysis/fig_model.py`).

Where each item comes from:

| Item | File |
| --- | --- |
| Figure 1 | `analysis/fig_model.py` |
| Figures 2–4, Supplementary Figures S1–S4 | `analysis/R/figures.R`, called by `analysis/run_analysis.R` |
| Tables 2 and 3, Supplementary Tables S5–S10 | `analysis/run_analysis.R` (`profile_table.csv`, `archetype_contrast.csv`, `block_compare.csv`, `horizon_compare.csv`, `sobol_*.csv`, `testing_effects.csv`, `interaction_*.csv`, `threshold_effects.csv`, `network_or.csv`, `cv_metrics.csv`) |
| Supplementary Tables S3, S4 and the S9 degree columns | `analysis/R/supplement_tables.R` (`isolation_timing.csv`, `secondary_outcomes_profiles.csv`, `network_degrees.csv`) |
| Supplementary Tables S1 and S2 | `scripts/01_calibrate.R` (`output/calibration/`) |
| Methods: how much narrower scenario-only intervals are | `analysis/run_analysis.R` (`bootstrap_comparison.csv`) |

## Contents

- `R/model.R`: `sim_lai()`, the model. Every correction has a switch in `fixes`. With `fixes_none()` and lab workers in rows 1–20, it reproduces the original `TripleSEIIIRiso2` seed for seed (`tests/testthat/test-model-legacy.R`).
- `R/network.R`, `R/setup.R`: networks (seeds 1001–1010, saved in `output/networks/networks.rds`) and random lab-worker placement.
- `R/r0.R`, `scripts/01_calibrate.R`: index-case R0 and the τ calibration (R0 1.2–4 gives τ 0.0159–0.088). Outputs are in `output/calibration/`.
- `R/design.R`, `scripts/02_designs.R`: the 625-scenario design (the original LHS unit draws, remapped), the 125-scenario subsample, and 36 profile scenarios: three pathogen archetypes (mild, intermediate, severe; `ARCHETYPES` in `R/design.R`) at R0 1.5, 2.5 and 3.5, each at 0, 1, 2 and 4 tests per week. Outputs are in `output/designs/`.
- `R/run.R`: the resumable parallel runner. Run j of every scenario uses `set.seed(j)` and network ((j−1) mod 10)+1.
- `scripts/run_cloud_blocks.R`: the sensitivity, horizon and profile blocks.
- `tests/`: `./run_tests.sh` (needs `testthat`).

## Reading the code

Every file starts with a comment saying what it does, and each step inside is commented, with references
to the manuscript (equation numbers, Methods sections, table and figure numbers). A suggested order:

1. `R/model.R`: one simulation run. The header has a key to the compartment names (`ENL`, `IPISO`, ...)
   and the parameter names, and the daily loop is marked with the five steps of the Methods' daily order.
2. `R/design.R`, `R/network.R`, `R/r0.R`, `R/run.R`: scenarios, networks, calibration and the runner.
3. `scripts/`: the order the simulations were run in (`01_calibrate.R`, `02_designs.R`, `run_main.R`,
   `run_cloud_blocks.R`).
4. `analysis/run_analysis.R`: the analysis from start to finish, calling the functions in `analysis/R/`.
   `metamodel.R`, `sobol.R` and `bootstrap.R` explain the GAM metamodel, the Sobol indices and the
   two-level bootstrap.

**Code fingerprint.** `code_fingerprint()` (in `R/run.R`) hashes the code tokens of `R/*.R`, so comments,
blank lines and spacing do not change it. The paper's main and sensitivity runs record the older raw-file fingerprint
`96061a35…`; `load_block()` accepts that one, the comment-free one `c1e235f1…`, `100f5370…`, which the archetype
profile runs record, and `1dfd9ac5…`, recorded after the per-generation reproduction numbers were added
(`MODEL_CODE_MD5` in `analysis/R/load.R`). The code behind
the three differs only in `code_fingerprint()` itself and in how the profile scenarios are built (`make_profiles()`),
not in how a scenario is simulated. If you change any code in `R/`, the fingerprint changes, and the test
`load_block accepts both recorded fingerprints of the model code` will fail until `MODEL_CODE_MD5` is updated.

## Data

- **In this repository:** the Latin hypercube design and the profile and subsample designs
  (`output/designs/`), the ten contact networks (`output/networks/`), the transmissibility calibration
  (`output/calibration/`), and every table in the paper and Supplementary Material
  (`analysis/output/tables/`).
- **Archived separately:** the per-run simulation output (625,000 main runs plus the sensitivity,
  horizon and profile blocks). It is too large for this repository; see the Data Availability Statement
  in the paper for the archive and its DOI.

Scenario-level results — the outbreak counts the analysis actually consumes — are in
`analysis/output/tables/scenario_summary_main.csv`, so every table and figure can be rebuilt from this
repository alone once that file is present.

## Citation

If you use this code, please cite the paper above. `CITATION.cff` carries the same details in machine-
readable form.

## Licence

MIT. See `LICENSE`.
