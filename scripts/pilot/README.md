# CalPanel (calibrated panel)

Code and pipeline of the manuscript "Predicting transcriptome-wide responses to genetic and
chemical perturbations from a small gene panel": a gene panel selected on reference datasets
of other cell types, a calibration set of about 100 perturbations selected on panel response
and sequenced across the whole transcriptome, and ridge regression with a covariance shrunk
from the calibration set toward a reference covariance (CalPanel). In the code, the calibration set is
called the pilot.

## Layout

- `src/`: the Rust program `pgen` (conversion of screens and cohorts to z-scores, panel
  selection, the design and every comparator, evaluation).
- `pipeline/reproduce.sh`: the whole study from the public data to the summary tables, figures and
  manuscript.
- `pipeline/panelsize.py`: panel size by leave-one-reference-out cross-validation.
- `pipeline/summarize.py`: tables and every number of the manuscript from the result tables.
- `pipeline/result_style.py`: shared colours, labels and export of the result figures.
- `pipeline/*_figure.py`: one schematic per computational step (overview, profiles, panel, panel
  size, pilot, predictor, comparators, evaluation, cost model), `SUMMARY_DIR OUT_DIR`.
- `pipeline/report.sh`: summarize, figures, schematics and manuscript in one call (runs on a laptop).
- `pipeline/summarize.py` writes every number, table and figure input of the manuscript and its Supplementary Information to `SUMMARY_DIR`.
- `../../source_data/pilot_design/`: result tables of the run reported in the manuscript
  (`results/`), the cohort tables (`cohorts/`).

## Reproduce

Requirements: Rust 1.99, CMake and a C compiler (HDF5 is built from source), Python 3.12
with plotly 5.24 and kaleido 0.2.1 for the figures, rsvg-convert for the schematics, pandoc
and XeLaTeX for the PDFs, GNU xargs (`-P`).

1. Reference datasets. Build `ref/` with the perturb-impute workflow (top-level README,
   "Full pipeline from the public atlases", steps 1 and 6, then `panelimp subset --z <screen>
   --genes <common genes> --out ref/m_<cell type>` for the common-gene datasets): `gwps.all.f32`, `gwps.genes.tsv`,
   `gwps.meta.tsv`, `universe.txt`, `standard_500.tsv`, `l1000_landmarks.txt` and the
   common-gene reference datasets `m_rpe1`, `m_hepg2`, `m_jurkat`, `m_hct116`, `m_hek293t` (`.z.f32`,
   `.genes.tsv`, `.meta.tsv`).
2. Everything else, in a work directory with about 250 GB free:

       W=/path/to/work BIN=$PWD/target/release/pgen bash pipeline/reproduce.sh

   Run it inside tmux. Choose steps with `STEPS="..."`. Each step skips finished work
   (`.done` markers in `$OUT` and `$OUT/jobs`), so a stopped run restarts where it stopped.
   Steps, in order:

   - `build`: `cargo build --release`.
   - `data`: scPerturb, Figshare+, the CD4 T cell release, GEO (FELINE, Luoma).
   - `ingest`: z-scores of two halves of every perturbation or patient profile (`z2/`).
   - `panelsize`: five runs in parallel, one per reference dataset (RPE1, HepG2, Jurkat,
     HCT116, HEK293T) held out as the target, panels of 25 to 1,500 genes chosen on the
     other reference datasets and scored on genes outside the largest panel
     (`$OUT/panelsize/NAME/bench.tsv`). `panelsize.py` takes the mean ratio over the five
     folds and its standard error at every size and picks the smallest size whose mean is
     at least the largest mean minus the standard error at that maximum (one-standard-error
     rule). Writes `$OUT/panel_k.txt` (K) and `$OUT/panelsize.tsv` (budget, mean, se, one
     column per fold, chosen).
   - `panels`: the K-gene panel of the 13 screens, FELINE and Luoma, 15 runs in parallel
     (`$OUT/panels/NAME.tsv`, `$OUT/panel_NAME/`). A complete earlier `panels.tsv` with at
     least K ranks is reused, since the greedy order does not depend on the largest size.
   - `design`: 13 screens, 3 splits, pilots of 25 to 400, the method and every comparator,
     one process per screen (`$OUT/design/NAME.imp.tsv`).
   - `control`: test targets removed from the reference datasets, pilot of 100 (`$OUT/excl/`).
   - `patients`: FELINE and Luoma, 10 splits (`$OUT/feline/`, `$OUT/luoma/`).
   - `shallow`: binomial thinning of the reads of five screens (`z2s/`) and imputation from
     shallow sequencing (`$OUT/shallow/`).
   - `cost`: read-aware K-gene panels (`$OUT/panels_cost/`) and the design with them
     (`$OUT/design_cost/`).
   - `downstream`: profiles of the test perturbations with 100 calibration perturbations
     (`$OUT/dump/`, `DUMP=` of `pgen improve`) and the downstream analyses (`pgen downstream`):
     CORUM complexes, PAGE gene set enrichment (Hallmark, GO biological process), the 500 most
     variable genes and pre-specified pathways in the patient cohorts (`$OUT/downstream/`).
   - `extend`: further screens (K562 unfolded protein response, iPSC-derived neurons with
     CRISPRi and CRISPRa, melanoma knockouts, two KOLF2.1J sublibraries), panels and the design
     with 10 splits and calibration sets of 100, or 50 for small screens (`$OUT/design_ext/`).
   - `findings`: profiles of 19 screens in 10 splits (`$OUT/dumpF/`) and the pre-specified
     published findings of `source_data/pilot_design/findings/findings.tsv` scored on genes
     outside the panel against 2,000 random gene sets (`pgen findings`, `$OUT/findings/`),
     with the downstream analyses of the further screens (`$OUT/downstream_ext/`).
     Gene set libraries are read from `../../source_data/pilot_design/genesets/` (Enrichr).
   - `report`: copies the read shares (`$OUT/share/`) and cohort tables (`$OUT/cohorts/`)
     next to the results, then runs `report.sh` into `$REPORT` (default `report/`).

   Every marker after `panelsize` holds the K it was made with, so a new `panel_k.txt`
   reruns the later steps. Parallel steps: `JOBS` processes at a time (default 8),
   `JOB_THREADS` threads per imputation process (default 10), `PANEL_THREADS` per panel
   process (default 8). `THREADS` sets the threads of the sequential steps (default 60).
   Every job writes `logs/STEP_NAME.log`. A failed job prints `FAILED STEP NAME` and the
   step stops with a non-zero exit after the other jobs finish.
3. Tables, figures and manuscript on a laptop. Copy from `$W/final` (`$OUT`):
   `design/`, `excl/`, `feline/`, `luoma/`, `shallow/`, `design_cost/`, `share/`
   (`NAME.ctrl.tsv`, `NAME.meta.tsv`), `panels/`, `panels_cost/`, `panelsize/`,
   `panelsize.tsv`, `panel_k.txt`, `downstream/` and `cohorts/` (`feline.meta.tsv`, `luoma.meta.tsv`), then

       bash pipeline/report.sh RESULT_DIR COHORT_DIR out

   which runs `summarize.py RESULT_DIR out/summary COHORT_DIR`, every
   `*_figure.py out/summary out/figures` and, when the manuscript sources are present, `render.py`. With the
   tables in `source_data/pilot_design/results/` and `cohorts/`, `make pilot-paper` at the
   top level does the same into `output/pilot/`.
