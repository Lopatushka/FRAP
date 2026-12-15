# FRAP — fluorescence recovery after photobleaching analysis

Tools for measuring FRAP time series in Fiji and analysing them in Python:
the full **easyFRAP** analysis (normalization, curve fitting, mobile fraction,
T-half), quality control, mean recovery curves, SuperPlots and
replicate-aware statistics.

> Status: work in progress

## Workflow

```
.czi time series (one cell per file)
   │  frap_roi.py   (Fiji)   → <cell>.csv (Time, Bleached, Unbleached, Background)
   │                           <cell>_ROIs.zip, <cell>_run_config.toml
   ▼
one folder of CSV files per sample (condition × replicate)
   │  EasyFRAP.ipynb + easyfrap_utils.py
   ▼
FRAP parameters per cell, mean curves, SuperPlots, statistical tests, figures
```

## Folder structure

```
FRAP/
├── frap_roi.py            Jython script, run inside Fiji: ROI measurement
├── config_frap_roi.toml   parameters of frap_roi.py
├── EasyFRAP.ipynb         easyFRAP analysis, statistics and figures
├── easyfrap_utils.py      functions used by EasyFRAP.ipynb
├── requirements.txt       Python dependencies
└── OLD/                   previous notebooks (not maintained)
```

### `frap_roi.py` — ROI measurement in Fiji

Run it from Fiji's Script Editor (language: Python/Jython). No image needs to be
open: the script works through a folder of images.

1. **Settings dialog** (shown once per run; defaults from `config_frap_roi.toml`,
   folders remembered from the last run):
   - input folder with the images and output folder for the results
   - channel to measure, counted from 1
   - **Unbleached ROI includes the bleached spot** (ticked = whole nucleus,
     unticked = nucleus minus the Bleached ROI)
   - **Skip images already measured** (their `.csv` exists in the output folder),
     so an interrupted run continues where it stopped
2. For every image with the config's `file_extension` (default `.czi`), in name
   order (subfolders are not searched):
   - opens it with Bio-Formats (first series, channels not split)
   - reads the **time of every frame from the file's metadata** (frame 1 = 0 s).
     Without time stamps the `Time` column is the frame number 1, 2, 3, …
     The Log window shows the source and the intervals found, e.g.
     `frames 1-36 every 0.659 s; frames 36-85 every 5.000 s`
   - asks for **3 ROIs, one at a time**:
     1. **Bleached** — the bleached spot
     2. **Unbleached** — you outline the **whole nucleus**; the script keeps it
        whole or cuts the Bleached ROI out of it, according to the tick
     3. **Background** — a region outside the cell
   - measures the mean intensity of each ROI in every frame (the ROI shape is
     used, not its bounding box) and saves the files below
3. Each ROI dialog has three buttons: **OK** continues, **Skip image** goes to
   the next image without saving, **Cancel** stops the run.
4. A summary (measured, already measured, skipped, unreadable) is written to the
   Log and shown at the end.

**Outputs** (in the output folder, per image):
1. `<image>.csv` — `Time, Bleached, Unbleached, Background`, one row per frame
2. `<image>_ROIs.zip` — the 3 ROIs, to reopen in the ROI Manager
3. `<image>_run_config.toml` — channel, spot option, contrast setting and time
   source used for this image

The ROI order is the one easyFRAP expects: ROI1 bleached, ROI2 reference
(whole cell / nucleus), ROI3 background.

### `EasyFRAP.ipynb` + `easyfrap_utils.py` — analysis and statistics

Reads every `*.csv` of every sample folder listed in `data` (one entry per
condition × replicate) and does:

- **raw data check**: missing time stamps (T-half then in frames), ROI columns in
  the wrong order, files that cannot be read
- **easyFRAP analysis** of every cell (formulas below)
- **quality control**: SuperPlots of bleaching depth, gap ratio and R²; cells
  with a failed fit or below the thresholds are excluded (default R² < 0.8)
- **fit of every cell**: one large figure per cell (data, fit, zoom on the fast
  phase, residuals, and its mobile fraction, T-half, R², bleaching depth and gap
  ratio; red title if excluded by QC), and one graph per sample with the fits of
  all its cells, the mean ± SD and the fit of the mean
- **mean recovery curves**: mean ± SD per condition (SD between replicates with
  ≥ 2 replicates, otherwise between cells) with the fit of the mean curve
- **statistics** on mobile fraction and T-half, as in the foci project:
  - ≥ 2 replicates per condition: tests on the **means of replicates**
    (n = experiments): Friedman test, then log(mean) = condition + replicate
    with Dunnett's correction vs the reference; fold changes with 95 % CI
  - one replicate: Mann–Whitney U on cells vs the reference, Holm-corrected,
    labelled as descriptive
- **SuperPlots** (cells coloured by replicate, replicate means, mean ± SD) with
  significance brackets
- **expression check**: pre-bleach nuclear intensity per condition and its
  Spearman correlation with mobile fraction and T-half
- **publication figures**: vector PDF with editable text (Illustrator / Inkscape)
  and 300 dpi PNG, colour-blind-safe palette

At least 3 replicates per condition are needed for replicate-level tests.
Replicate `"1"` must be the same experiment in every condition.

## easyFRAP math

The formulas follow the easyFRAP-web manual appendix (Koulouras et al.,
*Nucleic Acids Res* 2018; Rapsomaniki et al., *Bioinformatics* 2012).
ROI1 = Bleached, ROI2 = Unbleached, ROI3 = Background; *pre* = mean over the
pre-bleach frames; *t*<sub>bleach</sub> = first post-bleach frame (*t* = 0 of the fit).

| Quantity | Formula |
|---|---|
| Background subtraction | I1′(t) = ROI1(t) − ROI3(t), I2′(t) = ROI2(t) − ROI3(t) |
| Bleaching depth | bd = (mean_pre I1′ − I1′(t_bleach)) / mean_pre I1′ |
| Gap ratio | gr = mean of I2′ over the first 10 post-bleach frames / mean_pre I2′ |
| Double normalization | I_double(t) = (mean_pre I2′ / I2′(t)) · (I1′(t) / mean_pre I1′) |
| Full-scale normalization | I_full(t) = (I_double(t) − I_double(t_bleach)) / (1 − I_double(t_bleach)) |
| Single-term fit | I(t) = I0 − a·e^(−bt) |
| Double-term fit | I(t) = I0 − a·e^(−bt) − g·e^(−dt) |
| Mobile fraction | full scale: mf = I0; double: mf = (I0 − Ia) / (1 − Ia), Ia = fit at t = 0 |
| Immobile fraction | 1 − mf |
| T-half | time at which the fit is halfway between Ia and I0: ln 2 / b for the single term, solved numerically for the double term |
| R² | 1 − SSE / SST over the fitted post-bleach points |

The fit starts from easyFRAP's values (I0 = 0.85, a = 0.5, b = 0.563,
g = 0.316, d = 0.36). easyFRAP fits with R's `nls` (NL2SOL); here scipy's
`curve_fit` (trust-region) from the same start values, with the rates b and d
kept ≥ 0. Results agree closely but not to the last digit.

## Installation

### Fiji
Install [Fiji](https://fiji.sc/). `frap_roi.py` needs no extra plugins:
Bio-Formats, used to open the images and read the time stamps, ships with Fiji.
Keep `config_frap_roi.toml` in the same folder as `frap_roi.py`. If Fiji does
not tell the script its own folder, the first run asks you to locate the config
file once and remembers it.

### Python
Use Python 3.13 (the tested version).

```bash
git clone https://github.com/Lopatushka/FRAP.git
cd FRAP
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

Jupyter (or VS Code with the Jupyter extension) is needed to run the notebook.

### Tested environment

| Component | Version |
|---|---|
| Python | 3.13.13 (conda env, WSL2 / Linux) |
| Python packages | exact versions pinned in `requirements.txt` |
| Fiji script engine | Jython 2.7 (`frap_roi.py` is Python 2 syntax) |

## Usage

### 1. Measure the ROIs in Fiji

Put the `.czi` files of one sample in one folder. Open `frap_roi.py` in Fiji's
Script Editor, click **Run**, choose the input and output folders, the channel
and the spot option, then draw the 3 ROIs for every image.

Use **one output folder per sample** (condition × replicate): the notebook reads
one folder per sample.

### `config_frap_roi.toml`

Defaults of the settings dialog. Each parameter is commented in the file. Every
key must be present; misspelled or missing keys stop the script with an error.
Only flat `key = value` lines are supported (Fiji's Python has no TOML library).

| Parameter | Default | Meaning | Notes |
|---|---|---|---|
| `file_extension` | `".czi"` | Files processed in the input folder | Case-insensitive, dot optional; `""` = every file (unreadable files are skipped). Not in the dialog |
| `channel` | `2` | Channel to measure, counted from 1 | Can be changed in the dialog for one run |
| `include_bleached_spot` | `true` | Default of the tick "Unbleached ROI includes the bleached spot" | `true` = whole nucleus, `false` = nucleus minus Bleached ROI |
| `skip_done` | `true` | Default of the tick "Skip images already measured" | An image is skipped if its `.csv` exists in the output folder; delete the CSV to redo a cell |
| `saturated` | `0.35` | Auto brightness/contrast: % saturated pixels | Display only; pixel values are not changed |
| `interval_tolerance` | `0.2` | Log summary: two frame gaps count as the same interval if they differ by less than this fraction | Only affects the Log text |

### 2. Analyse in the notebook

Open `EasyFRAP.ipynb`, set the parameters in section 1 and run all cells.

```python
DATA_DIR = "/path/to/experiment"
OUTPUT_DIR = f"{DATA_DIR}/EasyFRAP_python"

data = [
    {"condition": "WT",  "replicate": "1", "path": f"{DATA_DIR}/rep1/WT"},
    {"condition": "Mut", "replicate": "1", "path": f"{DATA_DIR}/rep1/Mut"},
    {"condition": "WT",  "replicate": "2", "path": f"{DATA_DIR}/rep2/WT"},
    ...
]
```

The order of first appearance of the conditions sets the order and the colours
on the plots.

| Parameter | Default | Meaning | Notes |
|---|---|---|---|
| `COLUMN_ORDER` | `("Bleached", "Unbleached", "Background")` | ROI order of CSV files **without** column names (older exports) | Files from `frap_roi.py` have names and ignore it |
| `N_PREBLEACH` | `15` | Frames before the bleach | The next frame is t_bleach (t = 0) |
| `N_DELETE_INITIAL` | `0` | First pre-bleach frames to ignore | easyFRAP's "delete initial values", e.g. against early acquisition bleaching |
| `N_BLEACH` | `0` | Frames taken during the bleach, between pre and post | Ignored |
| `MAX_FRAMES` | `None` | Keep only the first N frames of every cell | E.g. to analyse the fast phase only |
| `GR_POINTS` | `10` | Post-bleach frames averaged for the gap ratio | easyFRAP: 10 |
| `NORMALIZATION` | `"fullscale"` | `"fullscale"` or `"double"` | |
| `FIT_MODEL` | `"single"` | `"single"` or `"double"` exponential | Choose before looking at the results |
| `MIN_R2` | `0.8` | Exclude cells with a lower R² | `None` = not applied |
| `MIN_BLEACHING_DEPTH` | `None` | Exclude cells with a lower bleaching depth | easyFRAP flags < 0.6 |
| `MIN_GAP_RATIO` | `None` | Exclude cells with a lower gap ratio | easyFRAP flags < 0.6 |
| `MAX_NUCLEUS_MFI` | `None` | Exclude cells with a higher pre-bleach nuclear intensity | Against over-expression |
| `REFERENCE` | `"WT"` | Condition every other one is compared with | |
| `REPLICATE_STAT` | `"mean"` | `"mean"` or `"median"` of the cells of each replicate | Choose before looking at the p-values |
| `CORRECTION` | `"dunnett"` | Multiple-comparison correction vs the reference | `"dunnett"`, `"holm"`, `"fdr_bh"`, `"bonferroni"` |
| `ALPHA` | `0.05` | Significance level | |
| `SAVE_RESULTS` | `True` | Save tables and figures | |
| `FIG_FORMATS` | `("pdf", "png")` | Figure file formats | Add `"svg"` or `"tiff"` if needed |
| `CELL_FIG_FORMATS` | `("png",)` | File formats of the figure of every cell | Add `"pdf"` for an editable version |

### Notebook outputs

Saved in `OUTPUT_DIR`:

| File | Content |
|---|---|
| `per_cell_results.csv` | One row per cell, see the table below |
| `normalized_curves.csv` | One row per cell × frame: `time`, `t` (time from t_bleach), `phase` (pre / bleach / post / deleted), `double`, `fullscale`, `fit` |
| `mean_curves.csv` | Mean curve per condition: `t`, `mean`, `sd`, `n_cells`, `n_replicates`, `sd_between` |
| `mean_curve_fits.csv` | Fit of every mean curve: parameters, mobile fraction, T-half, R² |
| `tests.csv` | Each condition vs the reference: fold change, CI, `p_raw`, `p_adj` |
| `friedman.csv` | Friedman test per metric (≥ 2 replicates only) |
| `replicate_means.csv` | The values the replicate-level tests use |
| `bleaching_depth_correlation.csv` | Spearman ρ of mobile fraction and T-half with bleaching depth, per condition |
| `expression_correlation.csv` | Spearman ρ of mobile fraction and T-half with expression, per condition |
| `analysis_parameters.toml` | Every parameter and sample of the run |
| `figures/` | `qc_superplots`, `mean_recovery_curves` (+ `_zoom`), `superplots_mobile_fraction_t_half`, `fold_changes`, `bleaching_depth_correlation`, `expression_superplot`, `expression_correlation` — PDF + PNG |
| `fits/` | `<condition>_rep<replicate>/<cell>.png`: the fit of every cell, with a zoom on the fast phase, residuals and its parameters; `sample_<condition>_rep<replicate>.pdf/.png`: the fits of all cells of one sample on one graph, with the mean ± SD and the fit of the mean; `overview_<condition>_rep<replicate>.png`: grid of all cells of one sample |

### Measured features

Columns of `per_cell_results.csv` (one row per cell):

| Column | Meaning | Units |
|---|---|---|
| `condition`, `replicate`, `cell` | Sample and cell (CSV file name without extension) | — |
| `n_frames` | Frames used (after `MAX_FRAMES`) | count |
| `bleaching_depth` | Fraction of the bleached-ROI intensity removed by the bleach: 1 = complete | 0–1 |
| `gap_ratio` | Total fluorescence left after the bleach: 1 = no loss | 0–1 |
| `nucleus_mfi` | Background-subtracted pre-bleach intensity of the Unbleached ROI (expression level) | grey values |
| `I0`, `a`, `b` (+ `g`, `d`) | Fit parameters | `b`, `d` in 1/time unit |
| `mobile_fraction` | Fraction of molecules that recover | 0–1 |
| `immobile_fraction` | 1 − `mobile_fraction` | 0–1 |
| `t_half` | Half-time of recovery | s (frames without time stamps) |
| `r2` | R² of the fit | 0–1 |
| `fit_ok` | The fit converged | bool |
| `qc_fail` | Why the cell was excluded; empty = kept | text |

## Citation

If you use this code in your research, please cite this repository and the
easyFRAP papers whose analysis it reproduces:

```bibtex
@software{frap_analysis,
  author = {Elena Lopatukhina},
  title  = {FRAP: fluorescence recovery after photobleaching analysis},
  year   = {2026},
  url    = {https://github.com/Lopatushka/FRAP}
}
```

- Koulouras G. et al. EasyFRAP-web: a web-based tool for the analysis of
  fluorescence recovery after photobleaching data. *Nucleic Acids Res.* 2018;
  46(W1):W467–W472.
- Rapsomaniki M. A. et al. easyFRAP: an interactive, easy-to-use tool for
  qualitative and quantitative analysis of FRAP data. *Bioinformatics* 2012;
  28(13):1800–1801.
- Lord S. J. et al. SuperPlots: communicating reproducibility and variability
  in cell biology. *J. Cell Biol.* 2020; 219(6):e202001064.
