"""EasyFRAP analysis in Python: normalization, curve fitting, statistics, plots.

Used by EasyFRAP.ipynb. Input: the per-cell CSV files written by the Fiji
script frap_roi.py (columns Time, Bleached, Unbleached, Background), one
folder per sample (condition x replicate).

The FRAP math follows the easyFRAP-web manual appendix (Koulouras et al.,
Nucleic Acids Res 2018, 46:W467; Rapsomaniki et al., Bioinformatics 2012,
28:1800), section by section:

  background subtraction  I1'(t) = ROI1(t) - ROI3(t),  I2'(t) = ROI2(t) - ROI3(t)
  bleaching depth         bd = (mean_pre I1' - I1'(t_bleach)) / mean_pre I1'
  gap ratio               gr = mean of I2' over the first 10 post-bleach points
                               / mean_pre I2'
  double normalization    I_double(t) = (mean_pre I2' / I2'(t)) * (I1'(t) / mean_pre I1')
  full-scale              I_full(t) = (I_double(t) - I_double(t_bleach)) / (1 - I_double(t_bleach))
  fit, single term        I(t) = I0 - a exp(-b t)
  fit, double term        I(t) = I0 - a exp(-b t) - g exp(-d t)
                          (t = 0 at the first post-bleach point, start values
                          I0 = 0.85, a = 0.5, b = 0.563, g = 0.316, d = 0.36)
  mobile fraction         full scale: mf = I0;  double: mf = (I0 - Ia) / (1 - Ia),
                          Ia = fitted value at t = 0 (I0 - a, or I0 - a - g)
  T-half                  time at which the fit is halfway between Ia and I0;
                          single term: ln 2 / b;  double term: solved numerically
  R-square                1 - SSE / SST over the fitted (post-bleach) points

t_bleach is the first post-bleach frame. Statistics and SuperPlots follow the
foci project (LLPS/STATISTICS/METRICS_utils.py): tests on the means of
replicates (Lord et al., J Cell Biol 2020), cell-level tests only as a
descriptive fallback.
"""

from pathlib import Path
import warnings

import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.ticker import LogLocator
import seaborn as sns
from scipy import stats
from scipy.optimize import brentq, curve_fit
from statsmodels.stats.multitest import multipletests


# =====================================================
# 1. LOADING
# =====================================================

ROI_NAMES = ("Bleached", "Unbleached", "Background")


def read_cell_csv(path, column_order=ROI_NAMES):
    """Read one cell's CSV as a DataFrame with Time, Bleached, Unbleached, Background.

    Files from frap_roi.py have these column names. Files without them
    (e.g. older exports) must have 4 columns: Time first, then the three ROIs
    in `column_order`.
    """
    raw = pd.read_csv(path)
    # ImageJ may add a row-number column; it is not data
    raw = raw.loc[:, [c for c in raw.columns
                      if str(c).strip() and not str(c).startswith("Unnamed")]]
    if "Time" in raw.columns and all(n in raw.columns for n in ROI_NAMES):
        out = raw[["Time", *ROI_NAMES]].copy()
    elif raw.shape[1] == 4:
        if sorted(column_order) != sorted(ROI_NAMES):
            raise ValueError(f"column_order must contain {ROI_NAMES}")
        out = raw.copy()
        out.columns = ["Time", *column_order]
        out = out[["Time", *ROI_NAMES]]
    else:
        raise ValueError(f"expected Time + 3 ROI columns, found {list(raw.columns)}")
    out = out.apply(pd.to_numeric, errors="coerce")
    if out.isna().any().any():
        raise ValueError("non-numeric or empty values")
    return out.reset_index(drop=True)


FRAME_PARAMS = ("n_prebleach", "n_delete_initial", "n_bleach", "max_frames", "gr_points")


def load_samples(data, column_order=ROI_NAMES):
    """Read every *.csv in the folder of every entry of `data`.

    `data`: list of dicts with "condition", "path" (folder of one sample) and
    optionally "replicate" (default "1"). Subfolders are not read.
    and "n_prebleach" (frames before the bleach in that sample, required).
    An entry can also set any other of FRAME_PARAMS; it then overrides the
    global value for the cells of that sample.

    Returns (cells, skipped):
    cells   : list of dicts condition, replicate, cell, path, trace (DataFrame)
    skipped : DataFrame of files that could not be read, with the reason
    """
    cells, skipped = [], []
    for item in data:
        if "n_prebleach" not in item:
            raise ValueError(f'sample {item.get("condition")} rep {item.get("replicate", "1")}: '
                             f'no "n_prebleach" in its entry of data')
        overrides = {k: item[k] for k in FRAME_PARAMS if k in item}
        folder = Path(item["path"])
        if not folder.is_dir():
            raise FileNotFoundError(f"not a folder: {folder}")
        files = sorted(folder.glob("*.csv"))
        if not files:
            warnings.warn(f"no .csv files in {folder}")
        for f in files:
            try:
                trace = read_cell_csv(f, column_order)
            except (ValueError, pd.errors.ParserError) as e:
                skipped.append(dict(condition=item["condition"], file=str(f), reason=str(e)))
                continue
            cells.append(dict(condition=item["condition"], replicate=str(item.get("replicate", "1")),
                              cell=f.stem, path=str(f), trace=trace, params=overrides))
    order = list(dict.fromkeys(item["condition"] for item in data))
    for c in cells:
        c["order"] = order
    return cells, pd.DataFrame(skipped, columns=["condition", "file", "reason"])


def check_raw(cells, n_prebleach=None):
    """One row per cell: frames, time unit, mean of each ROI, and warnings.
    Each cell uses its sample's "n_prebleach" (`n_prebleach` if it has none).

    Flags
    time_is_frames : Time is 1, 2, 3, ... (no time stamps): T-half is in frames
    roi_order      : Background is not the darkest ROI, or Bleached does not
                     drop after the pre-bleach frames: check the column order
    """
    rows = []
    for c in cells:
        tr = c["trace"]
        n_pre = c.get("params", {}).get("n_prebleach", n_prebleach)
        if n_pre is None:
            raise ValueError(f'{c["cell"]}: no "n_prebleach" for its sample')
        t = tr["Time"].to_numpy()
        frames_like = np.allclose(t, np.arange(1, len(t) + 1))
        means = tr[list(ROI_NAMES)].mean()
        pre = tr["Bleached"].iloc[:n_pre].mean()
        post = tr["Bleached"].iloc[n_pre] if len(tr) > n_pre else np.nan
        flags = []
        if frames_like:
            flags.append("time_is_frames")
        if means["Background"] > min(means["Bleached"], means["Unbleached"]):
            flags.append("background_not_darkest")
        if not post < pre:
            flags.append("no_drop_after_prebleach")
        rows.append(dict(condition=c["condition"], replicate=c["replicate"], cell=c["cell"],
                         n_frames=len(tr), n_prebleach=n_pre, time_first=t[0], time_last=t[-1],
                         **{f"mean_{k}": v for k, v in means.items()},
                         flags=", ".join(flags)))
    return pd.DataFrame(rows)


def design_table(results):
    """Cells per condition x replicate, plus totals."""
    counts = results.pivot_table(index="condition", columns="replicate", values="cell",
                                 aggfunc="count", observed=True, fill_value=0)
    counts.columns = [f"rep {c}" for c in counts.columns]
    grouped = results.groupby("condition", observed=True)
    counts["n_replicates"] = grouped["replicate"].nunique()
    counts["n_cells"] = grouped.size()
    return counts


def check_design(df, min_replicates=3):
    """Print warnings about the design; return "replicates" or "cells", the
    level the tests can be done at."""
    n_rep = df.groupby("condition", observed=True)["replicate"].nunique()
    if (n_rep < 2).any():
        print("WARNING: some conditions have only one replicate: "
              f"{', '.join(map(str, n_rep[n_rep < 2].index))}.\n"
              "  Replicate-level tests are impossible. Only cell-level tests are\n"
              "  computed: their p-values treat every cell as independent and\n"
              "  overstate significance. Use them as descriptive only.")
        return "cells"
    if (n_rep < min_replicates).any():
        print(f"WARNING: some conditions have fewer than {min_replicates} replicates: "
              f"{', '.join(map(str, n_rep[n_rep < min_replicates].index))}.\n"
              "  Replicate-level tests have very little power.")
    else:
        print(f"Design OK: every condition has >= {min_replicates} replicates.")
    return "replicates"


# =====================================================
# 2. EASYFRAP MATH
# =====================================================

FIT_START = {
    "single": [0.85, 0.5, 0.563],               # I0, a, b
    "double": [0.85, 0.5, 0.563, 0.316, 0.36],  # I0, a, b, g, d
}
FIT_PARAMS = {"single": ["I0", "a", "b"], "double": ["I0", "a", "b", "g", "d"]}


def single_exp(t, I0, a, b):
    """Single-term recovery: I0 - a exp(-b t)."""
    return I0 - a * np.exp(-b * t)


def double_exp(t, I0, a, b, g, d):
    """Double-term recovery: I0 - a exp(-b t) - g exp(-d t)."""
    return I0 - a * np.exp(-b * t) - g * np.exp(-d * t)


MODELS = {"single": single_exp, "double": double_exp}


def split_frames(n, n_prebleach, n_delete_initial=0, n_bleach=0):
    """Index arrays (pre, bleach, post) of a trace with n frames.

    pre    : frames n_delete_initial .. n_prebleach-1 (the first
             n_delete_initial pre-bleach frames are ignored everywhere)
    bleach : the next n_bleach frames (taken during the bleach; ignored)
    post   : the rest; post[0] is t_bleach, the first post-bleach frame
    """
    if not 0 <= n_delete_initial < n_prebleach:
        raise ValueError("need 0 <= n_delete_initial < n_prebleach")
    first_post = n_prebleach + n_bleach
    if first_post >= n:
        raise ValueError(f"only {n} frames: no post-bleach frames")
    return (np.arange(n_delete_initial, n_prebleach),
            np.arange(n_prebleach, first_post),
            np.arange(first_post, n))


def normalize(trace, n_prebleach, n_delete_initial=0, n_bleach=0, gr_points=10):
    """EasyFRAP background subtraction, bleaching depth, gap ratio and the two
    normalizations of one cell. Returns a dict of arrays and numbers."""
    pre, _, post = split_frames(len(trace), n_prebleach, n_delete_initial, n_bleach)
    i1 = (trace["Bleached"] - trace["Background"]).to_numpy(float)    # I1'
    i2 = (trace["Unbleached"] - trace["Background"]).to_numpy(float)  # I2'
    i1_pre, i2_pre = i1[pre].mean(), i2[pre].mean()

    with np.errstate(divide="ignore", invalid="ignore"):
        double = (i2_pre / i2) * (i1 / i1_pre)
        post0 = double[post[0]]
        fullscale = (double - post0) / (1 - post0)
    return dict(
        pre=pre, post=post,
        i1=i1, i2=i2,
        bleaching_depth=(i1_pre - i1[post[0]]) / i1_pre,
        gap_ratio=i2[post[:gr_points]].mean() / i2_pre,
        nucleus_mfi=i2_pre,                     # background-subtracted, pre-bleach
        double=double, fullscale=fullscale,
    )


def fit_recovery(t, y, model="single"):
    """Least-squares fit of the post-bleach curve (t = 0 at the first point).

    EasyFRAP uses R's nls (NL2SOL) with the start values FIT_START; here
    scipy's trust-region fit from the same start values, with the rates
    b and d kept >= 0. Returns (params dict, R-square), NaNs if it fails.
    """
    f = MODELS[model]
    names = FIT_PARAMS[model]
    ok = np.isfinite(t) & np.isfinite(y)
    t, y = t[ok], y[ok]
    nan = ({n: np.nan for n in names}, np.nan)
    if len(t) < len(names) + 1:
        return nan
    lower = [-np.inf if n not in ("b", "d") else 0 for n in names]
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            p, _ = curve_fit(f, t, y, p0=FIT_START[model], bounds=(lower, np.inf),
                             method="trf", maxfev=10_000)
    except (RuntimeError, ValueError):
        return nan
    resid = y - f(t, *p)
    sst = np.sum((y - y.mean()) ** 2)
    r2 = 1 - np.sum(resid ** 2) / sst if sst > 0 else np.nan
    return dict(zip(names, p)), r2


def recovery_parameters(params, model, normalization, t_max):
    """Mobile fraction and T-half from fitted parameters (easyFRAP formulas).

    t_max: last post-bleach time; T-half of a double-term fit is searched up
    to 100 * t_max.
    """
    if not np.isfinite(params["I0"]):
        return np.nan, np.nan
    I0 = params["I0"]
    Ia = I0 - params["a"] - (params["g"] if model == "double" else 0)  # fit at t = 0
    if normalization == "fullscale":
        mf = I0
        target = I0 / 2
    else:
        mf = (I0 - Ia) / (1 - Ia) if Ia != 1 else np.nan
        target = (I0 + Ia) / 2

    if model == "single":
        t_half = np.log(2) / params["b"] if params["b"] > 0 else np.nan
    else:
        f = lambda t: double_exp(t, **params) - target
        hi = 100 * max(t_max, 1e-9)
        try:
            t_half = brentq(f, 0, hi) if f(0) * f(hi) < 0 else np.nan
        except ValueError:
            t_half = np.nan
    return mf, t_half


def analyze_cell(trace, n_prebleach, n_delete_initial=0, n_bleach=0, max_frames=None,
                 normalization="fullscale", model="single", gr_points=10):
    """Full easyFRAP analysis of one cell.

    Returns (row, curve):
    row   : bleaching_depth, gap_ratio, nucleus_mfi, fit parameters,
            mobile_fraction, immobile_fraction, t_half, r2
    curve : one row per frame: frame (1, 2, ...), frame_post (frame number
            from the first post-bleach frame, which is 0), time, t (time from
            the first post-bleach frame), phase (pre / bleach / post / deleted), double, fullscale,
            fit (fitted curve on the post-bleach frames)
    """
    if normalization not in ("fullscale", "double"):
        raise ValueError('normalization must be "fullscale" or "double"')
    if model not in MODELS:
        raise ValueError('model must be "single" or "double"')
    if max_frames:
        trace = trace.iloc[:max_frames]
    norm = normalize(trace, n_prebleach, n_delete_initial, n_bleach, gr_points)
    time = trace["Time"].to_numpy(float)
    post = norm["post"]
    t = time - time[post[0]]

    y = norm[normalization]
    params, r2 = fit_recovery(t[post], y[post], model)
    mf, t_half = recovery_parameters(params, model, normalization, t[post][-1])

    phase = np.full(len(trace), "bleach", dtype=object)
    phase[:n_delete_initial] = "deleted"
    phase[norm["pre"]] = "pre"
    phase[post] = "post"
    fit = np.full(len(trace), np.nan)
    if np.isfinite(params[FIT_PARAMS[model][0]]):
        fit[post] = MODELS[model](t[post], *params.values())

    row = dict(n_frames=len(trace), n_prebleach=n_prebleach, bleaching_depth=norm["bleaching_depth"],
               gap_ratio=norm["gap_ratio"], nucleus_mfi=norm["nucleus_mfi"],
               **params, mobile_fraction=mf, immobile_fraction=1 - mf,
               t_half=t_half, r2=r2, fit_ok=bool(np.isfinite(r2)))
    curve = pd.DataFrame(dict(frame=np.arange(1, len(trace) + 1),
                              frame_post=np.arange(len(trace)) - post[0], time=time, t=t,
                              phase=phase, double=norm["double"],
                              fullscale=norm["fullscale"], fit=fit))
    return row, curve


def analyze_all(cells, **params):
    """analyze_cell for every cell. `params` are the defaults; the frame
    settings of a sample in `data` (see load_samples), such as its
    n_prebleach, override them.
    Returns (results, curves):
    results : one row per cell
    curves  : one row per cell x frame (long format)
    """
    rows, curves = [], []
    for c in cells:
        try:
            row, curve = analyze_cell(c["trace"], **{**params, **c.get("params", {})})
        except ValueError as e:
            warnings.warn(f"{c['cell']}: {e}; skipped")
            continue
        ids = dict(condition=c["condition"], replicate=c["replicate"], cell=c["cell"])
        rows.append({**ids, **row})
        curves.append(curve.assign(**ids))
    order = cells[0]["order"] if cells else []
    results = pd.DataFrame(rows)
    curves = pd.concat(curves, ignore_index=True) if curves else pd.DataFrame()
    for df in (results, curves):
        if len(df):
            df["condition"] = pd.Categorical(df["condition"], categories=order, ordered=True)
    first = ["condition", "replicate", "cell"]
    curves = curves[first + [c for c in curves.columns if c not in first]] if len(curves) else curves
    return results, curves


def apply_qc(results, min_r2=None, min_bleaching_depth=None, min_gap_ratio=None,
             max_nucleus_mfi=None):
    """Add a `qc_fail` column (reasons; empty = kept) and return (results, kept).

    A threshold of None is not applied. Failed fits always fail.
    """
    res = results.copy()
    reasons = [[] for _ in range(len(res))]
    checks = [
        (~res["fit_ok"], "fit failed"),
        (res["r2"] < min_r2 if min_r2 is not None else None, f"R2 < {min_r2}"),
        (res["bleaching_depth"] < min_bleaching_depth if min_bleaching_depth is not None else None,
         f"bleaching depth < {min_bleaching_depth}"),
        (res["gap_ratio"] < min_gap_ratio if min_gap_ratio is not None else None,
         f"gap ratio < {min_gap_ratio}"),
        (res["nucleus_mfi"] > max_nucleus_mfi if max_nucleus_mfi is not None else None,
         f"nucleus MFI > {max_nucleus_mfi}"),
    ]
    for mask, text in checks:
        if mask is None:
            continue
        for i in np.flatnonzero(mask.to_numpy()):
            reasons[i].append(text)
    res["qc_fail"] = ["; ".join(r) for r in reasons]
    return res, res[res["qc_fail"] == ""].copy()


def qc_table(results):
    """Cells kept / excluded per condition and replicate."""
    t = (results.assign(kept=results["qc_fail"] == "")
                .groupby(["condition", "replicate"], observed=True)["kept"]
                .agg(n_cells="size", kept="sum"))
    t["excluded"] = t["n_cells"] - t["kept"]
    return t


# =====================================================
# 3. MEAN CURVES
# =====================================================

def mean_curves(curves, kept, value="fullscale", stat="mean"):
    """Mean recovery curve of every condition.

    Cells are aligned on the first post-bleach frame (frame_post = 0), so
    samples with different numbers of pre-bleach frames can be combined (the
    same frame interval is assumed); the time of a frame is the median over
    the cells. With >= 2 replicates
    the curve is the mean of the replicate means and the band the SD between
    replicates; with one replicate, the mean of the cells and the SD between
    cells. Only cells in `kept` are used.
    """
    keys = kept[["condition", "replicate", "cell"]].astype(str)
    sub = curves.merge(keys, on=["replicate", "cell"], suffixes=("", "_k"))
    sub = sub[sub["condition"].astype(str) == sub["condition_k"]].drop(columns="condition_k")
    sub = sub[sub["phase"].isin(["pre", "post"])]
    out = []
    for cond, g in sub.groupby("condition", observed=True):
        n_post = g.groupby(["replicate", "cell"])["frame_post"].max() + 1
        if n_post.nunique() > 1:
            warnings.warn(f"{cond}: cells have different numbers of post-bleach frames "
                          f"({n_post.min()}-{n_post.max()}); the end of the mean curve has fewer cells")
        reps = g.groupby(["replicate", "frame_post"])[value].agg(stat).unstack("replicate")
        time = g.groupby("frame_post")["t"].median()
        n_cells = g.groupby("frame_post")["cell"].nunique()
        if reps.shape[1] >= 2:
            centre, spread, level = reps.mean(axis=1), reps.std(axis=1, ddof=1), "replicates"
        else:
            cell_vals = g.groupby("frame_post")[value]
            centre, spread, level = cell_vals.agg(stat), cell_vals.std(ddof=1), "cells"
        out.append(pd.DataFrame(dict(condition=cond, frame_post=time.index, t=time.values,
                                     phase=g.groupby("frame_post")["phase"].first().values,
                                     mean=centre.values, sd=spread.values,
                                     n_cells=n_cells.values, n_replicates=reps.shape[1],
                                     sd_between=level)))
    res = pd.concat(out, ignore_index=True)
    res["condition"] = pd.Categorical(res["condition"], categories=curves["condition"].cat.categories,
                                      ordered=True)
    return res


def fit_mean_curves(mean_df, normalization="fullscale", model="single"):
    """Fit every condition's mean curve (easyFRAP's "fit mean curve")."""
    rows = []
    for cond, g in mean_df.groupby("condition", observed=True):
        post = g[g["phase"] == "post"]
        params, r2 = fit_recovery(post["t"].to_numpy(float), post["mean"].to_numpy(float), model)
        mf, t_half = recovery_parameters(params, model, normalization, post["t"].max())
        rows.append(dict(condition=cond, **params, mobile_fraction=mf,
                         immobile_fraction=1 - mf, t_half=t_half, r2=r2))
    return pd.DataFrame(rows)


# =====================================================
# 4. STATISTICS (from the foci project, METRICS_utils.py)
# =====================================================

P_ADJUST_NAMES = {
    "holm": "Holm", "bonferroni": "Bonferroni", "fdr_bh": "Benjamini–Hochberg",
    "fdr_by": "Benjamini–Yekutieli", "sidak": "Šidák", "holm-sidak": "Holm–Šidák",
}

TEST_CAPTIONS = {"p_adj": "corrected p-values"}


def test_caption(q_col):
    """One-line description of the test behind a p-value column."""
    return TEST_CAPTIONS.get(q_col, q_col)


def stars(q):
    """Significance stars for a p-value."""
    if pd.isna(q):
        return ""
    return "***" if q < 0.001 else "**" if q < 0.01 else "*" if q < 0.05 else "ns"


def _adjust(p, method):
    """Corrected p-values for a Series of p-values; NaN stays NaN."""
    out = pd.Series(np.nan, index=p.index)
    ok = p.notna()
    if ok.any():
        out[ok] = multipletests(p[ok], method=method)[1]
    return out


def replicate_means(df, metric, stat="mean"):
    """Replicate x condition table: the mean (or median) of the cells of each replicate."""
    return (df.dropna(subset=[metric])
              .groupby(["replicate", "condition"], observed=True)[metric]
              .agg(stat).unstack("condition"))


def friedman_tests(df, metrics, stat="mean", p_adjust="fdr_bh", n_resamples=99_999, seed=0):
    """Friedman test on the means of replicates: does ANY condition differ?

    Conditions are ranked inside each replicate, so shifts of a whole replicate
    (day) don't matter. Only replicates that contain every condition are used.
    p_friedman by permutation (valid for few replicates); Kendall_W = agreement
    of the ranking between replicates (0-1); p_friedman_adj corrected over the
    metrics with `p_adjust`.
    """
    rows = []
    for metric in metrics:
        wide = replicate_means(df, metric, stat).reindex(columns=df["condition"].cat.categories)
        wide = wide.dropna()
        n, k = wide.shape
        row = dict(metric=metric, n_conditions=k, n_replicates=n,
                   Chi2=np.nan, Kendall_W=np.nan, p_friedman=np.nan)
        if n >= 2 and k >= 2:
            ranks = stats.rankdata(wide.to_numpy(float), axis=1)
            centre = n * (k + 1) / 2
            spread = np.sum((ranks.sum(axis=0) - centre) ** 2)
            largest = n * np.sum((ranks - (k + 1) / 2) ** 2)
            if largest > 0:
                rng = np.random.default_rng(seed)
                sums = sum(rng.permuted(np.tile(r, (n_resamples, 1)), axis=1) for r in ranks)
                extreme = np.sum(np.sum((sums - centre) ** 2, axis=1) >= spread - 1e-9)
                row.update(Kendall_W=spread / largest, Chi2=n * (k - 1) * spread / largest,
                           p_friedman=(extreme + 1) / (n_resamples + 1))
        rows.append(row)
    res = pd.DataFrame(rows)
    res["p_friedman_adj"] = _adjust(res["p_friedman"], p_adjust)
    return res


def replicate_tests(df, metrics, reference, stat="mean", correction="dunnett",
                    alpha=0.05, seed=0):
    """Each condition vs `reference` on the means of replicates (n = replicates).

    Model, per metric: log(replicate mean) = condition + replicate. The
    replicate term removes day-to-day shifts (with two conditions this is the
    paired t-test on log means); the log turns differences into fold changes.
    Replicate IDs must mean the same experiment in every condition.

    One row per metric x condition: mean, mean_baseline, fold (condition /
    reference), ci_low/ci_high (simultaneous for "dunnett"), same_direction,
    p_raw, p_adj (corrected over the conditions of the metric), F, p_F.
    """
    rows = []
    for metric in metrics:
        wide = replicate_means(df, metric, stat)
        if reference not in wide.columns:
            raise ValueError(f"reference {reference!r} has no values for {metric}")
        others = [c for c in df["condition"].cat.categories if c in wide.columns and c != reference]
        long = wide[[reference, *others]].stack().dropna()
        reps = long.index.get_level_values(0).to_numpy()
        conds = long.index.get_level_values(1).to_numpy()
        k = len(others)
        first = len(rows)
        for c in others:
            ratio = (wide[c] / wide[reference]).dropna()
            up, down = (ratio > 1).all(), (ratio < 1).all()
            rows.append(dict(
                metric=metric, condition=c, baseline=reference,
                n_rep=int(wide[c].notna().sum()), n_rep_baseline=int(wide[reference].notna().sum()),
                n_cells=int(df.loc[df["condition"] == c, metric].notna().sum()),
                n_cells_baseline=int(df.loc[df["condition"] == reference, metric].notna().sum()),
                mean=wide[c].mean(), mean_baseline=wide[reference].mean(),
                fold=np.nan, ci_low=np.nan, ci_high=np.nan, direction="",
                same_direction=bool(len(ratio) and (up or down)),
                t=np.nan, df=np.nan, p_raw=np.nan, p_adj=np.nan, F=np.nan, p_F=np.nan))
        if k == 0:
            continue
        if (long <= 0).any():
            warnings.warn(f"{metric}: a replicate mean is <= 0, no test on the log scale")
            continue

        y = np.log(long.to_numpy(float))
        block = np.column_stack([np.ones(len(y))] +
                                [(reps == r).astype(float) for r in pd.unique(reps)[1:]])
        X = np.hstack([block, np.column_stack([(conds == c).astype(float) for c in others])])
        if np.linalg.matrix_rank(X) < X.shape[1]:
            raise ValueError(f"{metric}: some conditions share no replicate with the reference; "
                             "use the same replicate IDs across conditions")
        beta = np.linalg.lstsq(X, y, rcond=None)[0]
        effect = beta[-k:]
        dof = len(y) - X.shape[1]
        rss = float(np.sum((y - X @ beta) ** 2))
        se = t = p = p_adj = crit = np.full(k, np.nan)
        F = p_F = np.nan
        if dof >= 1 and rss > 1e-20:
            cov = np.linalg.inv(X.T @ X)[-k:, -k:]
            se = np.sqrt(rss / dof * np.diag(cov))
            t = effect / se
            p = 2 * stats.t.sf(np.abs(t), dof)
            rss0 = float(np.sum((y - block @ np.linalg.lstsq(block, y, rcond=None)[0]) ** 2))
            F = (rss0 - rss) / k / (rss / dof)
            p_F = float(stats.f.sf(F, k, dof))
            crit = stats.t.ppf(1 - alpha / 2, dof)
            if correction == "dunnett" and k > 1:
                corr = cov / np.sqrt(np.outer(np.diag(cov), np.diag(cov)))
                mvt = stats.multivariate_t(shape=corr, df=dof, seed=seed)
                p_adj = np.array([
                    1 - mvt.cdf(np.full(k, abs(v)), lower_limit=np.full(k, -abs(v)),
                                maxpts=200_000, random_state=np.random.default_rng(seed))
                    for v in t])
                p_adj = np.clip(p_adj, p, 1)
                crit = np.quantile(np.abs(mvt.rvs(400_000, random_state=seed)).max(axis=1), 1 - alpha)
            elif correction in ("dunnett", None):
                p_adj = p
            else:
                p_adj = multipletests(p, method=correction)[1]
        low, high = np.exp(effect - crit * se), np.exp(effect + crit * se)
        for i in range(k):
            rows[first + i].update(
                fold=np.exp(effect[i]), ci_low=low[i], ci_high=high[i],
                direction="higher" if effect[i] > 0 else "lower" if effect[i] < 0 else "equal",
                t=t[i], df=dof, p_raw=p[i], p_adj=p_adj[i], F=F, p_F=p_F)
    name = {"dunnett": "Dunnett-corrected", None: "uncorrected"}.get(
        correction, f"{P_ADJUST_NAMES.get(correction, correction)}-corrected")
    stat_name = stat if isinstance(stat, str) else getattr(stat, "label", getattr(stat, "__name__", "value"))
    TEST_CAPTIONS["p_adj"] = f"each condition vs {reference} on replicate {stat_name}s, {name}"
    return pd.DataFrame(rows)


def cell_tests(df, metrics, reference, p_adjust="holm"):
    """Fallback with one replicate: Mann-Whitney U on cells, each condition vs
    `reference`, corrected over the conditions of each metric. Descriptive:
    cells of one experiment are not independent replicates."""
    rows = []
    others = [c for c in df["condition"].cat.categories if c != reference]
    for metric in metrics:
        xb = df.loc[df["condition"] == reference, metric].dropna().to_numpy(float)
        for c in others:
            xa = df.loc[df["condition"] == c, metric].dropna().to_numpy(float)
            row = dict(metric=metric, condition=c, baseline=reference,
                       n_cells=len(xa), n_cells_baseline=len(xb),
                       mean=xa.mean() if len(xa) else np.nan,
                       mean_baseline=xb.mean() if len(xb) else np.nan,
                       median=np.median(xa) if len(xa) else np.nan,
                       median_baseline=np.median(xb) if len(xb) else np.nan,
                       U=np.nan, direction="", p_raw=np.nan)
            if len(xa) and len(xb) and np.ptp(np.concatenate([xa, xb])) > 0:
                out = stats.mannwhitneyu(xa, xb, alternative="two-sided")
                centre = len(xa) * len(xb) / 2
                row.update(U=out.statistic, p_raw=out.pvalue,
                           direction="higher" if out.statistic > centre
                           else "lower" if out.statistic < centre else "equal")
            rows.append(row)
    res = pd.DataFrame(rows)
    if res.empty:
        return res
    res["p_adj"] = res.groupby("metric", sort=False)["p_raw"].transform(lambda p: _adjust(p, p_adjust))
    TEST_CAPTIONS["p_adj"] = (f"Mann–Whitney U on cells vs {reference}, "
                              f"{P_ADJUST_NAMES.get(p_adjust, p_adjust)}-corrected (descriptive)")
    return res


# ---- spread between cells ----

def cv(x):
    """Coefficient of variation: SD / mean (SD with ddof=1). NaN for < 2 values."""
    x = pd.Series(x, dtype=float).dropna()
    return x.std(ddof=1) / x.mean() if len(x) >= 2 and x.mean() != 0 else np.nan
cv.label = "CV"


def qcd(x):
    """Quartile coefficient of dispersion: (Q3 - Q1) / (Q3 + Q1). A robust CV,
    little affected by a few outlier cells. NaN for < 4 values."""
    x = pd.Series(x, dtype=float).dropna()
    if len(x) < 4:
        return np.nan
    q1, q3 = x.quantile([0.25, 0.75])
    return (q3 - q1) / (q3 + q1) if (q3 + q1) != 0 else np.nan
qcd.label = "QCD"

SPREAD_MEASURES = {"cv": cv, "qcd": qcd}


def spread_table(df, metrics):
    """Spread of the cells of every sample, one row per metric x condition x replicate:
    n_cells, mean, median, sd, iqr, cv (SD/mean), qcd ((Q3-Q1)/(Q3+Q1))."""
    rows = []
    for metric in metrics:
        sub = df.dropna(subset=[metric])
        for (cond, rep), g in sub.groupby(["condition", "replicate"], observed=True):
            x = g[metric].astype(float)
            rows.append(dict(metric=metric, condition=cond, replicate=rep, n_cells=len(x),
                             mean=x.mean(), median=x.median(),
                             sd=x.std(ddof=1) if len(x) > 1 else np.nan,
                             iqr=x.quantile(0.75) - x.quantile(0.25),
                             cv=cv(x), qcd=qcd(x)))
    res = pd.DataFrame(rows)
    if len(res):
        res["condition"] = pd.Categorical(res["condition"],
                                          categories=df["condition"].cat.categories)
    return res


def spread_summary(spread, measure="cv"):
    """Per metric x condition: mean and SD of the replicate spreads, and n replicates."""
    return (spread.groupby(["metric", "condition"], observed=True, sort=False)[measure]
                  .agg(n_rep="count", mean="mean", sd="std")
                  .add_prefix(f"{measure}_").rename(columns={f"{measure}_n_rep": "n_rep"})
                  .reset_index())


def spread_tests(df, metrics, reference, measure="cv", correction="dunnett", alpha=0.05):
    """Is the cell-to-cell spread different from `reference`? The spread
    (`measure`: "cv" or "qcd") is computed inside every replicate and compared
    with the same model as `replicate_tests`: log(spread) = condition +
    replicate, n = replicates. fold = spread ratio condition / reference
    (> 1: the condition is more heterogeneous)."""
    res = replicate_tests(df, metrics, reference, stat=SPREAD_MEASURES[measure],
                          correction=correction, alpha=alpha)
    return res.rename(columns={"mean": f"{measure}", "mean_baseline": f"{measure}_baseline"})


def plot_spread(spread, metrics, measure="cv", results=None, names=None, ncols=3, height=3.0):
    """Spread of every replicate per condition, one panel per metric.

    dots      : spread (CV or QCD) of the cells of one replicate, coloured by replicate
    black bar : mean of the replicates; error bar = SD between replicates
    stars     : p_adj of `results` (each condition vs the reference), above the condition
    """
    metrics = [m for m in metrics if m in set(spread["metric"])]
    conditions = [c for c in spread["condition"].cat.categories if (spread["condition"] == c).any()]
    replicates = sorted(spread["replicate"].unique(), key=str)
    rep_pal = dict(zip(replicates, sns.color_palette("colorblind", len(replicates))))
    ncols = min(ncols, len(metrics))
    nrows = int(np.ceil(len(metrics) / ncols))
    offsets = dict(zip(replicates, np.linspace(-0.15, 0.15, len(replicates))
                       if len(replicates) > 1 else [0.0]))
    with plt.rc_context(STYLE):
        fig, axes = plt.subplots(nrows, ncols, squeeze=False,
                                 figsize=(ncols * (0.9 + 0.6 * len(conditions)), nrows * height))
        for ax, metric in zip(axes.flat, metrics):
            sub = spread[spread["metric"] == metric]
            top = sub[measure].max()
            for i, cond in enumerate(conditions):
                vals = sub[sub["condition"] == cond]
                for _, r in vals.iterrows():
                    ax.scatter(i + offsets[r["replicate"]], r[measure], s=45,
                               color=rep_pal[r["replicate"]], edgecolor="black",
                               linewidths=0.7, zorder=3)
                v = vals[measure].dropna()
                if len(v):
                    ax.plot([i - 0.28, i + 0.28], [v.mean()] * 2, color="black", lw=1.6, zorder=4)
                    if len(v) > 1:
                        ax.errorbar(i, v.mean(), yerr=v.std(ddof=1), color="black",
                                    capsize=4, lw=1, zorder=4)
                if results is not None:
                    hit = results[(results["metric"] == metric) & (results["condition"] == cond)]
                    if len(hit) and pd.notna(hit["p_adj"].iloc[0]):
                        ax.text(i, top * 1.08, stars(hit["p_adj"].iloc[0]), ha="center",
                                va="bottom", fontsize=9)
            ax.set_ylim(0, top * 1.25 if pd.notna(top) and top > 0 else 1)
            ax.set_xticks(range(len(conditions)), conditions,
                          rotation=45 if len(conditions) > 4 else 0,
                          ha="right" if len(conditions) > 4 else "center")
            ax.set_title(pretty(metric, names))
            ax.set_ylabel(f"{SPREAD_MEASURES[measure].label} between cells")
            sns.despine(ax=ax)
        for ax in list(axes.flat)[len(metrics):]:
            ax.axis("off")
        handles = [plt.Line2D([], [], marker="o", linestyle="", markersize=6, color=c,
                              markeredgecolor="black", label=f"Replicate {r}")
                   for r, c in rep_pal.items()]
        h = fig.get_figheight()
        fig.legend(handles=handles, loc="upper center", ncol=len(handles), bbox_to_anchor=(0.5, 1))
        fig.tight_layout(rect=(0, 0, 1, 1 - 0.35 / h), w_pad=2)
    return fig


def expression_correlation(df, metrics, expr_col="nucleus_mfi"):
    """Spearman rho (and p) of each metric with `expr_col` (default: expression
    level), per condition."""
    rows = []
    for metric in metrics:
        for cond, g in df.groupby("condition", observed=True):
            g = g[[metric, expr_col]].dropna()
            r = stats.spearmanr(g[metric], g[expr_col]) if len(g) >= 5 else None
            rows.append(dict(metric=metric, condition=cond, n_cells=len(g),
                             rho=r.statistic if r else np.nan, p=r.pvalue if r else np.nan))
    return pd.DataFrame(rows)


# ---- metric adjusted for bleaching depth (construct x depth) ----

def depth_model(df, metrics, reference, depth_col="bleaching_depth", depth_ref=None,
                step=0.1, log=True, correction="fdr_bh", alpha=0.05):
    """Each condition vs `reference`, with the metric adjusted for bleaching depth.

    Mixed model on cells, per metric:
        log(metric) = condition + depth + condition:depth + replicate + (1 | sample)
    depth is centred at `depth_ref` (default: median depth of all cells) and
    counted in units of `step` (0.1). The random intercept of every sample
    (condition x replicate) keeps the cells of one dish from counting as
    independent replicates; the fixed replicate term removes day-to-day shifts.

    Two questions per condition, each corrected over the conditions with
    `correction` ("dunnett" is replaced by "holm"):
      fold   : metric of the condition / reference at the same depth (depth_ref)
               -> does the construct differ once depth is accounted for?
      slope_ratio : (1 + depth effect of the condition) / (1 + depth effect of the
               reference), per `step` -> does depth affect the two differently?
    `slope` and `slope_baseline` are the fold change of the metric per `step`
    of depth (1.10 = +10 % per 0.1 deeper bleach). `p_slope_any` tests all the
    interactions together (Wald): does any condition have a different slope?

    p for `fold` uses a t distribution with df = samples - sample-level
    parameters (the condition effect is estimated between samples); p for the
    slopes uses df = cells - parameters (estimated within samples).
    `ref_in_range` is False when depth_ref lies outside the depths of the
    condition or of the reference: the fold is then an extrapolation.
    `sample_sd`: SD of the random sample intercepts (log scale); 0 means the
    dishes vary no more than the replicate term already explains.
    The fits are kept in res.attrs["fits"] for `plot_depth_model`.
    """
    from statsmodels.regression.mixed_linear_model import MixedLM

    conditions = [c for c in df["condition"].cat.categories if (df["condition"] == c).any()]
    if reference not in conditions:
        raise ValueError(f"reference {reference!r} not in the data")
    others = [c for c in conditions if c != reference]
    k = len(others)
    method = "holm" if correction == "dunnett" else correction   # no Dunnett for mixed models
    rows, fits = [], {}
    for metric in metrics:
        d = df.dropna(subset=[metric, depth_col]).copy()
        if log:
            d = d[d[metric] > 0]
        ref_depth = float(d[depth_col].median()) if depth_ref is None else float(depth_ref)
        y = np.log(d[metric].to_numpy(float)) if log else d[metric].to_numpy(float)
        dc = (d[depth_col].to_numpy(float) - ref_depth) / step
        cond = d["condition"].astype(str).to_numpy()
        rep = d["replicate"].astype(str).to_numpy()
        reps = list(pd.unique(rep))
        groups = pd.Series(cond).str.cat(pd.Series(rep), sep="|").to_numpy()

        cols = {"Intercept": np.ones(len(y))}
        cols.update({f"rep[{r}]": (rep == r).astype(float) for r in reps[1:]})
        cols.update({f"cond[{c}]": (cond == c).astype(float) for c in others})
        cols["depth"] = dc
        cols.update({f"cond[{c}]:depth": (cond == c) * dc for c in others})
        X = pd.DataFrame(cols)
        if np.linalg.matrix_rank(X.to_numpy()) < X.shape[1]:
            raise ValueError(f"{metric}: design is not estimable (a condition with < 2 depths, "
                             "or replicate IDs that don't match across conditions)")
        # default optimizer first; when the sample variance sits at 0 (no extra
        # dish-to-dish variation) the gradient optimizers stop at the boundary,
        # derivative-free ones reach the same optimum and converge
        model = MixedLM(y, X, groups=groups)
        for optimizer in ("bfgs", "powell", "nm"):
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                try:
                    fit = model.fit(reml=True, method=optimizer)
                except (np.linalg.LinAlgError, ValueError):
                    continue
            converged = bool(fit.converged) and not any("converge" in str(w.message).lower()
                                                         for w in caught)
            if converged:
                break
        if not converged:
            warnings.warn(f"{metric}: the mixed model did not fully converge; check the results")
        p = X.shape[1]
        beta = fit.fe_params.to_numpy()
        cov = fit.cov_params().iloc[:p, :p].to_numpy()
        names = list(X.columns)
        ix = {n: i for i, n in enumerate(names)}
        n_samples = len(pd.unique(groups))
        df_between = max(n_samples - (1 + len(reps) - 1 + k), 1)
        df_within = max(len(y) - p - n_samples + 1, 1)

        # Wald test of all interactions
        ii = [ix[f"cond[{c}]:depth"] for c in others]
        b_int = beta[ii]
        try:
            chi2 = float(b_int @ np.linalg.solve(cov[np.ix_(ii, ii)], b_int))
            p_any = float(stats.chi2.sf(chi2, k)) if k else np.nan
        except np.linalg.LinAlgError:
            p_any = np.nan

        def est(vec, dof):
            e = float(vec @ beta)
            se = float(np.sqrt(vec @ cov @ vec))
            t = e / se if se > 0 else np.nan
            crit = stats.t.ppf(1 - alpha / 2, dof)
            return e, e - crit * se, e + crit * se, float(2 * stats.t.sf(abs(t), dof))

        # reference level at depth_ref, averaged over the replicates
        base = np.zeros(p)
        base[0] = 1
        for r in reps[1:]:
            base[ix[f"rep[{r}]"]] = 1 / len(reps)
        tr = np.exp if log else (lambda v: v)
        dep = d.groupby("condition", observed=True)[depth_col].agg(["min", "max"])
        e_slope_ref = np.zeros(p)
        e_slope_ref[ix["depth"]] = 1
        s_ref = est(e_slope_ref, df_within)
        first = len(rows)
        for c in others:
            e_c = np.zeros(p)
            e_c[ix[f"cond[{c}]"]] = 1
            e_i = np.zeros(p)
            e_i[ix[f"cond[{c}]:depth"]] = 1
            f = est(e_c, df_between)
            s = est(e_i, df_within)
            slope_c = est(e_slope_ref + e_i, df_within)
            inside = all(dep.loc[x, "min"] <= ref_depth <= dep.loc[x, "max"] for x in (c, reference))
            rows.append(dict(
                metric=metric, condition=c, baseline=reference,
                n_cells=int((cond == c).sum()), n_cells_baseline=int((cond == reference).sum()),
                depth_ref=ref_depth, ref_in_range=inside,
                adj_mean=float(tr(base @ beta + f[0])), adj_mean_baseline=float(tr(base @ beta)),
                fold=float(tr(f[0])), ci_low=float(tr(f[1])), ci_high=float(tr(f[2])),
                p_raw=f[3], p_adj=np.nan,
                slope=float(tr(slope_c[0])), slope_baseline=float(tr(s_ref[0])),
                p_slope_baseline=s_ref[3],
                slope_ratio=float(tr(s[0])), slope_ci_low=float(tr(s[1])),
                slope_ci_high=float(tr(s[2])), p_slope_raw=s[3], p_slope_adj=np.nan,
                p_slope_any=p_any, sample_sd=float(np.sqrt(max(fit.cov_re.iloc[0, 0], 0))),
                converged=converged))
        block = pd.DataFrame(rows[first:])
        if len(block):
            for raw, adj in (("p_raw", "p_adj"), ("p_slope_raw", "p_slope_adj")):
                padj = block[raw] if method is None or k == 1 else _adjust(block[raw], method)
                for i, v in enumerate(padj):
                    rows[first + i][adj] = float(v)
        fits[metric] = dict(beta=beta, cov=cov, names=names, base=base, depth_ref=ref_depth,
                            step=step, log=log, reference=reference, depth_col=depth_col,
                            df_within=df_within, alpha=alpha)
    res = pd.DataFrame(rows)
    res.attrs["fits"] = fits
    name = P_ADJUST_NAMES.get(method, method) if method is not None else "uncorrected"
    TEST_CAPTIONS["p_adj_depth"] = (f"each condition vs {reference} at the same bleaching depth "
                                    f"(mixed model on cells), {name}-corrected")
    return res


# =====================================================
# 5. PLOTS
# =====================================================

DISPLAY_NAMES = {
    "mobile_fraction": "Mobile fraction",
    "immobile_fraction": "Immobile fraction",
    "t_half": "T-half",
    "bleaching_depth": "Bleaching depth",
    "gap_ratio": "Gap ratio",
    "r2": "R²",
    "nucleus_mfi": "Nuclear intensity",
}


def pretty(metric, names=None):
    """Display name of a metric."""
    names = names or {}
    return names.get(metric) or DISPLAY_NAMES.get(metric) or metric.replace("_", " ").capitalize()


# Publication style: Arial/Helvetica if installed, editable text in PDF/SVG
STYLE = {
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "font.size": 9,
    "axes.titlesize": 10,
    "axes.titleweight": "bold",
    "axes.labelsize": 9,
    "axes.labelcolor": "#222222",
    "axes.edgecolor": "#444444",
    "axes.linewidth": 0.8,
    "axes.grid": False,
    "axes.axisbelow": True,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "xtick.color": "#333333",
    "ytick.color": "#333333",
    "xtick.major.width": 0.8,
    "ytick.major.width": 0.8,
    "legend.fontsize": 8,
    "legend.frameon": False,
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
}

STAR_STYLE = dict(fontsize=13, fontweight="bold", color="#111111")
NS_STYLE = dict(fontsize=8, style="italic", color="#888888")
BRACKET_IN = 0.27      # height of one bracket level, in inches


def condition_palette(conditions):
    """Fixed colour per condition, in the order of the conditions
    (seaborn "colorblind", Okabe-Ito based)."""
    return dict(zip(conditions, sns.color_palette("colorblind", len(conditions))))


def save_figure(fig, folder, name, formats=("pdf", "png"), dpi=300):
    """Save a figure as vector (pdf/svg) and/or raster (png/tiff) files."""
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    for ext in formats:
        fig.savefig(folder / f"{name}.{ext}", dpi=dpi, bbox_inches="tight")


def _bracket_items(comparisons, conditions, q_col, show_ns):
    items = []
    for _, r in comparisons.iterrows():
        if r["condition"] not in conditions or r["baseline"] not in conditions:
            continue
        s = stars(r[q_col])
        if not s or (s == "ns" and not show_ns):
            continue
        items.append(((conditions.index(r["baseline"]), conditions.index(r["condition"])), s))
    return items


def _bracket_levels(pairs):
    """Stack brackets: short spans low, no overlap on a level."""
    order = sorted(range(len(pairs)), key=lambda k: (abs(pairs[k][1] - pairs[k][0]), min(pairs[k])))
    taken, levels = {}, [0] * len(pairs)
    for k in order:
        lo, hi = sorted(pairs[k])
        lvl = 0
        while any(lo < b and a < hi for a, b in taken.get(lvl, [])):
            lvl += 1
        taken.setdefault(lvl, []).append((lo, hi))
        levels[k] = lvl
    return levels


def _draw_brackets(ax, items, log):
    """Raise the y axis to make room, then draw the brackets with their stars."""
    from matplotlib import transforms
    fig_h_in = ax.get_position().height * ax.figure.get_figheight()
    step = BRACKET_IN / fig_h_in
    levels = _bracket_levels([p for p, _ in items]) if items else []
    n_lev = (max(levels) + 1) if levels else 0
    data_frac = max(0.35, 1 - 0.04 - step * max(n_lev, 0.6) - 0.02)
    lo, hi = ax.get_ylim()
    if log:
        llo, lhi = np.log10(lo), np.log10(hi)
        ax.set_ylim(lo, 10 ** (llo + (lhi - llo) / data_frac))
    else:
        ax.set_ylim(lo, lo + (hi - lo) / data_frac)
    trans = transforms.blended_transform_factory(ax.transData, ax.transAxes)
    y0 = data_frac + 0.03
    tick = min(0.022, step * 0.25)
    for ((i, j), s), lvl in zip(items, levels):
        a, b = sorted((i, j))
        y = y0 + lvl * step
        sig = s != "ns"
        colour = "#222222" if sig else "#b3b3b3"
        ax.plot([a + 0.06, a + 0.06, b - 0.06, b - 0.06], [y - tick, y, y, y - tick],
                transform=trans, color=colour, linewidth=1.0 if sig else 0.8,
                clip_on=False, zorder=5, solid_capstyle="butt")
        # stars sit just above the bracket line, "ns" a bit higher
        ax.text((a + b) / 2, y + (0.004 if sig else 0.008), s, transform=trans,
                ha="center", va="bottom", clip_on=False, zorder=6,
                **(STAR_STYLE if sig else NS_STYLE))


def plot_superplots(df, metrics, labels=None, log_metrics=(), ncols=4, height=3.0,
                    results=None, q_col="p_adj", names=None, show_ns="auto",
                    stat="mean", ref_lines=None, panel_width=None):
    """SuperPlot grid, one panel per metric.

    small dots : cells, coloured by replicate (by condition if one replicate)
    big dots   : replicate means (or medians), black edge
    black bar  : mean of the big dots; error bar = SD between replicates
                 (one replicate: SD between cells)
    brackets   : comparisons in `results` with stars from `q_col`
    ref_lines  : {metric: y} dashed grey guide lines (e.g. QC thresholds)
    """
    labels = labels or {}
    ref_lines = ref_lines or {}
    conditions = list(df["condition"].cat.categories)
    conditions = [c for c in conditions if (df["condition"] == c).any()]
    replicates = sorted(df["replicate"].unique(), key=str)
    one_rep = len(replicates) == 1
    cond_pal = condition_palette(conditions)
    rep_pal = dict(zip(replicates, sns.color_palette("colorblind", len(replicates))))
    colour = (lambda cond, rep: cond_pal[cond]) if one_rep else (lambda cond, rep: rep_pal[rep])

    rotate = max(len(str(c)) for c in conditions) > 6 or len(conditions) > 4
    ncols = min(ncols, len(metrics))
    nrows = int(np.ceil(len(metrics) / ncols))
    brackets, max_levels = {}, 0
    if results is not None and len(results):
        for metric in metrics:
            comp = results[results["metric"] == metric]
            ns_on = (len(comp) <= 3) if show_ns == "auto" else bool(show_ns)
            items = _bracket_items(comp, conditions, q_col, ns_on)
            brackets[metric] = items
            if items:
                max_levels = max(max_levels, max(_bracket_levels([p for p, _ in items])) + 1)
        height = height + BRACKET_IN * max_levels
    rng = np.random.default_rng(0)
    width = panel_width or (0.9 + 0.65 * len(conditions))

    with plt.rc_context(STYLE):
        fig, axes = plt.subplots(nrows, ncols, squeeze=False,
                                 figsize=(ncols * width, nrows * height))
        for ax, metric in zip(axes.flat, metrics):
            log = metric in log_metrics and (df[metric].dropna() > 0).all()
            for i, cond in enumerate(conditions):
                sub = df[(df["condition"] == cond) & df[metric].notna()]
                if sub.empty:
                    continue
                reps = sorted(sub["replicate"].unique(), key=str)
                offsets = np.linspace(-0.18, 0.18, len(reps)) if len(reps) > 1 else [0.0]
                rep_vals = []
                for off, rep in zip(offsets, reps):
                    vals = sub.loc[sub["replicate"] == rep, metric].to_numpy(float)
                    c = colour(cond, rep)
                    ax.scatter(i + off + rng.uniform(-0.09, 0.09, len(vals)), vals, s=12,
                               color=c, alpha=0.55, linewidths=0, zorder=1)
                    v = np.mean(vals) if stat == "mean" else np.median(vals)
                    rep_vals.append(v)
                    ax.scatter(i + off, v, s=60, color=c, edgecolor="black",
                               linewidths=0.9, zorder=4)
                m = np.mean(rep_vals)
                spread = (np.std(rep_vals, ddof=1) if len(rep_vals) > 1
                          else np.std(sub[metric].to_numpy(float), ddof=1) if len(sub) > 1 else 0)
                ax.hlines(m, i - 0.3, i + 0.3, color="black", linewidth=1.8, zorder=3)
                ax.errorbar(i, m, yerr=spread, color="black", capsize=3.5, capthick=1,
                            linewidth=1, zorder=3)
            if metric in ref_lines:
                ax.axhline(ref_lines[metric], color="#999999", linewidth=0.8,
                           linestyle=(0, (4, 3)), zorder=0)

            finite = df[metric].dropna().to_numpy(float)
            if len(finite):
                lo, hi = finite.min(), finite.max()
                if metric in ref_lines:
                    lo, hi = min(lo, ref_lines[metric]), max(hi, ref_lines[metric])
                if log:
                    llo, lhi = np.log10(lo), np.log10(hi)
                    pad = 0.08 * (lhi - llo or 1)
                    ax.set_ylim(10 ** (llo - pad), 10 ** (lhi + pad))
                else:
                    pad = 0.08 * (hi - lo or abs(hi) or 1)
                    ax.set_ylim(lo - pad, hi + pad)
            if log:
                ax.set_yscale("log")
                ax.yaxis.set_major_locator(LogLocator(subs=(1, 2, 5)))
                ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:g}"))
                ax.yaxis.set_minor_formatter(plt.NullFormatter())
            ax.set_xticks(range(len(conditions)))
            ax.set_xticklabels(conditions, rotation=30 if rotate else 0,
                               ha="right" if rotate else "center")
            ax.set_xlim(-0.6, len(conditions) - 0.4)
            ax.tick_params(axis="x", length=0)
            ax.set_title(pretty(metric, names), pad=8)
            ax.set_ylabel(labels.get(metric, ""))
            sns.despine(ax=ax)
            if metric in brackets:
                ax._brackets = (ax, brackets[metric], log)
        for ax in list(axes.flat)[len(metrics):]:
            ax.axis("off")

        handles = [] if one_rep else [
            plt.Line2D([], [], marker="o", linestyle="", markersize=7, color=c,
                       markeredgecolor="black", label=f"Replicate {r}")
            for r, c in rep_pal.items()]
        fig_h = fig.get_figheight()
        band = 0.25 if handles else 0.0
        if handles:
            fig.legend(handles=handles, loc="upper center", ncol=min(len(handles), 6),
                       bbox_to_anchor=(0.5, 1), handletextpad=0.3, columnspacing=1.0,
                       borderaxespad=0)
        foot = 0.3 if brackets else 0.0
        fig.tight_layout(rect=(0, foot / fig_h, 1, 1 - band / fig_h), w_pad=1.2, h_pad=1.2)
        for ax in axes.flat:
            if hasattr(ax, "_brackets"):
                _draw_brackets(*ax._brackets)
        if brackets:
            fig.text(0.5, 0.04 / fig_h,
                     f"* p < 0.05, ** p < 0.01, *** p < 0.001  ·  {test_caption(q_col)}",
                     ha="center", va="bottom", fontsize=7, color="#555555")
    return fig


def plot_fold_changes(df, results, metrics, stat="mean", ncols=2, names=None):
    """Fold change vs the reference, one panel per metric, one row per condition.

    coloured dots   : ratio condition / reference inside each replicate
    black dot, line : mean fold change and its confidence interval
    number          : p_adj
    """
    metrics = [m for m in metrics if m in set(results["metric"])]
    reference = results["baseline"].iloc[0]
    replicates = sorted(df["replicate"].unique(), key=str)
    palette = dict(zip(replicates, sns.color_palette("colorblind", len(replicates))))
    ncols = min(ncols, len(metrics))
    nrows = int(np.ceil(len(metrics) / ncols))
    n_cond = results["condition"].nunique()
    with plt.rc_context({**STYLE, "axes.grid": True, "axes.grid.axis": "x",
                         "grid.color": "#ececec", "grid.linewidth": 0.6}):
        fig, axes = plt.subplots(nrows, ncols, squeeze=False,
                                 figsize=(3.4 * ncols, nrows * (1.0 + 0.4 * n_cond) + 0.3))
        for ax, metric in zip(axes.flat, metrics):
            res = results[results["metric"] == metric].reset_index(drop=True)
            wide = replicate_means(df, metric, stat)
            ax.axvline(1, color="#777777", linewidth=0.9, linestyle=(0, (4, 3)), zorder=1)
            for y, r in res.iterrows():
                ratio = wide[r["condition"]] / wide[reference]
                for j, rep in enumerate(replicates):
                    if rep in ratio.index:
                        ax.scatter(ratio[rep], y + 0.22 + 0.07 * (j - (len(replicates) - 1) / 2),
                                   s=22, color=palette[rep], linewidths=0, zorder=2)
                ax.plot([r["ci_low"], r["ci_high"]], [y, y], color="#111111", linewidth=1.4, zorder=3)
                ax.scatter(r["fold"], y, s=30, color="#111111", zorder=4)
                if pd.notna(r["p_adj"]):
                    sig = r["p_adj"] < 0.05
                    ax.text(1.02, y, "<0.001" if r["p_adj"] < 0.001 else f"{r['p_adj']:.2g}",
                            transform=ax.get_yaxis_transform(), va="center", fontsize=7.5,
                            fontweight="bold" if sig else "normal",
                            color="#111111" if sig else "#888888")
            ax.text(1.02, -0.75, "p adj", transform=ax.get_yaxis_transform(), va="center",
                    fontsize=7.5, color="#333333")
            ax.set_xscale("log")
            # include 1 in the range, then readable ticks for that range
            lo, hi = ax.get_xlim()
            lo, hi = min(lo, 0.9), max(hi, 1.1)
            ticks = (2.0 ** np.arange(-8, 9) if hi / lo > 8
                     else np.array([0.25, 0.35, 0.5, 0.7, 1, 1.5, 2, 3, 4]) if hi / lo > 2.2
                     else np.arange(0.2, 3.01, 0.2 if hi - lo > 0.5 else 0.1))
            ax.set_xticks([v for v in ticks if lo <= v <= hi])
            ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.3g}"))
            ax.xaxis.set_minor_locator(plt.NullLocator())
            ax.set_xlim(lo, hi)
            ax.set_yticks(range(len(res)), res["condition"])
            ax.set_ylim(len(res) - 0.4, -0.6)
            ax.tick_params(axis="y", length=0)
            ax.set_title(pretty(metric, names), pad=10)
            ax.set_xlabel(f"fold change vs {reference}")
            sns.despine(ax=ax, left=True)
        for ax in list(axes.flat)[len(metrics):]:
            ax.axis("off")
        handles = [plt.Line2D([], [], marker="o", linestyle="", markersize=5, color=c,
                              label=f"Replicate {r}") for r, c in palette.items()]
        handles.append(plt.Line2D([], [], marker="o", color="#111111", markersize=5,
                                  label="mean, 95 % CI"))
        h = fig.get_figheight()
        fig.legend(handles=handles, loc="upper center", ncol=len(handles), bbox_to_anchor=(0.5, 1))
        fig.tight_layout(rect=(0, 0, 1, 1 - 0.3 / h), w_pad=2, h_pad=1.5)
    return fig


def plot_mean_curves(mean_df, fits=None, normalization="fullscale", model="single",
                     time_unit="s", xlim=None, figsize=(3.5, 2.6), show_pre=True):
    """Mean recovery curve of every condition: markers = mean, band = SD
    (between replicates if >= 2, otherwise between cells), line = fit of the
    mean curve. t = 0 is the first post-bleach frame."""
    conditions = [c for c in mean_df["condition"].cat.categories
                  if (mean_df["condition"] == c).any()]
    pal = condition_palette(conditions)
    ylabel = ("Normalized intensity (full scale)" if normalization == "fullscale"
              else "Normalized intensity (double)")
    with plt.rc_context(STYLE):
        fig, ax = plt.subplots(figsize=figsize)
        for cond in conditions:
            g = mean_df[mean_df["condition"] == cond].sort_values("t")
            if not show_pre:
                g = g[g["phase"] == "post"]
            c = pal[cond]
            n = int(g["n_cells"].max())
            ax.fill_between(g["t"], g["mean"] - g["sd"], g["mean"] + g["sd"],
                            color=c, alpha=0.18, linewidth=0, zorder=1)
            ax.plot(g["t"], g["mean"], "o", markersize=2.6, color=c, zorder=3,
                    label=f"{cond} (n = {n})")
            if fits is not None:
                fr = fits[fits["condition"] == cond]
                if len(fr) and np.isfinite(fr["r2"].iloc[0]):
                    p = fr.iloc[0][FIT_PARAMS[model]].astype(float).to_numpy()
                    tt = np.linspace(0, g["t"].max(), 400)
                    ax.plot(tt, MODELS[model](tt, *p), color=c, linewidth=1.4, zorder=4)
        ax.axvline(0, color="#999999", linewidth=0.7, linestyle=(0, (3, 3)), zorder=0)
        ax.set_xlabel(f"Time after bleach ({time_unit})")
        ax.set_ylabel(ylabel)
        if xlim:
            ax.set_xlim(*xlim)
        ax.legend(loc="lower right", handletextpad=0.2, markerscale=2)
        sns.despine(ax=ax)
        fig.tight_layout()
    return fig


def plot_cell_fits(curves, results, condition, replicate, normalization="fullscale",
                   ncols=6, time_unit="s"):
    """Every cell of one sample: normalized data (pre in grey, post in colour),
    fit, and its mobile fraction, T-half and R². Excluded cells: red title."""
    cells = results[(results["condition"].astype(str) == str(condition)) &
                    (results["replicate"] == str(replicate))]
    n = len(cells)
    if n == 0:
        return None
    ncols = min(ncols, n)
    nrows = int(np.ceil(n / ncols))
    with plt.rc_context({**STYLE, "axes.titlesize": 7, "axes.titleweight": "normal",
                         "xtick.labelsize": 6, "ytick.labelsize": 6, "axes.labelsize": 7}):
        fig, axes = plt.subplots(nrows, ncols, squeeze=False, sharey=True,
                                 figsize=(1.7 * ncols, 1.45 * nrows + 0.4))
        for ax, (_, r) in zip(axes.flat, cells.iterrows()):
            g = curves[(curves["condition"].astype(str) == str(condition)) &
                       (curves["replicate"] == str(replicate)) & (curves["cell"] == r["cell"])]
            pre = g[g["phase"] == "pre"]
            post = g[g["phase"] == "post"]
            ax.plot(pre["t"], pre[normalization], "o", ms=1.8, color="#9a9a9a")
            ax.plot(post["t"], post[normalization], "o", ms=1.8, color="#0173b2")
            ax.plot(post["t"], post["fit"], color="#de8f05", linewidth=1.1)
            failed = r.get("qc_fail", "")
            ax.set_title(f"{r['cell']}\nMF {r['mobile_fraction']:.2f}  "
                         f"t½ {r['t_half']:.3g}  R² {r['r2']:.2f}",
                         color="#c0392b" if failed else "#222222", pad=3)
            sns.despine(ax=ax)
        for ax in list(axes.flat)[n:]:
            ax.axis("off")
        fig.suptitle(f"{condition}, replicate {replicate}: grey = pre-bleach, blue = "
                     f"post-bleach, orange = fit; red title = excluded by QC  "
                     f"(time in {time_unit})", fontsize=8, y=1.0)
        fig.tight_layout(rect=(0, 0, 1, 0.98))
    return fig


# ----- Fit figures: one cell, and all cells of one sample -----

FIT_STYLE = {
    **STYLE,
    "font.size": 10,
    "axes.labelsize": 10.5,
    "axes.titlesize": 11,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "legend.fontsize": 9,
    "axes.grid": True,
    "axes.grid.axis": "y",
    "grid.color": "#ececec",
    "grid.linewidth": 0.7,
}

PRE_COLOUR = "#9a9a9a"      # pre-bleach data
DATA_COLOUR = "#0173b2"     # post-bleach data (single cell)
FIT_COLOUR = "#de8f05"      # fitted curve (single cell)
FAIL_COLOUR = "#c0392b"     # excluded cells


def _cell_curve(curves, condition, replicate, cell):
    """Rows of `curves` for one cell."""
    return curves[(curves["condition"].astype(str) == str(condition)) &
                  (curves["replicate"] == str(replicate)) & (curves["cell"] == cell)]


def _fit_params(row, model):
    """Fitted parameters of a results row, or None if the fit failed."""
    p = np.array([row.get(k, np.nan) for k in FIT_PARAMS[model]], dtype=float)
    return p if np.all(np.isfinite(p)) else None


def _zoom_end(t_half, t_max, zoom):
    """Right end of the zoom panel: `zoom` (time units), or automatically
    8 x T-half; None if a zoom would show (almost) the whole curve."""
    if zoom is False:
        return None
    end = zoom if zoom else (8 * t_half if np.isfinite(t_half) and t_half > 0 else None)
    if end is None or end >= 0.6 * t_max:
        return None
    return float(end)


def _bleach_marks(ax, label=True):
    """Shade the pre-bleach period and mark the bleach at t = 0."""
    lo = ax.get_xlim()[0]
    ax.axvspan(lo, 0, color="#f2f2f2", zorder=0, linewidth=0)
    ax.axvline(0, color="#8c8c8c", linewidth=0.8, linestyle=(0, (3, 3)), zorder=1)
    ax.set_xlim(left=lo)
    if label:
        ax.text(0, 1.0, " bleach", transform=ax.get_xaxis_transform(), ha="left", va="top",
                fontsize=8, color="#6f6f6f")


def _zoom_axes(ax, end, time_unit="s"):
    """Style a zoom panel showing -4 % .. end of the time axis; its label sits
    inside the panel, top right, so it never meets the legend."""
    ax.set_xlim(-0.04 * end, end)
    ax.axvspan(-0.04 * end, 0, color="#f2f2f2", zorder=0, linewidth=0)
    ax.axvline(0, color="#8c8c8c", linewidth=0.8, linestyle=(0, (3, 3)), zorder=1)
    ax.tick_params(labelleft=False)
    ax.text(0.97, 0.98, f"zoom: first {end:.3g} {time_unit}", transform=ax.transAxes,
            ha="right", va="top", fontsize=9, color="#555555",
            bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="none"))


def _card(ax, title, lines, colour="#222222"):
    """Parameter card: a title and aligned 'name  value' lines in an empty axes.
    A line (None, text) starts a small italic section heading."""
    ax.axis("off")
    ax.text(0, 1, title, transform=ax.transAxes, ha="left", va="top", fontsize=10.5,
            fontweight="bold", color=colour)
    y = 0.90
    for name, value in lines:
        if name is None:
            y -= 0.03
            ax.text(0, y, value, transform=ax.transAxes, ha="left", va="top",
                    fontsize=8.5, color="#6f6f6f", style="italic")
            y -= 0.07
            continue
        ax.text(0, y, name, transform=ax.transAxes, ha="left", va="top", fontsize=9,
                color="#444444")
        ax.text(1, y, value, transform=ax.transAxes, ha="right", va="top", fontsize=9,
                color="#111111", fontweight="bold")
        y -= 0.075
    return y


def plot_single_cell_fit(curves, row, normalization="fullscale", model="single",
                         time_unit="s", zoom=None, figsize=(11.0, 5.0)):
    """Fit of one cell, as its own figure.

    top left     : normalized data (grey = pre-bleach, blue = post-bleach),
                   fitted curve (orange) and its plateau I0 (dashed); the
                   pre-bleach period is shaded
    top middle   : zoom on the fast phase (0 .. 8 x T-half, or 0 .. `zoom`;
                   zoom=False: no zoom), with T-half marked
    bottom       : residuals (data - fit), full and zoomed; they should scatter
                   around 0 (blue band = ± SD of the residuals)
    right        : the cell's parameters; red title and the reason if the cell
                   was excluded by QC
    `row` is the cell's row of the results table.
    """
    g = _cell_curve(curves, row["condition"], row["replicate"], row["cell"])
    pre, post = g[g["phase"] == "pre"], g[g["phase"] == "post"]
    p = _fit_params(row, model)
    failed = row.get("qc_fail", "")
    norm_name = "full scale" if normalization == "fullscale" else "double"
    t_max = float(post["t"].max())
    end = _zoom_end(row["t_half"], t_max, zoom)
    resid = (post[normalization] - post["fit"]) if p is not None else None

    with plt.rc_context(FIT_STYLE):
        fig = plt.figure(figsize=figsize)
        cols = [3.0, 1.6, 1.5] if end is not None else [4.6, 1.5]
        gs = fig.add_gridspec(2, len(cols), width_ratios=cols, height_ratios=[3.2, 1],
                              hspace=0.08, wspace=0.10)
        ax = fig.add_subplot(gs[0, 0])
        axr = fig.add_subplot(gs[1, 0], sharex=ax)
        card = fig.add_subplot(gs[:, -1])
        panels = [(ax, axr, t_max)]
        if end is not None:
            axz = fig.add_subplot(gs[0, 1], sharey=ax)
            axzr = fig.add_subplot(gs[1, 1], sharey=axr)
            panels.append((axz, axzr, end))

        for k, (a, ar, t_end) in enumerate(panels):
            ms = 4.4 if k == 0 else 5.0
            a.plot(pre["t"], pre[normalization], "o", ms=ms, color=PRE_COLOUR, mec="white",
                   mew=0.4, label="pre-bleach", zorder=3)
            shown = post[post["t"] <= t_end]
            a.plot(shown["t"], shown[normalization], "o", ms=ms, color=DATA_COLOUR, mec="white",
                   mew=0.4, alpha=0.9, label="post-bleach", zorder=3)
            if p is not None:
                tt = np.linspace(0, t_end, 800)
                a.plot(tt, MODELS[model](tt, *p), color=FIT_COLOUR, linewidth=2.4,
                       label=f"{model}-exponential fit", zorder=4, solid_capstyle="round")
                a.axhline(p[0], color=FIT_COLOUR, linewidth=0.9, linestyle=(0, (4, 3)), zorder=2)
                r = resid[post["t"] <= t_end]
                sd = float(np.nanstd(resid))
                ar.axhspan(-sd, sd, color="#e8f1f8", zorder=0, linewidth=0)
                ar.axhline(0, color="#777777", linewidth=0.9)
                ar.vlines(shown["t"], 0, r, color=DATA_COLOUR, linewidth=0.6, alpha=0.5)
                ar.plot(shown["t"], r, "o", ms=3.2, color=DATA_COLOUR, mec="white", mew=0.3)
            ar.grid(False)
            sns.despine(ax=a)
            sns.despine(ax=ar)

        _bleach_marks(ax)
        ax.set_ylabel(f"Normalized intensity ({norm_name})")
        ax.tick_params(labelbottom=False)
        axr.set_ylabel("Residual")
        axr.set_xlabel(f"Time after bleach ({time_unit})")
        if resid is not None and len(resid):
            lim = float(np.nanmax(np.abs(resid))) * 1.2
            axr.set_ylim(-lim, lim)
        if p is not None:
            ax.text(1.0, p[0], " I₀", transform=ax.get_yaxis_transform(), va="bottom",
                    ha="right", fontsize=9, color="#8a5a00")
        if end is not None:
            _zoom_axes(axz, end, time_unit)
            axz.tick_params(labelbottom=False)
            axzr.set_xlim(axz.get_xlim())
            axzr.tick_params(labelleft=False)
            axzr.set_xlabel(f"Time after bleach ({time_unit})")
            if p is not None and np.isfinite(row["t_half"]) and row["t_half"] <= end:
                y_half = MODELS[model](row["t_half"], *p)
                axz.plot([row["t_half"]] * 2, [ax.get_ylim()[0], y_half], color="#555555",
                         linewidth=0.9, linestyle=(0, (2, 2)), zorder=2)
                axz.plot(row["t_half"], y_half, "o", ms=5, color="white", mec="#333333",
                         mew=1, zorder=5)
                axz.annotate("t½", (row["t_half"], ax.get_ylim()[0]), xytext=(3, 3),
                             textcoords="offset points", fontsize=9, color="#333333")

        ax.legend(loc="lower left", bbox_to_anchor=(0, 1.0), ncol=3, handletextpad=0.3,
                  columnspacing=1.2, markerscale=1.1, borderaxespad=0.2)
        ax.set_title(str(row["cell"]), loc="left", pad=26, fontsize=12, fontweight="bold",
                     color=FAIL_COLOUR if failed else "#111111")
        fig.align_ylabels([ax, axr])

        lines = [
            ("Mobile fraction", f"{row['mobile_fraction']:.3f}"),
            ("Immobile fraction", f"{row['immobile_fraction']:.3f}"),
            ("T-half", f"{row['t_half']:.3g} {time_unit}"),
            ("R²", f"{row['r2']:.3f}"),
            (None, "bleaching"),
            ("Bleaching depth", f"{row['bleaching_depth']:.2f}"),
            ("Gap ratio", f"{row['gap_ratio']:.2f}"),
            (None, "sample"),
            ("Condition", f"{row['condition']}"),
            ("Replicate", f"{row['replicate']}"),
        ]
        y = _card(card, "Excluded" if failed else "Fit results", lines,
                  colour=FAIL_COLOUR if failed else "#111111")
        if failed:
            card.text(0, y - 0.02, "Reason: " + failed, transform=card.transAxes, ha="left",
                      va="top", fontsize=8.5, color=FAIL_COLOUR, wrap=True)
    return fig


def save_single_cell_fits(curves, results, folder, normalization="fullscale",
                          model="single", time_unit="s", formats=("png",), dpi=300):
    """One figure per cell (plot_single_cell_fit), saved as
    <folder>/<condition>_rep<replicate>/<cell>.<ext>. Returns the number saved."""
    folder = Path(folder)
    n = 0
    for _, row in results.iterrows():
        fig = plot_single_cell_fit(curves, row, normalization, model, time_unit)
        sample = "".join(ch if ch.isalnum() else "_"
                         for ch in f"{row['condition']}_rep{row['replicate']}")
        save_figure(fig, folder / sample, str(row["cell"]), formats, dpi)
        plt.close(fig)
        n += 1
    return n


def plot_sample_fits(curves, results, condition, replicate, normalization="fullscale",
                     model="single", time_unit="s", colour=None, zoom=None,
                     show_excluded=True, figsize=(12.0, 5.2)):
    """All cells of one sample on one graph.

    thin coloured lines : fitted curve of every cell that passed QC
    grey dashed lines   : fitted curves of excluded cells (show_excluded)
    black markers, band : mean ± SD of the data of the kept cells
    thick black line    : fit of that mean curve
    middle panel        : zoom on the fast phase (0 .. 8 x median T-half, or
                          0 .. `zoom`; zoom=False: no zoom)
    right               : n, mean ± SD of the per-cell parameters, and the
                          parameters of the mean-curve fit
    """
    sub = results[(results["condition"].astype(str) == str(condition)) &
                  (results["replicate"] == str(replicate))]
    if sub.empty:
        return None
    kept = sub[sub["qc_fail"] == ""] if "qc_fail" in sub else sub
    excl = sub.drop(kept.index)
    if colour is None:
        cats = [c for c in results["condition"].cat.categories if (results["condition"] == c).any()]
        colour = condition_palette(cats).get(condition, DATA_COLOUR)
    norm_name = "full scale" if normalization == "fullscale" else "double"

    # Mean ± SD of the data of the kept cells, frame by frame
    g = curves[(curves["condition"].astype(str) == str(condition)) &
               (curves["replicate"] == str(replicate)) & curves["cell"].isin(kept["cell"]) &
               curves["phase"].isin(["pre", "post"])]
    mean = g.groupby("frame_post").agg(t=("t", "median"), phase=("phase", "first"),
                                  m=(normalization, "mean"), sd=(normalization, "std"))
    post_mean = mean[mean["phase"] == "post"]
    mparams, mr2 = fit_recovery(post_mean["t"].to_numpy(float), post_mean["m"].to_numpy(float), model)
    m_mf, m_th = recovery_parameters(mparams, model, normalization, post_mean["t"].max())
    mp = np.array(list(mparams.values()), dtype=float)
    mp = mp if np.all(np.isfinite(mp)) else None
    t_max = float(curves.loc[curves["cell"].isin(sub["cell"]) & (curves["phase"] == "post"), "t"].max())
    th_med = float(kept["t_half"].median()) if len(kept) else np.nan
    end = _zoom_end(th_med, t_max, zoom)

    def draw(target, t_end, lw_cell, lw_mean, with_labels):
        tt = np.linspace(0, t_end, 600)
        if show_excluded:
            for i, (_, r) in enumerate(excl.iterrows()):
                p = _fit_params(r, model)
                if p is not None:
                    target.plot(tt, MODELS[model](tt, *p), color="#b5b5b5", linewidth=lw_cell,
                                linestyle=(0, (3, 2)), zorder=2,
                                label=f"excluded (n = {len(excl)})" if with_labels and i == 0 else None)
        for i, (_, r) in enumerate(kept.iterrows()):
            p = _fit_params(r, model)
            if p is not None:
                target.plot(tt, MODELS[model](tt, *p), color=colour, linewidth=lw_cell,
                            alpha=0.6, zorder=3, solid_capstyle="round",
                            label=f"cell fits (n = {len(kept)})" if with_labels and i == 0 else None)
        m = mean[mean["t"] <= t_end]
        for k, ph in enumerate(("pre", "post")):
            part = m[m["phase"] == ph]
            target.fill_between(part["t"], part["m"] - part["sd"], part["m"] + part["sd"],
                                color="#222222", alpha=0.10, linewidth=0, zorder=1,
                                label="mean ± SD" if with_labels and k == 1 else None)
        target.plot(m["t"], m["m"], "o", ms=3.4, color="#222222", mec="white", mew=0.4,
                    zorder=5, label="_nolegend_")
        if mp is not None:
            target.plot(tt, MODELS[model](tt, *mp), color="#111111", linewidth=lw_mean,
                        zorder=6, solid_capstyle="round",
                        label="fit of the mean" if with_labels else None)

    with plt.rc_context(FIT_STYLE):
        fig = plt.figure(figsize=figsize)
        cols = [3.0, 1.6, 1.55] if end is not None else [4.6, 1.55]
        gs = fig.add_gridspec(1, len(cols), width_ratios=cols, wspace=0.10)
        ax = fig.add_subplot(gs[0, 0])
        card = fig.add_subplot(gs[0, -1])

        draw(ax, t_max, 1.2, 2.8, True)
        _bleach_marks(ax)
        ax.set_xlabel(f"Time after bleach ({time_unit})")
        ax.set_ylabel(f"Normalized intensity ({norm_name})")
        sns.despine(ax=ax)
        if end is not None:
            axz = fig.add_subplot(gs[0, 1], sharey=ax)
            draw(axz, end, 1.2, 2.6, False)
            _zoom_axes(axz, end, time_unit)
            axz.set_xlabel(f"Time after bleach ({time_unit})")
            sns.despine(ax=axz)

        handles, labels_ = ax.get_legend_handles_labels()
        if "mean ± SD" in labels_:      # band + markers as one legend entry
            i = labels_.index("mean ± SD")
            handles[i] = (handles[i], plt.Line2D([], [], marker="o", ls="", color="#222222", ms=4))
        ax.legend(handles, labels_, loc="lower left", bbox_to_anchor=(0, 1.0),
                  ncol=len(labels_), handletextpad=0.4, columnspacing=1.2, borderaxespad=0.2)
        ax.set_title(f"{condition}  ·  replicate {replicate}", loc="left", pad=26,
                     fontsize=12, fontweight="bold")

        def mean_sd(col):
            v = kept[col].dropna()
            if not len(v):
                return "–"
            return f"{v.mean():.3g} ± {v.std(ddof=1):.2g}" if len(v) > 1 else f"{v.iloc[0]:.3g}"

        lines = [
            ("Cells kept", f"{len(kept)} / {len(sub)}"),
            (None, "per cell, mean ± SD"),
            ("Mobile fraction", mean_sd("mobile_fraction")),
            (f"T-half ({time_unit})", mean_sd("t_half")),
            ("R²", mean_sd("r2")),
            ("Bleach depth", mean_sd("bleaching_depth")),
            ("Gap ratio", mean_sd("gap_ratio")),
            (None, "fit of the mean curve"),
            ("Mobile fraction", f"{m_mf:.3f}" if np.isfinite(m_mf) else "–"),
            (f"T-half ({time_unit})", f"{m_th:.3g}" if np.isfinite(m_th) else "–"),
            ("R²", f"{mr2:.3f}" if np.isfinite(mr2) else "–"),
        ]
        _card(card, "Sample summary", lines)
    return fig


def plot_expression_scatter(df, metrics, expr_col="nucleus_mfi", names=None, labels=None,
                            xlabel="Pre-bleach nuclear intensity (a.u.)", x_line=None):
    """Each metric vs `expr_col` (default: expression level, the pre-bleach
    nuclear intensity), one colour per condition, Spearman rho per condition
    in the legend. `x_line`: x of a dashed vertical guide (e.g. a QC threshold)."""
    labels = labels or {}
    conditions = [c for c in df["condition"].cat.categories if (df["condition"] == c).any()]
    pal = condition_palette(conditions)
    with plt.rc_context(STYLE):
        fig, axes = plt.subplots(1, len(metrics), squeeze=False,
                                 figsize=(3.0 * len(metrics), 2.7))
        for ax, metric in zip(axes[0], metrics):
            for cond in conditions:
                g = df[df["condition"] == cond][[expr_col, metric]].dropna()
                rho = stats.spearmanr(g[expr_col], g[metric]).statistic if len(g) >= 5 else np.nan
                ax.scatter(g[expr_col], g[metric], s=14, color=pal[cond], alpha=0.75,
                           linewidths=0, label=f"{cond}  ρ = {rho:.2f}")
            if x_line is not None:
                ax.axvline(x_line, color="0.4", lw=0.8, ls="--", zorder=0)
            ax.set_xlabel(xlabel)
            ax.set_ylabel(labels.get(metric, ""))
            ax.set_title(pretty(metric, names), pad=10 + 13 * int(np.ceil(len(conditions) / 2)))
            # legend above the panel, never on the data
            ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.02), ncol=min(len(conditions), 2),
                      handletextpad=0.2, columnspacing=0.8, borderaxespad=0)
            sns.despine(ax=ax)
        fig.tight_layout()
    return fig


def plot_depth_model(df, res, metric, labels=None, names=None, ncols=3, height=2.8,
                     log_axis=None):
    """`metric` vs bleaching depth, one panel per condition, the reference in
    grey in every panel. Lines and bands: fit of `depth_model` (fixed effects,
    averaged over replicates) with its pointwise 95 % CI, over the depths of
    each condition. Dotted line: depth_ref, where `fold` is measured.
    Text: fold at depth_ref and slope ratio, with their corrected p.
    `log_axis`: log y axis (None: when the values span more than 3x)."""
    labels = labels or {}
    fit = res.attrs["fits"][metric]
    beta, cov, ix = fit["beta"], fit["cov"], {n: i for i, n in enumerate(fit["names"])}
    ref, dcol, step, log = fit["reference"], fit["depth_col"], fit["step"], fit["log"]
    crit = stats.t.ppf(1 - fit["alpha"] / 2, fit["df_within"])
    tr = np.exp if log else (lambda v: v)
    conditions = [c for c in df["condition"].cat.categories if (df["condition"] == c).any()]
    pal = condition_palette(conditions)
    rows = res[res["metric"] == metric].set_index("condition")
    others = [c for c in conditions if c != ref and c in rows.index]
    vals = df[metric].dropna()
    vals = vals[vals > 0]
    if log_axis is None:   # log axis only for values spread over > 3x
        log_axis = bool(len(vals)) and vals.max() / vals.min() > 3

    def line(cond, x):
        L = np.tile(fit["base"], (len(x), 1))
        dc = (x - fit["depth_ref"]) / step
        L[:, ix["depth"]] = dc
        if cond != ref:
            L[:, ix[f"cond[{cond}]"]] = 1
            L[:, ix[f"cond[{cond}]:depth"]] = dc
        m = L @ beta
        se = np.sqrt(np.einsum("ij,jk,ik->i", L, cov, L))
        return tr(m), tr(m - crit * se), tr(m + crit * se)

    def draw(ax, cond, colour, pts_alpha, z):
        g = df[df["condition"] == cond][[dcol, metric]].dropna()
        if log:
            g = g[g[metric] > 0]
        ax.scatter(g[dcol], g[metric], s=12, color=colour, alpha=pts_alpha, linewidths=0, zorder=z)
        x = np.linspace(g[dcol].min(), g[dcol].max(), 100)
        m, lo, hi = line(cond, x)
        ax.fill_between(x, lo, hi, color=colour, alpha=0.18, linewidth=0, zorder=z)
        ax.plot(x, m, color=colour, lw=1.8, zorder=z + 1, label=cond)

    ncols = max(1, min(ncols, len(others)))
    nrows = int(np.ceil(len(others) / ncols))
    with plt.rc_context(STYLE):
        fig, axes = plt.subplots(nrows, ncols, squeeze=False, sharex=True, sharey=True,
                                 figsize=(3.0 * ncols, height * nrows))
        for ax, cond in zip(axes.flat, others):
            r = rows.loc[cond]
            draw(ax, ref, "0.55", 0.45, 1)
            draw(ax, cond, pal[cond], 0.75, 3)
            ax.axvline(fit["depth_ref"], color="0.4", lw=0.8, ls=":", zorder=0)
            if log and log_axis:
                ax.set_yscale("log")
                ax.yaxis.set_major_locator(LogLocator(base=10, subs=(1, 2, 5)))
                ax.yaxis.set_major_formatter(mpl.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
                ax.yaxis.set_minor_formatter(mpl.ticker.NullFormatter())
            flag = "" if r["ref_in_range"] else " (extrapolated)"
            ax.text(0.03, 0.97,
                    f"at depth {fit['depth_ref']:.2f}: ×{r['fold']:.2f}, p = {r['p_adj']:.3g}{flag}\n"
                    f"slope ratio: ×{r['slope_ratio']:.2f}, p = {r['p_slope_adj']:.3g}",
                    transform=ax.transAxes, ha="left", va="top", fontsize=7, color="#222222")
            ax.set_title(f"{cond} vs {ref}")
            ax.legend(loc="lower right", handlelength=1.2)
            sns.despine(ax=ax)
        for ax in axes.flat[len(others):]:
            ax.set_visible(False)
        for ax in axes[-1]:
            ax.set_xlabel(pretty(dcol, names))
        for ax in axes[:, 0]:
            ax.set_ylabel(labels.get(metric, pretty(metric, names)))
        fig.tight_layout()
    return fig
