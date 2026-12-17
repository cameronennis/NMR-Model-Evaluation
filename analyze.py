"""Usage: python analyze.py   (expects compounds.csv and peaks.csv in the same folder)

peaks.csv: one row per unique environment. nucleus = 1H or 13C. Leave pred_* blank where a tool has not been run.
measured_shift   = value as published by the source.
measured_override = optional; if filled, analysis uses it instead of measured_shift
                    (for atom assignments that look wrong in the source).
swap_group       = rows in the same compound + nucleus + group letter have ambiguous assignment;
                    predictions are rank-matched to measured values within the group (in memory only).
"""
import os

import numpy as np
import pandas as pd

PRED = ["pred_mnova", "pred_acd", "pred_hose", "pred_cascade", "pred_baseline"]
N_BOOT = 10000      # number of bootstrap resamples
SEED = 0            # fixed random seed so the bootstrap gives the same numbers every run
EXACT_TOL = 1e-6    # |predicted - measured| below this counts as an exact match (allows for float rounding)
WITHIN_PPM = {"13C": 1.0, "1H": 0.1}   # "good prediction" threshold per nucleus, in ppm
HERE = os.path.dirname(os.path.abspath(__file__))   # folder this script is in, so it runs from anywhere
comp = pd.read_csv(os.path.join(HERE, "compounds.csv"))
peaks = pd.read_csv(os.path.join(HERE, "peaks.csv"))
# add name, tier, and group columns to peaks, matching by compound_id
peaks = peaks.merge(comp[["compound_id", "name", "tier", "group"]], on="compound_id")

# value used for scoring, does necessary swaps when the database seems to have incorrectly reported shifts
if "measured_override" in peaks.columns:
    peaks["measured_used"] = peaks["measured_override"].fillna(peaks["measured_shift"])
else:
    peaks["measured_used"] = peaks["measured_shift"]

# rank-match predictions inside each swap_group, reorders incorrectly ordered reported shifts
if "swap_group" in peaks.columns:
    for _, idx in peaks[peaks["swap_group"].notna()].groupby(["compound_id", "nucleus", "swap_group"]).groups.items():
        order = peaks.loc[list(idx), "measured_used"].sort_values().index
        for p in PRED:
            v = peaks.loc[list(idx), p]
            if v.notna().all():
                peaks.loc[order, p] = v.sort_values().values

# make a new column for each prediction model's error for each nucleus
for p in PRED:
    peaks["err_" + p[5:]] = peaks[p] - peaks["measured_used"] # p[5:] slices the string to omit the "pred_" prefix
err_cols = ["err_" + p[5:] for p in PRED]
# per-peak absolute error for each tool (one peak's |error|, not an average)
abs_err = peaks[err_cols].abs()
abs_err.columns = [c.replace("err_", "abserr_") for c in err_cols]
df = pd.concat([peaks, abs_err], axis=1)
abserr_cols = list(abs_err.columns)
# columns are ['peak_id', 'compound_id', 'nucleus', 'atom_label', 'measured_shift', 'measured_override',
# 'integration', 'multiplicity', 'J_Hz', 'solvent', 'source_url', 'pred_mnova', 'pred_acd', 'pred_hose',
# 'pred_cascade', 'pred_baseline', 'swap_group', 'notes', 'name', 'tier', 'group', 'measured_used',
# 'err_mnova', 'err_acd', 'err_hose', 'err_cascade', 'err_baseline', 'abserr_mnova', 'abserr_acd',
# 'abserr_hose', 'abserr_cascade', 'abserr_baseline']
# Naming rule: err_/abserr_ = one peak; mae_/bias_ = an average over peaks of a compound (made inside analyze()).
# Everything above works one peak (row) at a time, so 13C and 1H rows can share the table.
# Everything below averages, so it runs separately for each nucleus and never mixes them.


def scorable_peaks(nucleus):
    """Return (d, used, used_err) for one nucleus, or None if nothing can be scored.
    d        = this nucleus's peaks where every used tool has a prediction (complete cases)
    used     = abserr_ columns of the tools with any prediction for this nucleus
    used_err = the matching err_ (signed error) columns
    Also used by plots.py."""
    # 1. Keep only this nucleus's rows. .copy() gives an independent table we can add columns to.
    d = df[df["nucleus"] == nucleus].copy()

    # 2. Tools scored for this nucleus = tools with at least one prediction for it.
    used = [c for c in abserr_cols if d[c].notna().any()]
    if not used:
        print(f"No predictions for {nucleus} yet; skipping.")
        return None
    used_err = [c.replace("abserr_", "err_") for c in used]   # matching signed-error columns

    # 3. Complete cases: keep only peaks where EVERY used tool has a value, so all tools
    #    are compared on exactly the same peaks. .notna().all(axis=1) is True when a row has no blanks.
    d = d[d[used].notna().all(axis=1)]
    if d.empty:
        print(f"No {nucleus} peaks have predictions from every tool ({', '.join(used)}); skipping.")
        return None
    return d, used, used_err


def exact_match_mask(d, used):
    """True for peaks where ANY used tool's prediction equals the measured value (within EXACT_TOL).
    A prediction identical to the measured value usually means the compound is in that tool's
    reference database, so it is a lookup rather than a prediction. Also used by plots.py."""
    return (d[used] < EXACT_TOL).any(axis=1)


def analyze(nucleus):
    """Print all summary statistics for one nucleus ("13C" or "1H")."""
    print(f"\n\n################ {nucleus} ################")

    result = scorable_peaks(nucleus)
    if result is None:
        return
    d, used, used_err = result
    print(f"Tools: {', '.join(c.replace('abserr_', '') for c in used)}   |   scorable peaks: {len(d)}")

    # 4-5. Per-compound table, across-compound summary and bootstrap SE, on all scorable peaks.
    compound_summary(d, used, used_err, nucleus, "all scorable peaks")

    # 5c. Same tables WITHOUT exact matches.
    #     A peak is dropped for ALL tools if ANY tool matches it exactly, so the tools stay on the same peaks.
    exact = exact_match_mask(d, used)             # True for peaks where some tool is exact
    d_no_exact = d[~exact]                        # ~ means "not"
    lost = sorted(set(d["compound_id"]) - set(d_no_exact["compound_id"]))   # compounds with no peaks left
    n_exact = (d[used] < EXACT_TOL).sum()         # exact matches per tool (a peak can count for two tools)
    print(f"\n--- {nucleus}: excluding exact matches: dropped {exact.sum()} of {len(d)} peaks ---")
    print("    exact matches per tool:", ", ".join(f"{c.replace('abserr_', '')} {k}" for c, k in n_exact.items()))
    print("    compounds removed entirely:", ", ".join(lost) if lost else "none")
    if d_no_exact.empty:
        print("No peaks left after removing exact matches; skipping.")
    else:
        compound_summary(d_no_exact, used, used_err, nucleus, "exact matches removed")

    # 6. By-tier report (peak-level averages within each tier, same complete-case peaks).
    print(f"\n=== {nucleus}: MAE (ppm) by tier, averaged over peaks ===")
    t = d.groupby("tier", dropna=False)[used]
    by_tier = t.mean().round(3).rename(columns=lambda c: c.replace("abserr_", "mae_"))  # mean -> mae_
    n = t.count()
    n.columns = [c.replace("abserr_", "n_") for c in used]
    print(by_tier.join(n).to_string())

    # 7. Worst 10 peaks: largest absolute error from any used tool.
    print(f"\n=== {nucleus}: worst 10 errors (any tool) ===")
    d["max_abs_err"] = d[used].max(axis=1)    # row-wise max across the tools
    cols = ["name", "atom_label", "measured_used"] + PRED + ["max_abs_err"]
    print(d.nlargest(10, "max_abs_err")[cols].to_string(index=False))


def compound_summary(d, used, used_err, nucleus, label):
    """Per-compound table, across-compound mean/SD/n, and bootstrap SE of the MAE for the peaks in d.
    label says which set of peaks this is, and appears in every printed header."""
    # 4. Per-compound table: one row per compound, averaging over that compound's peaks.
    #    groupby splits the rows by compound; .mean() then averages each column within each group.
    #    After averaging, rename: abserr_ -> mae_ (mean absolute error), err_ -> bias_ (mean signed error).
    g = d.groupby(["compound_id", "name"])
    per_comp = g[used].mean().rename(columns=lambda c: c.replace("abserr_", "mae_"))
    signed = g[used_err].mean().rename(columns=lambda c: c.replace("err_", "bias_"))
    per_comp = per_comp.join(signed)          # put both side by side (rows line up by compound)
    per_comp["n_peaks"] = g.size()            # number of peaks per compound
    print(f"\n=== {nucleus} [{label}]: per-compound MAE and bias (mean signed error), ppm ===")
    print(per_comp.round(3).to_string())

    # 5. Summary across compounds: each compound counts once, regardless of how many peaks it has.
    #    std(ddof=1) is the sample standard deviation; count() is the number of compounds.
    stat_cols = [c for c in per_comp.columns if c != "n_peaks"]   # the mae_ and bias_ columns
    summary = pd.DataFrame({
        "mean": per_comp[stat_cols].mean(),
        "sd": per_comp[stat_cols].std(ddof=1),
        "n_compounds": per_comp[stat_cols].count(),
    })
    print(f"\n=== {nucleus} [{label}]: across compounds (mean, sample SD, n) ===")
    print(summary.round(3).to_string())

    # 5b. Bootstrap standard error of the MAE.
    #     The MAE above is the mean of the per-compound MAEs. To see how much it would change with
    #     a different set of compounds, we resample whole compounds with replacement (some compounds
    #     drawn twice, some not at all), recompute the MAE, and repeat N_BOOT times.
    #     The SE is the standard deviation of those N_BOOT MAEs.
    #     Compounds (not peaks) are resampled because peaks within one compound are not independent.
    mae_cols = [c for c in per_comp.columns if c.startswith("mae_")]
    mae = per_comp[mae_cols].to_numpy()       # array: one row per compound, one column per tool
    n_comp = len(mae)
    rng = np.random.default_rng(SEED)
    # Each row of idx is one resample: n_comp random compound positions, drawn with replacement.
    # All tools use the same idx, so every tool is scored on the same resampled compounds.
    idx = rng.integers(0, n_comp, size=(N_BOOT, n_comp))
    boot_mae = mae[idx].mean(axis=1)          # array: one row per resample, one column per tool
    boot = pd.DataFrame({
        "mae": mae.mean(axis=0),
        "boot_se": boot_mae.std(axis=0, ddof=1),
        "n_compounds": n_comp,
    }, index=mae_cols)
    print(f"\n=== {nucleus} [{label}]: MAE with bootstrap SE ({N_BOOT} resamples of compounds, seed {SEED}) ===")
    print(boot.round(3).to_string())

    # 5d. Peak-level error distribution: 90th percentile of |error| and the fraction of peaks within
    #     the threshold for this nucleus. These use individual peaks (not per-compound averages).
    #     .quantile(0.9) = value that 90% of the peaks' |errors| fall at or below (linear interpolation).
    #     (d[used] <= thr) is a True/False table; .mean() of True/False = fraction True.
    thr = WITHIN_PPM[nucleus]
    peak_stats = pd.DataFrame({
        "p90_abs_err": d[used].quantile(0.9),
        f"frac_within_{thr:g}ppm": (d[used] <= thr).mean(),
        "n_peaks": d[used].count(),
    })
    peak_stats.index = [c.replace("abserr_", "") for c in used]   # row labels: tool names
    print(f"\n=== {nucleus} [{label}]: peak-level 90th percentile |error| (ppm) and fraction within {thr:g} ppm ===")
    print(peak_stats.round(3).to_string())


# Only print the report when this file is run directly (python analyze.py),
# not when plots.py imports its data and helper functions.
if __name__ == "__main__":
    for nuc in ["13C", "1H"]:
        analyze(nuc)
