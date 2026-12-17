"""Usage: python plots.py   (run from the folder with compounds.csv and peaks.csv)

Plots for the 13C peaks with exact matches removed (same subset as the
"[exact matches removed]" tables in analyze.py). Figures are saved as PNGs in figures/.

  1. predicted vs measured shift, one panel per tool, coloured by carbon type, with y = x
  2. signed error (predicted - measured) vs measured shift, one panel per tool, with a best-fit line
  3. MAE per tool for compounds you type in when the script asks, with 95% bootstrap error bars
  4. per-peak absolute error of ACD vs HOSE, with y = x
"""
import os

import matplotlib
matplotlib.use("Agg")    # draw straight to files; never open plot windows
import matplotlib.pyplot as plt
import numpy as np

# Reuse the data preparation and filters from analyze.py, so plots and tables use identical peaks.
# (Importing analyze runs its top part, which builds the peak table, but not its printed report.)
from analyze import HERE, N_BOOT, SEED, exact_match_mask, scorable_peaks

NUCLEUS = "13C"
TOOL_X, TOOL_Y = "acd", "hose"       # the two tools compared in plot 4
OUT_DIR = os.path.join(HERE, "figures")   # figures/ next to this script

# Carbon types: a peaks.csv column named "carbon_type" is used if it exists. Otherwise each
# carbon is classed by its measured-shift region (lower bound in ppm, label), checked top to bottom.
# Shift regions are approximate: e.g. urea/amide C=O in caffeine (~151-155 ppm) falls in "aromatic / alkene".
SHIFT_REGIONS = [(160, "C=O (>= 160 ppm)"),
                 (100, "aromatic / alkene (100-160 ppm)"),
                 (-np.inf, "aliphatic (< 100 ppm)")]
# Colour and marker shape for each type. Shapes differ too, so types can be told apart without colour.
TYPE_STYLE = {"C=O (>= 160 ppm)": ("#f47230", "s"),
              "aromatic / alkene (100-160 ppm)": ("#257de0", "o"),
              "aliphatic (< 100 ppm)": ("#00b894", "^")}
INK, INK_2, GRID = "#191919", "#666666", "#e7e7e7"   # text, secondary text, gridlines

plt.rcParams.update({
    "figure.dpi": 110, "savefig.dpi": 200, "font.size": 10,
    "figure.constrained_layout.use": True,     # auto-spacing so titles and labels don't overlap
    "axes.edgecolor": "#c2c2c2", "axes.labelcolor": INK_2, "axes.titlecolor": INK,
    "xtick.color": INK_2, "ytick.color": INK_2,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "axes.spines.top": False, "axes.spines.right": False,
    "legend.frameon": False,
})


def carbon_type(row):
    """Return the carbon-type label for one peak (one row of the table)."""
    if "carbon_type" in row.index and isinstance(row["carbon_type"], str):
        return row["carbon_type"]
    for lower, label in SHIFT_REGIONS:
        if row["measured_used"] >= lower:
            return label


def tool_name(col):
    """'abserr_acd' or 'err_acd' -> 'ACD'."""
    return col.split("_", 1)[1].upper()


def save(fig, name):
    os.makedirs(OUT_DIR, exist_ok=True)
    path = os.path.join(OUT_DIR, name)
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)       # free the figure; it is saved, so no window is needed
    print("saved", path)


# ---------------------------------------------------------------- data
result = scorable_peaks(NUCLEUS)
if result is None:
    raise SystemExit(f"Nothing to plot for {NUCLEUS}.")
d, used, used_err = result
d = d[~exact_match_mask(d, used)].copy()          # exact matches removed, as in analyze.py
d["carbon_type"] = d.apply(carbon_type, axis=1)   # apply(..., axis=1) runs carbon_type on every row
pred_cols = ["pred_" + c.split("_", 1)[1] for c in used]   # e.g. pred_acd, pred_hose
types = [t for t in TYPE_STYLE if t in set(d["carbon_type"])] + \
        sorted(set(d["carbon_type"]) - set(TYPE_STYLE))      # known types first, any extras after
print(f"{NUCLEUS}, exact matches removed: {len(d)} peaks, {d['compound_id'].nunique()} compounds")
subtitle = f"{NUCLEUS}, exact matches removed (n = {len(d)} peaks, {d['compound_id'].nunique()} compounds)"


def style(t):
    return TYPE_STYLE.get(t, ("#666666", "D"))       # any unexpected type: grey diamonds


# ---------------------------------------------------------------- 1. predicted vs measured
fig, axes = plt.subplots(1, len(used), figsize=(5 * len(used), 5), squeeze=False)
lo = min(d["measured_used"].min(), d[pred_cols].min().min()) - 5
hi = max(d["measured_used"].max(), d[pred_cols].max().max()) + 5
for ax, p, a in zip(axes[0], pred_cols, used):
    ax.plot([lo, hi], [lo, hi], color=INK_2, lw=1, ls="--", zorder=1, label="y = x")
    for t in types:
        s = d[d["carbon_type"] == t]
        color, marker = style(t)
        ax.scatter(s["measured_used"], s[p], s=28, color=color, marker=marker,
                   edgecolors="white", linewidths=0.6, zorder=2, label=f"{t} (n = {len(s)})")
    ax.set(xlim=(lo, hi), ylim=(lo, hi), aspect="equal",
           xlabel="measured shift (ppm)", ylabel="predicted shift (ppm)",
           title=f"{tool_name(a)}   MAE = {d[a].mean():.2f} ppm (over peaks)")
axes[0][0].legend(loc="upper left", fontsize=8)
fig.suptitle(f"Predicted vs measured: {subtitle}", color=INK)
save(fig, "1_pred_vs_measured.png")


# ---------------------------------------------------------------- 2. signed error vs measured shift
fig, axes = plt.subplots(1, len(used), figsize=(5 * len(used), 4), squeeze=False, sharey=True)
for ax, e in zip(axes[0], used_err):
    x, y = d["measured_used"].to_numpy(), d[e].to_numpy()
    ax.axhline(0, color="#c2c2c2", lw=1, zorder=1)
    ax.scatter(x, y, s=24, color="#257de0", edgecolors="white", linewidths=0.6, zorder=2)
    slope, intercept = np.polyfit(x, y, 1)            # least-squares straight line y = slope*x + intercept
    xs = np.array([x.min(), x.max()])
    ax.plot(xs, slope * xs + intercept, color=INK, lw=2, zorder=3,
            label=f"fit: {slope * 100:+.2f} ppm per 100 ppm, intercept {intercept:+.2f}")
    print(f"plot 2, {tool_name(e)}: slope {slope:+.4f}, intercept {intercept:+.3f}")
    ax.set(xlabel="measured shift (ppm)", title=f"{tool_name(e)}   mean bias = {y.mean():+.2f} ppm (over peaks)")
    ax.legend(loc="best", fontsize=8)              # "best" = the corner with the fewest points
axes[0][0].set_ylabel("signed error, predicted - measured (ppm)")
fig.suptitle(f"Bias vs measured shift: {subtitle}", color=INK)
save(fig, "2_bias_vs_measured.png")


# ---------------------------------------------------------------- 4. ACD vs HOSE per-peak |error|
ax_col, ay_col = "abserr_" + TOOL_X, "abserr_" + TOOL_Y
if ax_col in used and ay_col in used:
    fig, ax = plt.subplots(figsize=(5.5, 5.5))
    top = d[[ax_col, ay_col]].max().max() * 1.05
    ax.plot([0, top], [0, top], color=INK_2, lw=1, ls="--", zorder=1, label="y = x (equal error)")
    for t in types:
        s = d[d["carbon_type"] == t]
        color, marker = style(t)
        ax.scatter(s[ax_col], s[ay_col], s=28, color=color, marker=marker,
                   edgecolors="white", linewidths=0.6, zorder=2, label=t)
    n_x_better = (d[ax_col] < d[ay_col]).sum()        # points above the line: TOOL_X has smaller error
    n_y_better = (d[ay_col] < d[ax_col]).sum()
    ax.text(0.30 * top, 0.97 * top, f"{TOOL_X.upper()} closer: {n_x_better} peaks", va="top", color=INK_2)
    ax.text(0.97 * top, 0.03 * top, f"{TOOL_Y.upper()} closer: {n_y_better} peaks", ha="right", color=INK_2)
    ax.set(xlim=(0, top), ylim=(0, top), aspect="equal",
           xlabel=f"{TOOL_X.upper()} absolute error (ppm)", ylabel=f"{TOOL_Y.upper()} absolute error (ppm)",
           title=f"Per-peak absolute error, {TOOL_X.upper()} vs {TOOL_Y.upper()}\n{subtitle}")
    ax.legend(loc="center right", fontsize=8)
    save(fig, f"4_{TOOL_X}_vs_{TOOL_Y}_abs_error.png")
else:
    print(f"plot 4 skipped: {TOOL_X} and {TOOL_Y} are not both scored for {NUCLEUS}")


# ---------------------------------------------------------------- 3. per-compound MAE with 95% bootstrap CI
def plot_compound(cid):
    """Bar per tool = MAE over this compound's peaks. Error bars = 95% bootstrap interval:
    resample the compound's peaks with replacement N_BOOT times, recompute the MAE each time,
    and take the 2.5th and 97.5th percentiles. All tools share the same resamples."""
    s = d[d["compound_id"] == cid]
    name = s["name"].iloc[0]
    vals = s[used].to_numpy()                          # rows = peaks, columns = tools
    mae = vals.mean(axis=0)
    n = len(vals)
    fig, ax = plt.subplots(figsize=(1.6 * len(used) + 2, 4))
    x = np.arange(len(used))
    if n >= 2:
        rng = np.random.default_rng(SEED)
        idx = rng.integers(0, n, size=(N_BOOT, n))
        boot = vals[idx].mean(axis=1)                  # rows = resamples, columns = tools
        lo_ci, hi_ci = np.percentile(boot, [2.5, 97.5], axis=0)
        yerr = [mae - lo_ci, hi_ci - mae]              # matplotlib wants distances below and above the bar
        note = f"95% bootstrap CI over {n} peaks ({N_BOOT} resamples)"
        for t, m, l, h in zip(used, mae, lo_ci, hi_ci):
            print(f"  {cid} {tool_name(t)}: MAE {m:.3f}, 95% CI [{l:.3f}, {h:.3f}]")
    else:
        yerr = None
        note = "only 1 peak left: no error bar possible"
        print(f"  {cid}: {note}")
    ax.bar(x, mae, width=0.55, color="#257de0", yerr=yerr, capsize=6,
           error_kw={"ecolor": INK, "elinewidth": 1.2}, zorder=2)
    for xi, m in zip(x, mae):
        ax.annotate(f"{m:.2f}", (xi, m), xytext=(10, 3), textcoords="offset points", color=INK, fontsize=9)
    ax.set_xticks(x, [tool_name(t) for t in used])
    ax.set(ylabel="MAE (ppm)", title=f"{cid} {name}: MAE per tool\n{note}")
    ax.set_ylim(bottom=0)
    ax.grid(axis="x", visible=False)
    save(fig, f"3_compound_{cid}_mae.png")


available = d.groupby("compound_id")["name"].first()
print("\nCompounds available for plot 3 (exact matches removed):")
for cid, name in available.items():
    print(f"  {cid}  {name}  ({(d['compound_id'] == cid).sum()} peaks)")
# input() pauses and waits for you to type. Accepts IDs or names, comma-separated; Enter alone skips.
answer = input("\nCompound(s) for plot 3, e.g. C12 or Naproxen, C17 (Enter to skip): ")
lookup = {cid.lower(): cid for cid in available.index}
lookup.update({name.lower(): cid for cid, name in available.items()})
for item in [a.strip() for a in answer.split(",") if a.strip()]:
    if item.lower() in lookup:
        plot_compound(lookup[item.lower()])
    else:
        print(f"  '{item}' not found (it may have no peaks left after removing exact matches); skipped")

print(f"\nDone. Figures are in {OUT_DIR}")
