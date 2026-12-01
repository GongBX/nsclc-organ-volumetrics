#!/usr/bin/env python3
"""Draw the clinical figures from the tables produced by the analysis script."""
import argparse
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "02_clinical"))
from core import VOLUMES, INDICES, FEATURES, KEY_FEATURES, ENDPOINTS


def save_figure(fig, dest, name):
    fig.tight_layout()
    fig.savefig(dest / name)
    plt.close(fig)


def draw_psm(source, dest):
    # Plot the recorded balance and the matched organ distributions.
    balance = pd.read_csv(source / "psm_balance.csv")
    fig, ax = plt.subplots(figsize=(5, 3.5))
    pos = np.arange(len(balance))
    ax.scatter(balance.before, pos, label="Before PSM", color="#C75C55")
    ax.scatter(balance.after, pos, label="After PSM", color="#358CA1")
    ax.axvline(.1, color="gray", linestyle="--")
    ax.set(yticks=pos, yticklabels=balance.variable, xlabel="Absolute standardized mean difference")
    ax.legend(frameon=False)
    save_figure(fig, dest, "love_plot.svg")

    matched = pd.read_csv(source / "PRIVATE_matched_measurements.csv")
    for name, features in [("volume", VOLUMES), ("index", INDICES)]:
        fig, axes = plt.subplots(2, 4, figsize=(12, 6))
        for ax, feature in zip(axes.flat, features):
            for pos, cohort, color in [(1, "NSCLC", "#60A6C6"), (2, "Healthy", "#E68F9F")]:
                values = matched.loc[matched.cohort == cohort, feature].dropna()
                if values.nunique() > 1:
                    result = ax.violinplot(values.to_numpy(), positions=[pos], showmedians=True, showextrema=False)
                    result["bodies"][0].set(facecolor=color, alpha=.65)
                elif len(values):
                    ax.scatter(pos, values.iloc[0], color=color, marker="_")
            ax.set(xticks=[1, 2], xticklabels=["NSCLC", "Healthy"], title=feature)
        axes.flat[-1].axis("off")
        save_figure(fig, dest, f"matched_{name}_distribution.svg")


def draw_cox(source, dest):
    # Use the exported Cox estimates and nominal P values.
    rows = pd.read_csv(source / "continuous_cox.csv")
    fig, axes = plt.subplots(2, 2, figsize=(12, 6))
    for i, model in enumerate(["unadjusted", "adjusted"]):
        for j, end in enumerate(ENDPOINTS):
            ax = axes[i, j]
            plot_rows = rows.loc[(rows.model == model) & (rows.endpoint == end)].set_index("feature").reindex(FEATURES)
            for k, (p, hr) in enumerate(zip(plot_rows.p, plot_rows.HR)):
                if np.isfinite(p) and np.isfinite(hr):
                    if p < .05:
                        ax.axvspan(k-.48, k+.48, color="#DDDDDD", alpha=.6)
                    ax.scatter(k, 0, s=20+65*min(-np.log10(max(p, 1e-300)), 6),
                               color="#B94F4C" if hr > 1 else "#498EA9")
            hr_label = "Center-stratified HR per SD" if plot_rows.strata.eq("center").any() else "HR per SD"
            ax.set(xticks=range(len(FEATURES)), xticklabels=FEATURES, yticks=[],
                   title=f"{model} | {end} | {hr_label}")
            ax.tick_params(axis="x", labelrotation=60)
    save_figure(fig, dest, "continuous_cox_bubbles.svg")


def draw_km(source, dest):
    # Use the recorded curve coordinates and risk counts without re-estimating them.
    curves = pd.read_csv(source / "km_curve_coordinates.csv").set_index(["scope", "endpoint", "feature"]).sort_index()
    risk = pd.read_csv(source / "km_risk_table.csv").set_index(["scope", "endpoint", "feature"]).sort_index()
    tests = pd.read_csv(source / "km_logrank_and_hr.csv").set_index(["scope", "endpoint", "feature"]).sort_index()
    for scope in ("derivation", "validation"):
        for end in ENDPOINTS:
            for name, features in [("key", KEY_FEATURES), ("other", [f for f in FEATURES if f not in KEY_FEATURES])]:
                fig, axes = plt.subplots(2, len(features)//2, figsize=(13, 7))
                for ax, feature in zip(axes.flat, features):
                    key = (scope, end, feature)
                    d = curves.loc[key]
                    at_risk = risk.loc[key]
                    for level, (label, color) in enumerate([("Low", "#B84F52"), ("High", "#3C87A8")]):
                        xy = d.loc[d.group == label].sort_values("time", kind="stable")
                        counts = at_risk.loc[at_risk.group == label].sort_values("month")
                        n = counts.n.iloc[0]
                        if n:
                            ax.step(xy.time, xy.survival, where="post", label=f"{label} (n={n})", color=color)
                            ax.fill_between(xy.time, xy.lower, xy.upper, step="post", alpha=.15, color=color)
                        risk_label = "/".join(counts.at_risk.astype(str))
                        ax.text(.02, .08 if level==0 else .015, f"{label} risk 0/12/24/36: {risk_label}",
                                transform=ax.transAxes, fontsize=6, color=color)
                    p = tests.at[key, "logrank_p"]
                    ax.set(xlabel="Months", ylabel=f"{end} probability", ylim=(0, 1.04),
                           title=f"{feature} | log-rank P={p:.3g}")
                    if ax.lines:
                        ax.legend(fontsize=7, frameon=False)
                save_figure(fig, dest, f"km_{scope}_{end}_{name}.svg")


def draw_subgroups(source, dest):
    # Draw forest plots from the saved subgroup Cox estimates.
    rows = pd.read_csv(source / "subgroup_cox.csv")
    for (end, feature), d in rows.groupby(["endpoint", "feature"], sort=False):
        y = np.arange(len(d))
        ok = np.isfinite(d.HR) & np.isfinite(d.CI_lower) & np.isfinite(d.CI_upper)
        fig, ax = plt.subplots(figsize=(6, max(4, .27*len(d))))
        ax.errorbar(d.HR[ok], y[ok], xerr=[d.HR[ok]-d.CI_lower[ok], d.CI_upper[ok]-d.HR[ok]],
                    fmt="o", ms=3, color="#444444", capsize=2)
        ax.axvline(1, ls="--", color="gray")
        xlabel = "Center-stratified HR (high vs low)" if d.strata.eq("center").any() else "HR (high vs low)"
        ax.set(xscale="log", yticks=y, yticklabels=[f"{r.subgroup}: {r.level} (n={r.n})" for r in d.itertuples()],
               xlabel=xlabel, title=f"{feature} | {end}")
        ax.invert_yaxis()
        save_figure(fig, dest, f"subgroup_{end}_{feature}.svg")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    if not (args.input / "COMPLETE").is_file():
        raise ValueError("Run the clinical analysis before plotting.")
    args.out.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "svg.fonttype": "none"})
    for draw in (draw_psm, draw_cox, draw_km, draw_subgroups):
        draw(args.input, args.out)


if __name__ == "__main__":
    main()
