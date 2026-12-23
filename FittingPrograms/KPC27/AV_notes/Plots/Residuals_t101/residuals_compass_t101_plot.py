#!/usr/bin/env python3
# Plots of the COMPASS h+- residuals at the t101 point (from residuals_compass_t101.csv,
# written by residuals_compass_t101_eval.py). COMPASS is not in the fit (candidate).
# pull  = (data - theory - shift)/sigma_uncorr   (shift = nuisance systematic shift)
# ratio = (data - shift)/theory
import numpy, pandas
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

d = pandas.read_csv("residuals_compass_t101.csv")
d["Q"] = d.Q_avg.round(2)
col = {"compass.d.h+": "#1f77b4", "compass.d.h-": "#d62728"}
lab = {"compass.d.h+": "h+", "compass.d.h-": "h−"}
xq = sorted(set(zip(d.x_min, d.x_max, d.Q)), key=lambda t: (t[0], t[2]))
zb = sorted(set(zip(d.z_min, d.z_max)))

# --- 1: grid (x,Q) rows x z columns, ratio vs pT
fig, axs = plt.subplots(len(xq), len(zb), figsize=(15, 2.1 * len(xq)), sharex=True, sharey=True)
for i, (x0, x1, Q) in enumerate(xq):
    for j, (z0, z1) in enumerate(zb):
        ax = axs[i, j]
        g = d[(d.x_min == x0) & (d.Q == Q) & (d.z_min == z0)]
        for s, gs in g.groupby("set"):
            gs = gs.sort_values("pT_avg")
            ax.errorbar(gs.pT_avg + (0.005 if s.endswith("-") else -0.005), gs.ratio, yerr=gs.ratio_err,
                        color=col[s], marker="o", ms=3, lw=0.8, capsize=1.5)
        ax.axhline(1, color="k", lw=0.6)
        ax.set_ylim(0.3, 2.0)
        if g.empty:
            ax.text(0.5, 0.5, "no points", transform=ax.transAxes, ha="center", va="center", color="0.6", fontsize=8)
        else:
            sp = (g.pull**2).sum()
            ax.text(0.03, 0.9, f"Σpull²/N {sp/len(g):.1f}", transform=ax.transAxes, fontsize=7)
        if i == 0:
            ax.set_title(f"z {z0}–{z1}", fontsize=10)
        if j == 0:
            ax.set_ylabel(f"x {x0}–{x1}\nQ≈{Q}", fontsize=8)
        if i == len(xq) - 1:
            ax.set_xlabel("pT [GeV]")
handles = [plt.Line2D([], [], color=col[s], marker="o", label=lab[s]) for s in col]
fig.legend(handles=handles, loc="upper right", ncol=2, frameon=False)
fig.suptitle("COMPASS h± at the t101 point (HERMES fit; KPC, F_UU,T+εF_UU,L, masses on): (data − shift)/theory vs pT",
             fontsize=11)
fig.tight_layout(rect=(0, 0, 1, 0.985))
fig.savefig("compass_ratio_grid_t101.png", dpi=110)

# --- 2: pulls vs qT/Q, colour = z, one panel per hadron
fig, axs = plt.subplots(1, 2, figsize=(13, 4.5), sharey=True)
for ax, s in zip(axs, col):
    g = d[d.set == s]
    sc = ax.scatter(g.qT_over_Q, g.pull, c=g.z_avg, cmap="viridis", vmin=0.2, vmax=0.7, s=18,
                    edgecolor="k", linewidth=0.2)
    ax.axhline(0, color="k", lw=0.6)
    ax.set_title(f"COMPASS {lab[s]}   Σpull²/N {(g.pull**2).sum()/len(g):.2f}   mean pull {g.pull.mean():+.2f}", fontsize=10)
    ax.set_xlabel("q_T/Q")
axs[0].set_ylabel("pull = (data − theory − shift)/σ_unc")
fig.colorbar(sc, ax=list(axs), label="z", shrink=0.9, pad=0.01)
fig.savefig("compass_pulls_vs_qTQ_t101.png", dpi=130)

# --- 3: mean pull map per (x,Q) and z
fig, axs = plt.subplots(1, 2, figsize=(12, 5.5), sharey=True)
rows = [f"x {x0}–{x1}, Q≈{Q}" for (x0, x1, Q) in xq]
for ax, s in zip(axs, col):
    M = numpy.full((len(xq), len(zb)), numpy.nan)
    N = numpy.zeros((len(xq), len(zb)), dtype=int)
    for i, (x0, x1, Q) in enumerate(xq):
        for j, (z0, z1) in enumerate(zb):
            g = d[(d.set == s) & (d.x_min == x0) & (d.Q == Q) & (d.z_min == z0)]
            if len(g):
                M[i, j] = g.pull.mean(); N[i, j] = len(g)
    im = ax.imshow(M, cmap="RdBu_r", vmin=-3, vmax=3, aspect="auto")
    for i in range(len(xq)):
        for j in range(len(zb)):
            if N[i, j]:
                ax.text(j, i, f"{M[i,j]:+.1f}\n({N[i,j]})", ha="center", va="center", fontsize=7)
    ax.set_xticks(range(len(zb)), [f"{z0}–{z1}" for z0, z1 in zb])
    ax.set_xlabel("z")
    ax.set_title(f"COMPASS {lab[s]}: mean pull (n points)", fontsize=10)
axs[0].set_yticks(range(len(xq)), rows, fontsize=8)
fig.colorbar(im, ax=list(axs), label="mean pull", shrink=0.9, pad=0.01)
fig.savefig("compass_pullmap_t101.png", dpi=130)

# --- summary table
t = d.groupby(["set", "x_min", "Q", "z_min"]).agg(n=("pull", "size"), mean_pull=("pull", "mean"),
                                                   sum_pull2=("pull", lambda p: (p**2).sum()),
                                                   median_ratio=("ratio", "median"))
t.round(2).to_csv("compass_pull_summary_t101.csv")
print("shift % by set:", (100 * d.groupby("set").apply(lambda g: (g["shift"] / g.xSec).mean())).round(1).to_dict())
