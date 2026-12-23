#!/usr/bin/env python3
# Plots of the t101 residuals (from residuals_t101.csv, written by residuals_t101_eval.py).
# pull  = (data - theory - shift)/sigma_uncorr   (shift = nuisance systematic shift)
# ratio = (data - shift)/theory                  (meaningless where theory <= 0: K- at large z)
import numpy, pandas
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

d = pandas.read_csv("residuals_t101.csv")
order = ['hermes3D.p.pi+', 'hermes3D.p.pi-', 'hermes3D.p.k+', 'hermes3D.p.k-',
         'hermes3D.d.pi+', 'hermes3D.d.pi-', 'hermes3D.d.k+', 'hermes3D.d.k-']
label = {s: s.replace("hermes3D.", "").replace("pi", "π").replace("k+", "K+").replace("k-", "K−") for s in order}
pT_bins = sorted(d.pT_min.unique())
pT_col = {p: c for p, c in zip(pT_bins, ["#1f77b4", "#2ca02c", "#ff7f0e", "#d62728"])}
pT_lab = {0.0: "pT 0–0.15", 0.15: "pT 0.15–0.25", 0.25: "pT 0.25–0.35", 0.35: "pT 0.35–0.45"}
x_mark = {0.2: ("o", "x 0.2–0.35 (Q≈2.3)"), 0.35: ("s", "x 0.35–0.6 (Q≈3.0)")}
x_off = {0.2: -0.006, 0.35: 0.006}

def panel_grid():
    fig, axs = plt.subplots(2, 4, figsize=(17, 8), sharex=True)
    return fig, axs.ravel()

def legend_handles():
    h = [plt.Line2D([], [], color=pT_col[p], marker="o", ls="", label=pT_lab[p]) for p in pT_bins]
    h += [plt.Line2D([], [], color="k", marker=x_mark[x][0], ls="", mfc="none", label=x_mark[x][1]) for x in x_mark]
    return h

# --- 1: pulls vs z
fig, axs = panel_grid()
for ax, s in zip(axs, order):
    ds = d[d.set == s]
    for (xm, pm), g in ds.groupby(["x_min", "pT_min"]):
        g = g.sort_values("z_avg")
        ax.plot(g.z_avg + x_off[xm], g.pull, marker=x_mark[xm][0], color=pT_col[pm],
                mfc=pT_col[pm] if xm == 0.2 else "none", ls="-" if xm == 0.2 else ":", lw=0.8)
    ax.axhline(0, color="k", lw=0.6)
    for y in (-2, 2):
        ax.axhline(y, color="0.6", lw=0.5, ls="--")
    chi2u = (ds.pull**2).sum()
    ax.set_title(f"{label[s]}   Σpull²/N = {chi2u/len(ds):.2f}   mean pull {ds.pull.mean():+.2f}", fontsize=10)
    ax.set_ylim(-5, 7)
for ax in axs[4:]:
    ax.set_xlabel("z")
for ax in axs[::4]:
    ax.set_ylabel("pull = (data − theory − shift)/σ_unc")
fig.legend(handles=legend_handles(), loc="upper center", bbox_to_anchor=(0.5, 0.965), ncol=6, fontsize=9, frameon=False)
fig.suptitle("HERMES vmsub at the t101 point (KPC, F_UU,T+εF_UU,L, masses on): pulls vs z", y=0.995, fontsize=11)
fig.tight_layout(rect=(0, 0, 1, 0.93))
fig.savefig("pulls_vs_z_t101.png", dpi=130)

# --- 2: ratio (data-shift)/theory vs z, with sigma_unc/theory bars
fig, axs = panel_grid()
for ax, s in zip(axs, order):
    ds = d[d.set == s]
    for (xm, pm), g in ds.groupby(["x_min", "pT_min"]):
        g = g.sort_values("z_avg")
        ok = g.theory > 0.05 * g.xSec.abs()
        ax.errorbar(g.z_avg[ok] + x_off[xm], g.ratio[ok], yerr=g.ratio_err[ok], marker=x_mark[xm][0],
                    color=pT_col[pm], mfc=pT_col[pm] if xm == 0.2 else "none", ls="-" if xm == 0.2 else ":",
                    lw=0.8, ms=5, capsize=2)
    ax.axhline(1, color="k", lw=0.6)
    ax.set_ylim(0, 3.1)
    shift_pct = 100 * (ds["shift"] / ds.xSec).mean()
    n_bad = int((ds.theory <= 0.05 * ds.xSec.abs()).sum())
    ax.set_title(f"{label[s]}   mean sys. shift {shift_pct:+.1f}%" + (f"   ({n_bad} pts th≤0, not shown)" if n_bad else ""), fontsize=10)
for ax in axs[4:]:
    ax.set_xlabel("z")
for ax in axs[::4]:
    ax.set_ylabel("(data − shift)/theory")
fig.legend(handles=legend_handles(), loc="upper center", bbox_to_anchor=(0.5, 0.965), ncol=6, fontsize=9, frameon=False)
fig.suptitle("HERMES vmsub at the t101 point: (data − shift)/theory vs z  (bars: σ_unc/theory)",
             y=0.995, fontsize=11)
fig.tight_layout(rect=(0, 0, 1, 0.93))
fig.savefig("ratio_vs_z_t101.png", dpi=130)

# --- 3: pulls vs qT/Q, colour = z
fig, axs = panel_grid()
for ax, s in zip(axs, order):
    ds = d[d.set == s]
    for xm in x_mark:
        g = ds[ds.x_min == xm]
        sc = ax.scatter(g.qT_over_Q, g.pull, c=g.z_avg, cmap="viridis", vmin=0.2, vmax=0.7,
                        marker=x_mark[xm][0], s=30, edgecolor="k", linewidth=0.3)
    ax.axhline(0, color="k", lw=0.6)
    ax.set_ylim(-5, 7)
    ax.set_title(label[s], fontsize=10)
for ax in axs[4:]:
    ax.set_xlabel("q_T/Q")
for ax in axs[::4]:
    ax.set_ylabel("pull")
fig.colorbar(sc, ax=list(axs), label="z", shrink=0.8, pad=0.01)
fig.suptitle("HERMES vmsub at the t101 point: pulls vs q_T/Q (circles: x 0.2–0.35, squares: x 0.35–0.6)", fontsize=11)
fig.savefig("pulls_vs_qTQ_t101.png", dpi=130)

# --- summary table: mean pull and sum pull^2 by set x z-range
d["zr"] = pandas.cut(d.z_avg, [0.2, 0.3, 0.45, 0.6, 0.8], labels=["z<0.3", "0.3-0.45", "0.45-0.6", "z>0.6"])
t = d.groupby(["set", "x_min", "zr"], observed=True).agg(n=("pull", "size"), mean_pull=("pull", "mean"),
                                                         sum_pull2=("pull", lambda p: (p**2).sum()))
t.round(2).to_csv("pull_summary_t101.csv")
print(t.round(2).to_string())
