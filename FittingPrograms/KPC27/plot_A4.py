#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Plot of the DY angular coefficient A4: artemide (KPC) vs data, grouped by rapidity.

Panels:
    |y| < 1        : ATLAS 8 TeV (A8-A4-00y10), CMS 13 TeV (CMS13-A4, 0<|y|<1), CMS 8 TeV (CMS8-A4-00y10)
    1 < |y| < 2.4  : ATLAS 8 TeV (A8-A4-10y20), CMS 13 TeV (CMS13-A4, 1<|y|<2.4), CMS 8 TeV (CMS8-A4-10y21)
    2 < |y| < 3.5  : ATLAS 8 TeV (A8-A4-20y35)
    W, 0 < |y| < 4.5 : ATLAS 13 TeV W+ and W- (A13_Wp-A4, A13_Wm-A4)
Points are grouped by their own y-bin (CMS13-A4 has both y-bins in one file).

Data: all points with qT_avg < QT_MAX_PLOT; filled markers = points that pass the
fit cut (cutFuncDY, copied from DY_only_fit.py), open markers = cut away.
Theory: continuous curve in qT, A4 = sigma_A4 / sigma_weight (library path:
compute_weight), one curve per (data set, y-bin). Each curve point is a zero-width
qT bin [qT, qT] (no qT integration), with the Q and y bins of that data set
integrated as for the data; method "noPartitioning" (partitioning is meant for
successive finite qT bins). Solid where qT < 0.25 <Q> (the delta-part of the fit
cut), dashed beyond, up to QT_MAX_THEORY.
Errors: uncorrelated (and correlated, if present) added in quadrature.

NP parameters: the t86 minimum (DY + A4 fit, 2026-12-21).
"""
#######################################
# importing libraries
#######################################
import os
THIS_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.realpath(os.path.join(THIS_DIR, '..', '..'))+"/"
HARPY_DIR = os.path.realpath(os.path.join(THIS_DIR, '..', '..', '..'))+"/artemide/harpy/"

import sys
import numpy
import matplotlib.pyplot as plt
sys.path.append(ROOT_DIR)
sys.path.append(HARPY_DIR)

import Cerynia
import harpy

harpy.initialize(THIS_DIR+"/INI/ART25_DY_KPC.atmde")

### t86 minimum (DY + A4)
inARRAY_TMDR=[1.2, 0.0768128, 0.0271229, 0.2502]
inARRAY_PDF=[0.631585, 0.32379, 0.635428, 5.58233, 41.8149, 0.759966, 0.0366401, 6.87687, 0.0, 1.0, 0.0, 0.04]
inARRAY_FF=[0.5, 0.0, 0.0, 0.0, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]

harpy.setNPparameters_TMDR(inARRAY_TMDR)
harpy.setNPparameters_uTMDPDF(inARRAY_PDF)
harpy.setNPparameters_uTMDFF(inARRAY_FF)

### upper qT shown in the plots [GeV]
QT_MAX_PLOT = 40.

### theory curves from QT_MIN_THEORY to QT_MAX_THEORY [GeV], N_THEORY points each
### (beyond the fit cut drawn dashed, just to look)
QT_MIN_THEORY = 0.5
QT_MAX_THEORY = 30.
N_THEORY = 40

### where the figure is saved
OUT_FILE = THIS_DIR+"/AV_notes/Plots/A4_t86.pdf"

#%%
#######################################
# data
#######################################
DATA_DIR = ROOT_DIR+"DataLib/DY_angular/"

def loadSet(name):
    return Cerynia.DataSet.from_csv(DATA_DIR+name+".csv")

### copy of cutFuncDY from DY_only_fit.py (keep in sync)
def cutFuncDY(p):
    par=0.5

    if(p["xSec"]>0):
        err=Cerynia.Point.uncorrTotal(p)/p["xSec"]
    else:
        err=100.
    delta=p["qT_avg"]/p["Q_avg"]

    if(p["id"][0] == "E"):
        delta=p["qT_avg"]/p["Q_max"]

    if("1_W" in p["id"]):
        delta=p["qT_min"]/(p["Q_min"]+5.)


    if(p["id"][0:4] == "E605"):
        if(p["Q_min"]==10.5):#UPSILON resonance-bin
            return False , p
    elif(p["id"][0:4] == "E772"):
        if(p["Q_min"]<10):#these bins seems broken
            return False , p
    elif(p["id"][0:4] == "E615"):
        if(9<p["Q_avg"]<11.2):#UPSILON resonance-bin
            return False , p
    elif(p["id"][0:4] == "E228"):
        if(9<p["Q_avg"]<11):#UPSILON resonance-bin
            return False , p
    else:
        if(9<p["Q_avg"]<11):#UPSILON resonance-bin
            return False , p

    return ((delta<0.25 and p["qT_avg"]<10.) or (delta<0.25 and par/err*delta**2<1)) , p

### data set name -> (label, color, marker)
EXPERIMENTS = {
    'A8-A4-00y10'   : ("ATLAS 8 TeV",   "C0", "o"),
    'A8-A4-10y20'   : ("ATLAS 8 TeV",   "C0", "o"),
    'A8-A4-20y35'   : ("ATLAS 8 TeV",   "C0", "o"),
    'CMS13-A4'      : ("CMS 13 TeV",    "C1", "s"),
    'CMS8-A4-00y10' : ("CMS 8 TeV",     "C2", "^"),
    'CMS8-A4-10y21' : ("CMS 8 TeV",     "C2", "^"),
    'A13_Wp-A4'     : ("ATLAS 13 TeV W$^+$", "C3", "o"),
    'A13_Wm-A4'     : ("ATLAS 13 TeV W$^-$", "C4", "s"),
}

### panels: title and the rule that puts a point (by its set name and y-bin) into the panel
PANELS = [
    ("Z: $|y|<1$",         lambda name, ymin: name[:3] != "A13" and ymin < 0.5),
    ("Z: $1<|y|<2.4$",     lambda name, ymin: name[:3] != "A13" and 0.5 < ymin < 1.5),
    ("Z: $2<|y|<3.5$",     lambda name, ymin: name[:3] != "A13" and ymin > 1.5),
    ("W: $0<|y|<4.5$",     lambda name, ymin: name[:3] == "A13"),
]

#%%
#######################################
# theory curves: one per (data set, y-bin)
#######################################
import pandas

allSets = {name: loadSet(name) for name in EXPERIMENTS}
cutSets = {name: s.cut(cutFuncDY) for name, s in allSets.items()}
cutSets = {name: s for name, s in cutSets.items() if s.numberOfPoints > 0}

qTgrid = numpy.linspace(QT_MIN_THEORY, QT_MAX_THEORY, N_THEORY)

### all curve points in one DataSet (one harpy call for A4, one for the weights):
### a template row per (set, y-bin) is repeated with qT_min = qT_max = qT_avg = qT
rows, curveKeys = [], []
for name, s in allSets.items():
    df = s.df
    for (y1, y2), grp in df.groupby(["y_min", "y_max"], sort=False):
        templ = grp.iloc[0]
        for q in qTgrid:
            r = templ.copy()
            r["id"] = f"{name}|{y1}|{q}"
            r["qT_min"] = r["qT_max"] = r["qT_avg"] = q
            rows.append(r)
            curveKeys.append((name, y1, y2))
curveSet = Cerynia.DataSet(pandas.DataFrame(rows), "DY", name="A4curves")

w = Cerynia.harpyInterface.compute_weight(curveSet, method="noPartitioning")
curveVals = Cerynia.harpyInterface.xsec(curveSet, method="noPartitioning", weights=w)

### (name, y_min, y_max) -> (qT array, A4 array, <Q>)
curves = {}
for key, q, v, Qavg in zip(curveKeys, curveSet.df["qT_avg"], curveVals, curveSet.df["Q_avg"]):
    curves.setdefault(key, ([], [], Qavg))
    curves[key][0].append(q)
    curves[key][1].append(v)

#%%
#######################################
# plot
#######################################
def totalError(df):
    cols = [c for c in df.columns if c.startswith("uncorrErr_") or c.startswith("corrErr_")]
    return numpy.sqrt((df[cols]**2).sum(axis=1)).values

fig, axes = plt.subplots(2, 2, figsize=(11, 8))

for ax, (title, inPanel) in zip(axes.flat, PANELS):
    labelsDone = set()
    for name, (label, color, marker) in EXPERIMENTS.items():
        df = allSets[name].df
        cutIds = set(cutSets[name].df["id"]) if name in cutSets else set()

        ### data
        for _, p in df.iterrows():
            if not inPanel(name, p["y_min"]) or p["qT_avg"] > QT_MAX_PLOT:
                continue
            inFit = p["id"] in cutIds
            ax.errorbar(p["qT_avg"], p["xSec"],
                        xerr=[[p["qT_avg"]-p["qT_min"]], [p["qT_max"]-p["qT_avg"]]],
                        yerr=totalError(df.loc[[_]])[0],
                        fmt=marker, color=color, ms=5, capsize=2, lw=1,
                        mfc=color if inFit else "white",
                        label=label if label not in labelsDone else None)
            labelsDone.add(label)

        ### theory curves: solid for qT < 0.25 <Q> (fit region), dashed beyond
        for (cname, y1, y2), (qs, vs, Qavg) in curves.items():
            if cname != name or not inPanel(name, y1):
                continue
            qs, vs = numpy.array(qs), numpy.array(vs)
            inside = qs <= 0.25*Qavg
            ax.plot(qs[inside], vs[inside], color=color, lw=2, alpha=0.7)
            ### dashed part starts at the last solid point, so the curve is continuous
            k = max(inside.sum()-1, 0)
            ax.plot(qs[k:], vs[k:], color=color, lw=1.5, alpha=0.7, ls="--")

    ax.axhline(0., color="gray", lw=0.5)
    ax.set_xlim(0., QT_MAX_PLOT)
    ax.set_title(title)
    ax.set_xlabel("$q_T$ [GeV]")
    ax.set_ylabel("$A_4$")
    ax.legend(fontsize=8)

fig.suptitle("A$_4$: artemide KPC (t86; solid = in the fit, dashed = beyond the cut) vs data (open = cut away)")
fig.tight_layout()

os.makedirs(os.path.dirname(OUT_FILE), exist_ok=True)
fig.savefig(OUT_FILE)
print("saved:", OUT_FILE)
#plt.show()
