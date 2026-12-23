#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
KPC integration precision test (fast vs exact TMDF_KPC integration).

Evaluates the theory (no fit) at ONE fixed parameter point for DY, DY-A4 and SIDIS,
and saves per-point tables. Run it twice:
    1) with artemide compiled in the approximate mode  (TMDF_KPC.f90: #define INTEGRATION_MODE 2) -> MODE="fast"
    2) with artemide compiled in the exact mode        (TMDF_KPC.f90: #define INTEGRATION_MODE 1) -> MODE="exact"
and compare the tables point by point (same 'id').

The integration mode is a compile-time flag of artemide, the script cannot see it:
set MODE below (or pass it as the first command-line argument) to match the build.
In the approximate mode artemide prints a red WARNING block at initialization.

Everything else must be identical between the two runs: the same artemide build otherwise
(uTMDFF model = FF-M0 as of 2026-12-23), the same INI file, the same parameter point.

Output (folder PrecisionTest/), one file per block, written as soon as the block is done:
    DY_<MODE>.csv, DY-A4_<MODE>.csv, SIDIS_<MODE>.csv     per-point tables
    summary_<MODE>.csv                                     chi2 per set + evaluation time per block
An existing file is never overwritten (a time stamp is appended instead).

Prepared 2026-12-23 on AV's request.
"""
#######################################
# importing libraries
#######################################
import os
import sys
import time
import copy
import numpy
import pandas

THIS_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.realpath(os.path.join(THIS_DIR, '..', '..')) + "/"
HARPY_DIR = os.path.realpath(os.path.join(THIS_DIR, '..', '..', '..')) + "/artemide/harpy/"

sys.path.append(ROOT_DIR)
sys.path.append(HARPY_DIR)

### "fast" = INTEGRATION_MODE 2 (approximate), "exact" = INTEGRATION_MODE 1
MODE = "exact"
if len(sys.argv) > 1 and sys.argv[1] in ("fast", "exact"):
    MODE = sys.argv[1]

OUT_DIR = THIS_DIR + "/PrecisionTest/"
os.makedirs(OUT_DIR, exist_ok=True)

#%%
import Cerynia
import harpy

### the INI of the current KPC fits (MAPFF10 for pions and kaons, AV decision 2026-12-23)
path_to_constants = THIS_DIR + "/INI/ART25_SIDIS_KPC.atmde"
harpy.initialize(path_to_constants)

### Parameter point: t101 (H-M0-FUUL-M), the current baseline.
### PDF/CS at t89; FF-M0: pi lambda_a=0, lambda_b=0.1998; K lambda_a=0.0906, lambda_b=0.1999
inARRAY_TMDR = [1.2, 0.0774868, 0.0282233, 0.236881]
inARRAY_PDF = [0.655258, 0.330587, 0.614791, 5.53932, 44.5678, 0.83603, 0.0383789, 7.37422, 0.0, 1.0, 0.0, 0.04]
inARRAY_FF = [0.0, 0.1998, 0, 0, 0, 0.0906, 0.1999, 0, 0, 0, 0, 0]

harpy.setNPparameters_TMDR(inARRAY_TMDR)
harpy.setNPparameters_uTMDPDF(inARRAY_PDF)
harpy.setNPparameters_uTMDFF(inARRAY_FF)

print("====================================================")
print(" KPC precision test, MODE =", MODE)
print(" INI:", path_to_constants)
print("====================================================")

#%%
def loadData(listOfNames, dirs):
    dataCollection = []
    for name in listOfNames:
        for d in dirs:
            path = ROOT_DIR + d + name + ".csv"
            if os.path.isfile(path):
                dataCollection.append(Cerynia.DataSet.from_csv(path))
                break
        else:
            raise FileNotFoundError(f"'{name}.csv' not found in any of {dirs}")
    return Cerynia.DataMultiSet(dataCollection)


def outName(base):
    """file name in OUT_DIR that does not overwrite an existing file"""
    path = OUT_DIR + base + "_" + MODE + ".csv"
    if os.path.isfile(path):
        path = OUT_DIR + base + "_" + MODE + "_" + time.strftime("%Y%m%d_%H%M%S") + ".csv"
    return path

#%%
### Cuts and process modifiers: copied verbatim from DY+SIDIS_fit.py (2026-12-23)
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

def cutFuncSIDIS(p):
    if p["z_avg"]>0.8:
        return False , p
    ## bins with low z drop
    if p["z_avg"]<0.2:
        return False , p

    ## empty bins
    if p["xSec"]<0.00000001:
        return False , p

    gamma2=(2.0*p["M_target"]*p["x_avg"]/p["Q_avg"])**2
    rho2=(p["M_product"]/p["z_avg"]/(p["Q_avg"]))**2
    qT=p["pT_avg"]/p["z_avg"]*numpy.sqrt((1+gamma2)/(1-gamma2*rho2))
    delta=qT/(p["Q_avg"])

    ### compute the largest possible qT (approximate)
    gamma2WORST=(2.0*p["M_target"]*p["x_max"]/p["Q_avg"])**2
    # it is definitely not a TMD point
    if gamma2WORST*rho2>1:
        return False , p
    qTWORST=p["pT_max"]/p["z_min"]*numpy.sqrt((1+gamma2WORST)/(1-gamma2WORST*rho2))

    ## drop if qT>Q/2
    if qTWORST>p["Q_avg"]/2:
        return False , p

    ### drop Q<2
    if p["Q_avg"]<2 :
        return False , p

    return delta<0.25 , p

def makeFUUL(p):
    p["proc_id"]=p["proc_id"]+40
    return True, p

#%%
### Data sets.
### DY: the fitted DY list of DY+SIDIS_fit.py without the Z-peak sets, except ATLAS 8 full (A8_full_dy).
###     Excluded Z-peak sets are kept below as comments.
theData_DY = loadData([
                # 'CDF1', 'CDF2', 'D01', 'D02', 'D02m',
                'A8-46Q66', 'A8-116Q150', 'A8_full_dy',
                # 'CMS7', 'CMS8',
                # 'CMS13-00y04', 'CMS13-04y08', 'CMS13-08y12', 'CMS13-12y16', 'CMS13-16y24',
                'CMS13_dQ_106to170', 'CMS13_dQ_170to350', 'CMS13_dQ_350to1000',
                # 'LHCb7', 'LHCb8', 'LHCb13_dy', 'LHCb5',
                'A7_W-combined', 'CMS8_W-electron', 'CMS8_W-muon',
                'PHE200',
                # 'STAR510',
                'E288-200', 'E288-300', 'E288-400',
                'E772',
                'E605',
                'E537-dQ'
                ],
                ["DataLib/DY/", "DataLib/DY_W/", "DataLib/DY_angular/"])

### A4: ATLAS 8 (all three y bins) and the ATLAS 13 W sets; CMS Z sets kept as comments.
theData_A = loadData([
                'A8-A4-00y10', 'A8-A4-10y20', 'A8-A4-20y35',
                # 'CMS13-A4',
                # 'CMS8-A4-00y10', 'CMS8-A4-10y21',
                'A13_Wp-A4', 'A13_Wm-A4'
                ],
                ["DataLib/DY/", "DataLib/DY_W/", "DataLib/DY_angular/"])

### SIDIS: HERMES (vmsub) + COMPASS, with F_UU,L (proc_id 2041), as in the fit
theData_SIDIS = loadData([
                'hermes3D.p.pi+', 'hermes3D.p.pi-', 'hermes3D.p.k+', 'hermes3D.p.k-',
                'hermes3D.d.pi+', 'hermes3D.d.pi-', 'hermes3D.d.k+', 'hermes3D.d.k-',
                'compass.d.h+', 'compass.d.h-'
                ],
                ["DataLib/unpolSIDIS/"])

setDY = theData_DY.cut(cutFuncDY)
setDY.prepare()

setDYA = theData_A.cut(cutFuncDY)
setDYA.prepare()

setSIDIS = theData_SIDIS.cut(cutFuncSIDIS)
setSIDIS = setSIDIS.cut(makeFUUL)
setSIDIS.prepare()

print(setDY)
print(setDYA)
print(setSIDIS)

#%%
KIN_COLS = ["Q_min", "Q_max", "Q_avg", "qT_min", "qT_max", "qT_avg", "y_min", "y_max",
            "x_min", "x_max", "x_avg", "z_min", "z_max", "z_avg", "pT_min", "pT_max", "pT_avg",
            "proc_id"]

summary = []

def pointTable(data, theory, extra=None):
    """per-point table: set, id, kinematics, data, uncorrelated error, theory (+ extra columns)"""
    rows = []
    k = 0
    for s in data:
        n = s.numberOfPoints
        d = s.df.reset_index(drop=True)
        t = pandas.DataFrame({"set": s.name, "id": d["id"]})
        for c in KIN_COLS:
            if c in d.columns:
                t[c] = d[c]
        t["xSec"] = d["xSec"]
        t["sigma_unc"] = numpy.sqrt(s._variances)
        t["theory"] = theory[k:k+n]
        if extra is not None:
            for name, arr in extra.items():
                t[name] = arr[k:k+n]
        k += n
        rows.append(t)
    return pandas.concat(rows, ignore_index=True)


def addSummary(block, data, theory, seconds):
    total, perSet = data.chi2(theory)
    for s, c in zip(data, perSet):
        summary.append({"block": block, "set": s.name, "N": s.numberOfPoints,
                        "chi2": c, "chi2/N": c/s.numberOfPoints, "time_block_s": seconds})
    summary.append({"block": block, "set": "TOTAL", "N": data.numberOfPoints,
                    "chi2": total, "chi2/N": total/data.numberOfPoints, "time_block_s": seconds})
    pandas.DataFrame(summary).to_csv(summaryFile, index=False)
    print(f"[{block}] chi2/N = {total/data.numberOfPoints:.4f}  ({data.numberOfPoints} points, {seconds:.1f} s)")


summaryFile = outName("summary")

#%%
### Block 1: DY
t0 = time.time()
thDY = Cerynia.harpyInterface.xsec(setDY)
dt = time.time() - t0
f = outName("DY")
pointTable(setDY, thDY).to_csv(f, index=False)
print("written", f)
addSummary("DY", setDY, thDY, dt)

#%%
### Block 2: DY A4 (ratio observable: numerator and weight (denominator) are both KPC integrals, saved separately)
t0 = time.time()
weightA = Cerynia.harpyInterface.compute_weight(setDYA)
### raw numerator computed once (same call as inside harpyInterface.xsec), then matched with and without the weight
rawA = Cerynia.harpyInterface._xsec_df(setDYA.df, setDYA.processType, "default")
thA_num = setDYA.match(rawA)
thA = setDYA.match(rawA / numpy.asarray(weightA, dtype=float))
dt = time.time() - t0
f = outName("DY-A4")
pointTable(setDYA, thA, extra={"theory_numerator": thA_num, "weight_raw": weightA}).to_csv(f, index=False)
print("written", f)
addSummary("DY-A4", setDYA, thA, dt)

#%%
### Block 3: SIDIS
t0 = time.time()
thSIDIS = Cerynia.harpyInterface.xsec(setSIDIS)
dt = time.time() - t0
f = outName("SIDIS")
pointTable(setSIDIS, thSIDIS).to_csv(f, index=False)
print("written", f)
addSummary("SIDIS", setSIDIS, thSIDIS, dt)

print("summary written", summaryFile)
print("DONE, MODE =", MODE)
