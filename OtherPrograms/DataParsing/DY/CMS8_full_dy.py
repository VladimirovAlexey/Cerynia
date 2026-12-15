"""
Parsing of CMS 8 TeV Z/gamma* -> mu+mu- cross section, double differential in
(qT, |y|), d2sigma/dqT/d|y| in pb/GeV, 5 rapidity bins.

Source: /data/arTeMiDe_Repository/data/CMS/hepdata_1504_03511.json
        + stat/syst split hand-typed from Table 2 of the paper 
Output: /data/arTeMiDe_Repository/Cerynia/DataLib/DY/CMS8_full_dy.csv

Dataset (arXiv:1504.03511):
    CMS8_dy -- one table with all 5 |y| bins (0-0.4-...-2.0), 50 points.
    
NOTE: not to be confused with the existing "CMS8" dataset (CMS.py,
arXiv:1606.05864, rapidity-inclusive 60<M<120).

---------------------------------------------------------------------------
KINEMATICS 
    * 81 < M(mu mu) < 101 GeV
    * |y| < 2 in bins of 0.
    * Lepton cuts:
        - leading muon pT>25 GeV, |eta|<2.1 
        - second muon pT>10 GeV, |eta|<2.4

CUTS: 
    arTeMiDe's cutParams = [pT1, pT2, eta_min, eta_max] supports asymmetric
    pT but a single common eta window. CMS uses |eta|<2.1 for the leading and
    |eta|<2.4 for the second muon. I use the stricter common window |eta|<2.1.

NORMALIZATION (thFactor)
    The data are d2sigma/(dqT d|y|). arTeMiDe returns the bin average, so
    atmdeFactor=(dQ)(dy)(dqT) turns it into the bin-integrated cross section
    for y in [y_min,y_max] (positive y only). Then:
      * factor 2   -> |y| bin = [y_min,y_max] U [-y_max,-y_min]
      * /(dqT)     -> differential in qT
      * /(d|y|)    -> differential in |y|  

UNCERTAINTIES
    The JSON gives one total uncertainty per point = stat (+) syst, where
    the paper's syst INCLUDES the 2.6% luminosity uncertainty.
    Hence:
      * lumi 2.6% -> normErr (global, 100% correlated), removed from points
      * stat      -> taken from the paper's Table 2 (%), uncorrErr_0
      * syst w/o lumi = sqrt(total^2 - stat^2 - lumi^2)   (total from JSON)
        dominated by efficiency corrections, for which CMS assumes 100%
        correlation between bins (sec.6) -> corrErr_0.
"""

import sys
import json
import numpy as np

sys.path.append("/home/sara/data/arTeMiDe_Repository/Cerynia")

from Cerynia import DataSet

path_to_data = "/home/sara/data/arTeMiDe_Repository/data/"
path_to_save = "/home/sara/data/arTeMiDe_Repository/Cerynia/DataLib/DY/"

# <Q> forced to Z mass, as in the other Z-peak sets
M_Z = 91.  

### The stat and syst uncertainties [%] are hand-typed from Table 2 of the paper; 
### since the JSON file shows stat(+)syst, we will have to separate stat and
### syst manually. Furthermore, it turns out that syst includes the 2.6% luminosity. 
### The rows = qT bins and the columns = |y| bins 0-0.4, 0.4-0.8, 0.8-1.2, 1.2-1.6, 1.6-2.0.

stat_table = [
    [0.10, 0.10, 0.10, 0.12, 0.18],   # [0,20]
    [0.19, 0.19, 0.20, 0.24, 0.34],   # [20,40]
    [0.30, 0.31, 0.35, 0.41, 0.57],   # [40,60]
    [0.47, 0.48, 0.52, 0.62, 0.87],   # [60,80]
    [0.69, 0.71, 0.77, 0.89, 1.25],   # [80,100]
    [1.02, 1.01, 1.10, 1.25, 1.76],   # [100,120]
    [1.36, 1.42, 1.55, 1.72, 2.40],   # [120,140]
    [1.57, 1.57, 1.69, 1.93, 2.67],   # [140,170]
    [2.36, 2.35, 2.61, 2.99, 4.00],   # [170,200]
    [2.01, 1.96, 2.21, 2.45, 3.40],   # [200,1000]
]
syst_table = [
    [2.84, 2.85, 2.85, 2.85, 2.87],   # [0,20]
    [2.85, 2.86, 2.87, 2.90, 2.94],   # [20,40]
    [2.93, 2.94, 2.97, 3.04, 3.14],   # [40,60]
    [2.97, 2.98, 3.00, 3.08, 3.25],   # [60,80]
    [3.09, 3.09, 3.12, 3.19, 3.40],   # [80,100]
    [3.16, 3.13, 3.15, 3.24, 3.51],   # [100,120]
    [3.19, 3.19, 3.22, 3.27, 3.54],   # [120,140]
    [3.22, 3.21, 3.24, 3.32, 3.67],   # [140,170]
    [3.37, 3.36, 3.43, 3.56, 4.08],   # [170,200]
    [3.24, 3.21, 3.34, 3.44, 3.67],   # [200,1000]
]

y_bins = [(0.0, 0.4, "00y04"), (0.4, 0.8, "04y08"), (0.8, 1.2, "08y12"),
           (1.2, 1.6, "12y16"), (1.6, 2.0, "16y20")]

#%%
# ============================================================================
# CMS 8 TeV, Table 2 -- arXiv:1504.03511
# ============================================================================
with open(path_to_data + "CMS/hepdata_1504_03511.json") as f:
    values = json.load(f)["values"]

### M(mu mu) window 
Q_min, Q_max = 81., 101.
### 8 TeV
s = 8000.**2
### Process is Z-DY for p-p
ps_def, h_1, h_2, proc_id = 1, 1, 1, 3
###Fiducial cuts
includeCuts = True
cutParams = [25., 10., -2.1, 2.1]
### 2.6% luminosity uncertainty, common to all bins
lumUncertainty = 0.026
normErr = [lumUncertainty]
### treat the (non-lumi) systematic as fully correlated across all points (all |y| bins)
SYST_CORRELATED = True

### One dataset for all rapidity bins
name = "CMS8_full_dy"
ds = DataSet.empty("DY", name=name, comment="CMS 8TeV y-differential (|y|<2) absolute",
                    reference="arXiv:1504.03511", normErr=normErr, isNormalized=False)

# Running point index over the whole dataset (as in LHCb13_dy.csv)
n = 0 

for j, (y_min, y_max, tag) in enumerate(y_bins):
    for i, v in enumerate(values):
        qT_min, qT_max = float(v["x"][0]["low"]), float(v["x"][0]["high"])
        yv = v["y"][j]
        assert yv["group"] == j
        xSec = float(yv["value"])
        totErr = float(yv["errors"][0]["symerror"])  # absolute, stat(+)syst(+)lumi

        stat = xSec * 0.01 * stat_table[i][j]
        lumi = xSec * lumUncertainty
        syst2 = totErr**2 - stat**2 - lumi**2
        syst = np.sqrt(max(syst2, 0.))

        ### cross-check JSON total vs paper Table 2 
        # paperTot = xSec * 0.01 * np.hypot(stat_table[i][j], syst_table[i][j])
        # if abs(paperTot / totErr - 1.) > 0.03 or syst2 <= 0.:
        #     print(f"WARNING {name}.{n} ({tag}, qT bin {i}): JSON total {totErr:.4g} vs paper {paperTot:.4g}, syst^2={syst2:.3g}")

        #### arTeMiDe computes the avarage over bin, this factor compensates this
        atmdeFactor = (Q_max - Q_min) * (y_max - y_min) * (qT_max - qT_min)

        ds.add_point(dict(
            id=f"{name}.{n}", ps_def=ps_def, h_1=h_1, h_2=h_2, proc_id=proc_id,
            s=s, Q_min=Q_min, Q_max=Q_max, Q_avg=M_Z, y_min=y_min, y_max=y_max,
            qT_min=qT_min, qT_max=qT_max,
            ### Factor 2 to symmetrize y; divide by qT AND |y| bin widths (d2sigma/dqT/d|y|)
            thFactor=2. * atmdeFactor / (qT_max - qT_min) / (y_max - y_min),
            includeCuts=includeCuts,
            cutParams_0=cutParams[0], cutParams_1=cutParams[1],
            cutParams_2=cutParams[2], cutParams_3=cutParams[3],
            xSec=xSec,
            uncorrErr_0=stat,
            corrErr_0=syst
        ))
        
        n += 1

### Saved once, after all rapidity bins have been added
ds.save_csv(path_to_save + ds.name + ".csv")
