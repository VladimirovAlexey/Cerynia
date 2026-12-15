"""
Parsing of CMS 13 TeV Z -> mu+mu- angular coefficients A0-A7 (Collins-Soper
frame), 2 rapidity bins, |y|<1, 1<|y|<2.4

Source: /data/arTeMiDe_Repository/data/CMS-angular-coefficients/CMS13_A{0..7}_full_dy.json
Output: /data/arTeMiDe_Repository/Cerynia/DataLib/DY_angular/CMS13-A{0..7}.csv

Datasets (arXiv:2604.25678) 
    8 datasets, one per oefficient, each containing both |y| bins
    (|y|<1, 1<|y|<2.4)

---------------------------------------------------------------------------
KINEMATICS
    * 81 < m_ll < 101 GeV
    * |y| bins: 0-1., 1.-2.4
    * Full angular phase space of the muons -> includeCuts = False.

NORMALIZATION
  Same scheme as CMS8.py / ATLAS8.py:
    * thFactor = 1: A_i is a dimensionless ratio. Every bin-size or y-symmetry
      factor (2 for |y|, 1/dqT, ...) would multiply both numerator 
      and denominator alike and cancel.
    * The weight-process columns (1,1,1,3) = unpolarized Z/gamma* DY tell
      arTeMiDe which cross section is the denominator sigma_UU, so both are
      bin-averaged consistently.
    * proc_id = 20+i for A_i (A0..A7 -> 20..27), the convention of CMS8.py.
    * normErr = [], isNormalized = False: the luminosity uncertainty cancels 
     in a ratio, so no global normalization uncertainty applies to an A_i.

UNCERTAINTIES
    * "stat" (symmetric)        -> uncorrErr_0.
    * "sys"  (asymmetric, +/-)  -> uncorrErr_1 = (plus - minus)/2.
    
"""

import sys
import json

sys.path.append("/home/sarapilo/data/arTeMiDe_Repository/Cerynia")

from Cerynia import DataSet

path_to_data = "/home/sarapilo/data/arTeMiDe_Repository/data/"
path_to_save = "/home/sarapilo/data/arTeMiDe_Repository/Cerynia/DataLib/DY_angular/"

M_Z = 91.1876  # forced to Z mass, as for the CMS8 angular coefficients set

# ============================================================================
# CMS 13 TeV, angular coefficients -- arXiv:2604.25678
# ============================================================================

### M(mu mu) window 
Q_min, Q_max = 81., 101.
### 13 TeV
s = 13000.**2
### Full angular phase space -> no lepton cuts
includeCuts = False
### Weighting process: plain unpolarized DY cross section (ps_def,h_1,h_2,proc_id),
### used by arTeMiDe to build the normalization for these ratio observables.
### A_i (numerator) = proc 20+i; weight (denominator) = unpolarized Z/gamma* DY
ps_def, h_1, h_2 = 1, 1, 1
ps_def_weight, h_1_weight, h_2_weight, proc_id_weight = 1, 1, 1, 3

### Reading each of the .json files that correspond to each A_i
for i in range(8):
    
    coefficient = f"A{i}"
    
    with open(path_to_data + f"CMS-angular-coefficients/CMS13_{coefficient}_full_dy.json") as f:
        A_i = json.load(f)

    name = f"CMS13-{coefficient}"
    ds = DataSet.empty("DY", name=name,
                        comment=f"CMS 13TeV angular coefficient {coefficient}, |y|<1 and 1<|y|<2.4",
                        reference="arXiv:2604.25678", normErr=[], isNormalized=False)

    ### Running point index over the whole dataset
    n = 0  
    
    #### Tables sorted in |y| so the points come out ordered, |y|<1, 1<|y|<2.4
    for table in sorted(A_i["tables"], key = lambda t: t["y_min"]):
        y_min, y_max = table["y_min"], table["y_max"]
        
        for v in table["values"]:
            qT_min, qT_max = float(v["x"][0]["low"]), float(v["x"][0]["high"])
            ### We are interested only in group 0 of the .json tables,
            ### since group 0 = data, group 1 = MiNNLO, group 2 = aMC@NLO
            yv = next(y for y in v["y"] if y["group"] == 0)
   
            xSec = float(yv["value"])
            # err = errors(yv)
            
            ### This part processes the uncertainty block for an experimental data 
            ### point and converts it into a dictionary of symmetric absolute errors indexed 
            ### by their label of the form {“stat”: absolute value, “sys”: 0.absolute value}
            errors = {}
            for error in yv["errors"]:
                if "symerror" in error:
                    errors[error["label"]] = abs(float(error["symerror"]))
                else:
                    a = error["asymerror"]
                    errors[error["label"]] = (float(a["plus"]) - float(a["minus"])) / 2.

            ds.add_point(dict(
                id=f"{name}.{n}", ps_def=ps_def, h_1=h_1, h_2=h_2, proc_id=20 + i,
                ps_def_weight=ps_def_weight, h_1_weight=h_1_weight,
                h_2_weight=h_2_weight, proc_id_weight=proc_id_weight,
                s=s, Q_min=Q_min, Q_max=Q_max, Q_avg=M_Z, y_min=y_min, y_max=y_max,
                qT_min=qT_min, qT_max=qT_max,
                ### dimensionless ratio
                thFactor=1.,
                includeCuts=includeCuts,
                xSec=xSec,
                uncorrErr_0=errors["stat"],
                uncorrErr_1=errors["sys"],
            ))
            n += 1

    ds.save_csv(path_to_save + ds.name + ".csv")
