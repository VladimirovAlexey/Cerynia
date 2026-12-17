"""
Parsing of ATLAS 8 TeV Z -> l+l- transverse-momentum spectrum in 8 |y| bins,
measured in the full phase space of the decay leptons (no fiducial cuts).

Source: /data/arTeMiDe_Repository/data/ATLAS/2309.09318/Table1.csv ... Table8.csv
        (HEPData record 144246 v2, CSV export; one table per |y| bin)
Output: /data/arTeMiDe_Repository/Cerynia/DataLib/DY/A8_full_dy.csv

Dataset (arXiv:2309.09318):
    A8full -- one table with all 8 |y| bins (0-0.4-...-2.4, 2.4-2.8, 2.8-3.6).
    Not to be confused with A8-* (arXiv:1512.02192, same data-taking period but
    fiducial measurement, 66<m<116 GeV).

---------------------------------------------------------------------------
KINEMATICS
    * 80 < m_ll < 100 GeV
    * |y| bins: 0-0.4-...-2.4, 2.4-2.8, 2.8-3.6 (last bin is 0.8 wide).
    * No lepton cuts: this is the key difference with the other set in
      the library -> includeCuts=False.

NORMALIZATION (thFactor)
    The paper writes d2sigma/dpT dy, but the HEPData numbers are dsigma/dpT
    [pb/GeV] INTEGRATED over each |y| bin. Therefore, as for ATLAS8.py:
    thFactor = 2 * atmdeFactor / dqT.
    atmdeFactor converts arTeMiDe's bin average into the cross section
    integrated over y in [y_min,y_max]; x2 adds the mirror bin y<0 (|y| bin);
    /dqT makes it per GeV.

UNCERTAINTIES
    Each point has two uncertainties in HEPData:
      "tot"  = stat (+) syst, without luminosity (Fig.7 caption: "The
               uncertainty of 1.8% in the integrated luminosity is not
               included").
      "lumi" = 1.8% of the value in every bin.
     -> "lumi" goes into normErr=[0.018] (fully correlated normalization). With a
         single dataset it is one common nuisance for all 8 |y| bins.
     -> "tot" goes into uncorrErr_0. 
"""

import sys
import csv

sys.path.append("/data/arTeMiDe_Repository/Cerynia")

from Cerynia import DataSet

path_to_data = "/data/arTeMiDe_Repository/data/"
path_to_save = "/data/arTeMiDe_Repository/Cerynia/DataLib/DY/"

# <Q> forced to Z mass, as in the other Z-peak sets
M_Z = 91. 


#%%
# ============================================================================
# ATLAS 8 TeV, full lepton phase space -- arXiv:2309.09318
# ============================================================================
### HEPData Tables 1-8 = pT spectra in the 8 |y| bins (Table 9 = dsigma/d|y|, Table 10 = normalized; not used).
### The |y| range of each table is given only in its description line, so it is listed here.
yBins = [(1, 0.0, 0.4), (2, 0.4, 0.8), (3, 0.8, 1.2), (4, 1.2, 1.6),
         (5, 1.6, 2.0), (6, 2.0, 2.4), (7, 2.4, 2.8), (8, 2.8, 3.6)]


def _read_hepdata_csv(path):
    """
    Read a HEPData CSV export: skip "#:" comment lines and the column-header row.
    Columns: pT, pT_low, pT_high, dsigma/dpT, tot+, tot-, lumi+, lumi-.
    """
    with open(path) as f:
        rows = [r for r in csv.reader(l for l in f if not l.startswith("#")) if r]
    return [[float(x) for x in r] for r in rows[1:]]

### M(ll) window
Q_min, Q_max = 80., 100.
### 8 TeV
s = 8000.**2
### Process is Z-DY for p-p
ps_def, h_1, h_2, proc_id = 1, 1, 1, 3
### Main difference with the older ATLAS 8 TeV data set -> full lepton phase space: no fiducial cuts
includeCuts = False
### 1.8% luminosity uncertainty, common to all bins
lumUncertainty = 0.018
normErr = [lumUncertainty]

### One dataset for all rapidity bins
name = "A8_full_dy"
ds = DataSet.empty("DY", name=name,
                    comment="ATLAS 8TeV full lepton phase space, y-differential (|y|<3.6)",
                    reference="arXiv:2309.09318", normErr=normErr, isNormalized=False)

# Running point index over the whole dataset (as in LHCb13_dy.csv)
n = 0   

### Tables in |y| order, so the points come out ordered 0<|y|<0.4, 0.4<|y|<0.8, ...
for tab, y_min, y_max in yBins:

    for r in _read_hepdata_csv(path_to_data + f"ATLAS/2309.09318/Table{tab}.csv"):
        qT_min, qT_max = r[1], r[2]
        xSec = r[3]
        ### errors are symmetric in HEPData (tot+ = -tot-); lumi (r[6]) is in normErr
        errs = {"tot": r[4]}

        #### arTeMiDe computes the average over bin, this factor compensates this
        atmdeFactor = (Q_max - Q_min) * (y_max - y_min) * (qT_max - qT_min)

        ds.add_point(dict(
            id=f"{name}.{n}",
            ps_def=ps_def, h_1=h_1, h_2=h_2, proc_id=proc_id,
            s=s, Q_min=Q_min, Q_max=Q_max, Q_avg=M_Z, y_min=y_min, y_max=y_max,
            qT_min=qT_min, qT_max=qT_max,
            ### Factor 2 to symmetrize y (|y| bin); divide by qT bin only (data per GeV, not per unit y)
            thFactor=2. * atmdeFactor / (qT_max - qT_min),
            includeCuts=includeCuts,
            xSec=xSec,
            ### stat (+) syst without lumi; lumi is in normErr
            uncorrErr_0=errs["tot"],
        ))
        n += 1

### Saved once, after all rapidity bins have been added
ds.save_csv(path_to_save + ds.name + ".csv")
