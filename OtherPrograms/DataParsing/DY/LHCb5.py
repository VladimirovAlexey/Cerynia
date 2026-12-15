"""
Parsing of LHCb 5.02 TeV Z/gamma* -> mu+mu- transverse-momentum spectrum,
dsigma/dpT in pb/GeV, integrated over the LHCb fiducial region.

Source: /data/arTeMiDe_Repository/data/LHCb/hepdata_2308_12940.json
Output: /data/arTeMiDe_Repository/Cerynia/DataLib/DY/LHCb5.csv

Dataset:
    LHCb5 -- arXiv:2308.12940

---------------------------------------------------------------------------
KINEMATICS 
    * 60<M<120 GeV
    * Both muons pT>20 GeV, 2.0<eta<4.5.

NORMALIZATION (thFactor)
    The data are dsigma/dpT (per GeV), so thFactor = atmdeFactor/(dqT), as for 
    LHCb13(2016)/LHCb13(2021). No |y| symmetrization factor: LHCb is single-arm.

UNCERTAINTIES. 
    The JSON gives stat, syst, lumi separately (all absolute).
    * lumi (2.0%, 100% correlated) -> normErr=[0.02].
    * stat -> uncorrErr_0. 
    * syst: the systematic uncertainties are assummed to be 50% correlated.
            A source with correlation rho=0.5 between all bins is reproduced
            by splitting it into a fully-correlated part sigma/sqrt(2) (corrErr_0)
            and an uncorrelated part sigma/sqrt(2) (uncorrErr_1).
"""

import sys
import json
import numpy as np

sys.path.append("/home/sara/data/arTeMiDe_Repository/Cerynia")

from Cerynia import DataSet

path_to_data = "/home/sara/data/arTeMiDe_Repository/data/"
path_to_save = "/home/sara/data/arTeMiDe_Repository/Cerynia/DataLib/DY/"

 # <Q> forced to Z mass, as for the other LHCb sets
M_Z = 91. 


#%%
# ============================================================================
# LHCb 5.02 TeV, pT differential -- arXiv:2308.12940
# ============================================================================
with open(path_to_data + "LHCb/hepdata_2308_12940.json") as f:
    values = json.load(f)["values"]

### M(mu mu) window and PT(mu)>20 GeV cut
Q_min, Q_max = 60., 120.
### 5.02 TeV
s = 5020.**2
### Process is Z-DY for p-p
ps_def, h_1, h_2, proc_id = 1, 1, 1, 3
y_min, y_max = 2., 4.5
includeCuts = True
cutParams = [20., 20., 2., 4.5]
### 2% luminosity uncertainty, fully correlated
lumUncertainty = 0.02
normErr = [lumUncertainty]

ds = DataSet.empty("DY", name="LHCb5", comment="LHCb 5.02TeV", reference="arXiv:2308.12940",
                    normErr=normErr, isNormalized=False)


for i, v in enumerate(values):
    qT_min, qT_max = float(v["x"][0]["low"]), float(v["x"][0]["high"])
    y0 = v["y"][0]
    xSec = float(y0["value"])
    errs = {e["label"]: float(e["symerror"]) for e in y0["errors"]}
    stat, syst = errs["stat"], errs["syst"] 

    #### Artemide computes the avarage over bin, this factor compensates this
    atmdeFactor = (Q_max - Q_min) * (y_max - y_min) * (qT_max - qT_min)

    ds.add_point(dict(
        id=f"LHCb5.{i}", ps_def=ps_def, h_1=h_1, h_2=h_2, proc_id=proc_id,
        s=s, Q_min=Q_min, Q_max=Q_max, Q_avg=M_Z, y_min=y_min, y_max=y_max,
        qT_min=qT_min, qT_max=qT_max,
        ### Divide by bin size (data in pb/GeV)
        thFactor=atmdeFactor / (qT_max - qT_min),
        includeCuts=includeCuts,
        cutParams_0=cutParams[0], cutParams_1=cutParams[1],
        cutParams_2=cutParams[2], cutParams_3=cutParams[3],
        xSec=xSec,
        ### Statistical
        uncorrErr_0=stat,
        ### Uncorrelarted part of systematic uncertainties 
        uncorrErr_1=errs["syst"]/np.sqrt(2.),
        ### Correlated part of systematic uncertainties
        corrErr_0 =errs["syst"]/np.sqrt(2.)

    ))

ds.save_csv(path_to_save + ds.name + ".csv")
