"""
Parsing of LHCb 5.02 TeV Z/gamma* -> mu+mu- transverse-momentum spectrum,
dsigma/dpT in pb/GeV, integrated over the LHCb fiducial region.

Source: /data/arTeMiDe_Repository/data/LHCb/hepdata_2308_12940.json  (HEPData Table 11)
        + per-source systematics typed from Table 8 of the paper (not on HEPData)
Output: /data/arTeMiDe_Repository/Cerynia/DataLib/DY/LHCb5.csv

Dataset:
    LHCb5 -- arXiv:2308.12940, JHEP 02 (2024) 070

---------------------------------------------------------------------------
KINEMATICS
    * 60<M<120 GeV
    * Both muons pT>20 GeV, 2.0<eta<4.5.
    * Born level in QED.

NORMALIZATION (thFactor)
    The data are dsigma/dpT (per GeV), so thFactor = atmdeFactor/(dqT), as for
    LHCb13(2016)/LHCb13(2021). No |y| symmetrization factor: LHCb is single-arm.

UNCERTAINTIES
    Correlations as given in Sec. 6.2 and App. F of the paper:
    * lumi: 2.0%, 100% correlated -> normErr=[0.02].
    * stat -> uncorrErr_0 (HEPData). The statistical correlations from bin
      migration are small (<=0.18 between neighbouring bins, Table 14) and
      are neglected.
    * syst: split by source, using the percentages of Table 8 (the HEPData
      record gives only the total):
      - efficiency (~1.4% per bin): 92-100% correlated between bins
        (Table 17) -> taken 100% correlated: corrErr_0.
      - background, FSR, closure, calibration (= alignment), migration:
        "assumed to be 50% correlated between different bins" (Sec. 6.2).
        A source with correlation 0.5 between all bins is reproduced by a
        fully correlated part sigma/sqrt(2) (one nuisance per source,
        corrErr_1..corrErr_5) plus an uncorrelated part sigma/sqrt(2)
        (summed in quadrature into uncorrErr_1).
        The migration (unfolding) uncertainty is not named in the paper's
        50% statement; it is treated like the other sources (our choice).
    Check: the quadrature sum of Table 8 agrees with the HEPData syst within
    the rounding of the HEPData numbers (ratio 0.93-1.05 per bin).

Result of inspection 17.12.2026 (KPC27 project, data revision of Stage 1):
    Checked against arXiv:2308.12940 (fiducial volume, Born level, values and
    errors of Table 11 = HEPData). The previous version treated the whole
    syst as one 50%-correlated source (corrErr_0 = uncorrErr_1 = syst/sqrt(2)),
    while the dominant efficiency uncertainty is ~100% correlated. Changed the
    same day (AV request) to the per-source treatment above; repository paths
    (were /home/sara/...).
    In the KPC27 fits (t4) the shape is described well, but the theory is ~10%
    below the data in normalization (the paper finds agreement with NNLO).

---------------------------------------------------------------------------
ORIGINAL NOTES by Sara (parser written by her, git commit 7a4ecf1),
kept verbatim. They describe the previous version of the error treatment.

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

sys.path.append("/data/arTeMiDe_Repository/Cerynia")

from Cerynia import DataSet

path_to_data = "/data/arTeMiDe_Repository/data/"
path_to_save = "/data/arTeMiDe_Repository/Cerynia/DataLib/DY/"

# <Q> forced to Z mass, as for the other LHCb sets
M_Z = 91.

### Table 8 of arXiv:2308.12940: systematic uncertainties in % per pT bin
### columns: Efficiency, Background, FSR, Closure, Calibration, Migration
systTable8 = [
    ((0.0, 2.2),    (1.42, 0.56, 1.15, 0.43, 0.13, 0.54)),
    ((2.2, 3.4),    (1.41, 0.50, 0.64, 0.37, 0.40, 1.73)),
    ((3.4, 4.6),    (1.43, 0.09, 0.09, 0.50, 0.28, 1.66)),
    ((4.6, 5.8),    (1.40, 0.04, 0.55, 0.05, 0.74, 1.18)),
    ((5.8, 7.2),    (1.43, 0.25, 1.27, 0.12, 0.91, 0.36)),
    ((7.2, 8.7),    (1.38, 0.60, 1.19, 2.11, 0.59, 0.02)),
    ((8.7, 10.5),   (1.44, 0.20, 0.14, 0.50, 0.54, 0.04)),
    ((10.5, 12.8),  (1.39, 1.34, 0.48, 0.97, 0.31, 0.03)),
    ((12.8, 15.4),  (1.39, 2.00, 1.11, 0.18, 0.36, 0.01)),
    ((15.4, 19.0),  (1.39, 1.10, 0.71, 1.16, 0.17, 0.00)),
    ((19.0, 34.0),  (1.37, 1.09, 0.09, 1.97, 0.10, 0.00)),
    ((34.0, 120.0), (1.36, 1.03, 0.31, 2.18, 0.16, 0.00)),
]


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
    stat = errs["stat"]

    ### per-source systematics of this bin (Table 8), absolute
    binT8, systPercent = systTable8[i]
    assert (qT_min, qT_max) == binT8
    eff, *halfCorrSources = [p / 100. * xSec for p in systPercent]

    #### Artemide computes the avarage over bin, this factor compensates this
    atmdeFactor = (Q_max - Q_min) * (y_max - y_min) * (qT_max - qT_min)

    point = dict(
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
        ### Uncorrelated halves of the 50%-correlated sources (background, FSR, closure, calibration, migration)
        uncorrErr_1=np.sqrt(sum(e**2 for e in halfCorrSources) / 2.),
        ### Efficiency: fully correlated (Table 17)
        corrErr_0=eff,
    )
    ### Correlated halves of the 50%-correlated sources, one nuisance per source
    for k, e in enumerate(halfCorrSources):
        point[f"corrErr_{k+1}"] = e / np.sqrt(2.)

    ds.add_point(point)

ds.save_csv(path_to_save + ds.name + ".csv")
