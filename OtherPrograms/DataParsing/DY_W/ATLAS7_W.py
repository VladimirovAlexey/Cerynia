"""
Parsing of ATLAS 7 TeV W -> l nu transverse-momentum spectrum normalized
to the fiducial cross section: (1/sigma_fid) dsigma_fid/dpT [1/GeV].

Source: /data/arTeMiDe_Repository/data/ATLAS/hepdata_1108_6308_electron.json
        /data/arTeMiDe_Repository/data/ATLAS/hepdata_1108_6308_muon.json
        /data/arTeMiDe_Repository/data/ATLAS/hepdata_1108_6308_combined.json

Output: /data/arTeMiDe_Repository/Cerynia/DataLib/DY_W/A7_W-*.csv

Datasets (arXiv:1108.6308, Phys.Rev.D 85 (2012) 012005):
    A7_W-electron  -- electron channel (Table I)
    A7_W-muon      -- muon channel     (Table I)
    A7_W-combined  -- e+mu combination (Table II)
    Use EITHER the combined set OR the two channels, never both: the dominant
    (response-matrix) uncertainty is fully correlated between e and mu, and
    only the ATLAS combination accounts for it (chi2/dof = 13.0/13).

---------------------------------------------------------------------------
KINEMATICS
    * Fiducial volume (Born level, same for e and mu): pT(l) > 20 GeV,
      |eta(l)| < 2.4, pT(nu) > 25 GeV, mT > 40 GeV.
      -> cutParams = [25, 20, -2.4, 2.4] (the larger pT threshold is the
         neutrino's). The mT > 40 GeV cut cannot be expressed in cutParams.
      Note: artemide applies the same |eta|<2.4 window to the neutrino as
      well, which is not a cut of the measurement.
    * The electron crack (1.37<|eta|<1.52) and |eta_e|<2.47 enter only at
      reconstruction level; they are corrected in the unfolding.
    * No mass window in the measurement. Q is integrated over the full W
      Breit-Wigner, Q = 20-300 GeV, as for CMS8_W (CMS_W.py); in practice the
      lepton cuts remove Q below ~40-50 GeV.
    * y window -2.4..2.4: has no effect, artemide's cut factor vanishes for
      y outside the eta window.

NORMALIZATION (thFactor)
    The data are (1/sigma) dsigma/dpT, i.e. per GeV -> thFactor = atmdeFactor/dqT.
    No factor 2: y_min,y_max already span both signs of y.
    isNormalized=True: the 1/sigma_fid is produced by Cerynia (integral
    normalization), so the constant thFactor cancels.

UNCERTAINTIES
    Normalization cancels all bin-independent uncertainties, in particular the
    3.4% luminosity -> normErr = [].
    The JSON gives stat and sys separately (absolute):
    * stat -> uncorrErr_0
    * sys  -> uncorrErr_1 (for the combined set "sys" = total minus stat).
    Treating sys as uncorrelated follows ATLAS: the dominant response-matrix
    uncertainty (2.4% e, 2.0% mu) is represented in the paper as a diagonal
    covariance. The bin-to-bin covariances of the other sources are not
    published.

pT DEFINITIONS
    The Born ("propag.") definition is used: group 0 of the electron/muon
    JSON files; the combined table exists only for Born.

Result of inspection 17.12.2026 (KPC27 project, data revision of Stage 1):
    Checked against arXiv:1108.6308 (fiducial volume, Born level, error
    columns, combination procedure). Spot check: values and errors of the
    two TMD bins (0-8, 8-23 GeV) in the JSON files agree with Tables I and
    II. Cleaned up the same day: repository paths
    (were /home/sara/...), docstring, and the Q window 60-100 -> 20-300 GeV
    (same as CMS8_W).

---------------------------------------------------------------------------
ORIGINAL NOTES by Sara (parser written by her, git commit 7a4ecf1),
kept verbatim. The points marked "not sure" are answered above; the Q window
she used (60-100 GeV) was changed on 17.12.2026.

    Parsing of ATLAS 7 TeV W -> l nu transverse-momentum spectrum normalized
    to the fiducial cross section: (1/sigma_fid) dsigma_fid/dpT [1/GeV].

    Source: /data/arTeMiDe_Repository/data/ATLAS/hepdata_1108_6308_electron.json
            /data/arTeMiDe_Repository/data/ATLAS/hepdata_1108_6308_muon.json
            /data/arTeMiDe_Repository/data/ATLAS/hepdata_1108_6308_combined.json

    Output: /data/arTeMiDe_Repository/Cerynia/DataLib/DY/A7_W-*.csv

    Datasets (arXiv:1108.6308):
        A7_W-electron  -- electron channel, (Table I)
        A7_W-muon      -- muon channel,     (Table I)
        A7_W-combined  -- e+mu combination  (Table II)

    PROBLEM: arTeMiDe can't exactly reproduce the fiducial cuts of this measurement yet

    ---------------------------------------------------------------------------
    KINEMATICS
        * 60<M<100 GeV (not sure if this is correct).
        * -2.4<|y|<2.4 (not sure if this is correct).
        * Lepton cuts:
            - leading muon pT>20 GeV, |eta|<2.4
            - neutrino pT>25 GeV, no eta cut
            - transverse mass mT>40 GeV (not included in arTeMiDe)

    NORMALIZATION (thFactor)
        The data are (1/sigma) dsigma/dpT, i.e. per GeV -> thFactor = atmdeFactor/dqT.
        No factor 2: y_min,y_max already span both signs of y.
        isNormalized=True because the 1/sigma_fid must be produced by Cerynia.

    UNCERTAINTIES
        Normalization cancels all bin-independent uncertainties, in particular the
        3.4% luminosity -> normErr = [].

        The JSON gives stat and sys separately (all absolute).
        * stat -> uncorrErr_0
        * sys  -> uncorrErr_1 (not sure if this one is okay).

    pT DEFINITIONS
      We are interested in the BORN definition (before QED FSR)
"""

import sys
sys.path.append("/data/arTeMiDe_Repository/Cerynia")

import json
from Cerynia import DataSet

path_to_data = "/data/arTeMiDe_Repository/data/"
path_to_save = "/data/arTeMiDe_Repository/Cerynia/DataLib/DY_W/"

M_W = 80.  # <Q> forced to W mass, as for the CMS_W set (used only in the TMD cut qT/Q)

# To select the correct pT definition (we want BORN pT)
pT_definition = 0 # 0 = Born, 1 = dressed, 2 = bare

### Common definitions for the three datasets
### Process is W-DY for p-p
ps_def, h_1, h_2, proc_id = 1, 1, 1, 6
### 7 TeV
s = 7000.**2
### No mass window in the measurement: full W Breit-Wigner, as for CMS8_W
Q_min, Q_max = 20., 300.
### No effect (cut factor vanishes for y outside the eta window); kept equal to the eta window
y_min, y_max = -2.4, 2.4
### Fiducial volume: pT(nu)>25, pT(l)>20, |eta(l)|<2.4 (mT>40 GeV not representable)
includeCuts = True
cutParams = [25., 20., -2.4, 2.4]
### Normalization cancels all bin-independent uncertainties, in particular the 3.4% luminosity
normErr = []

#%%
# ============================================================================
# ATLAS 7 TeV, W -> e nu -- arXiv:1108.6308, Table I
# ============================================================================

with open(path_to_data + "ATLAS/hepdata_1108_6308_electron.json") as f:
    values = json.load(f)["values"]

ds = DataSet.empty("DY", name="A7_W-electron", comment="ATLAS 7TeV W electron channel, BORN pT, normalized",
                    reference="arXiv:1108.6308", normErr=normErr, isNormalized=True)

for i, v in enumerate(values):
    qT_min, qT_max = float(v["x"][0]["low"]), float(v["x"][0]["high"])
    yv = v["y"][pT_definition]
    assert yv["group"] == pT_definition
    xSec = float(yv["value"])
    errs = {e["label"]: float(e["symerror"]) for e in yv["errors"]}
    stat, sys = errs["stat"], errs["sys"]

    #### arTeMiDe computes the average over bin, this factor compensates this
    atmdeFactor = (Q_max - Q_min) * (y_max - y_min) * (qT_max - qT_min)

    ds.add_point(dict(
        id=f"A7_W-electron.{i}", ps_def=ps_def, h_1=h_1, h_2=h_2, proc_id=proc_id,
        s=s, Q_min=Q_min, Q_max=Q_max, Q_avg=M_W, y_min=y_min, y_max=y_max,
        qT_min=qT_min, qT_max=qT_max,
        ### data per GeV -> divide by qT bin; full y range -> no factor 2
        thFactor=atmdeFactor / (qT_max - qT_min),
        includeCuts=includeCuts,
        cutParams_0=cutParams[0], cutParams_1=cutParams[1],
        cutParams_2=cutParams[2], cutParams_3=cutParams[3],
        xSec=xSec,
        uncorrErr_0=stat,
        uncorrErr_1=sys,
    ))

ds.save_csv(path_to_save + ds.name + ".csv")


#%%
# ============================================================================
# ATLAS 7 TeV, W -> mu nu -- arXiv:1108.6308, Table I
# ============================================================================

with open(path_to_data + "ATLAS/hepdata_1108_6308_muon.json") as f:
    values = json.load(f)["values"]

ds = DataSet.empty("DY", name="A7_W-muon", comment="ATLAS 7TeV W muon channel, BORN pT, normalized",
                    reference="arXiv:1108.6308", normErr=normErr, isNormalized=True)

for i, v in enumerate(values):
    qT_min, qT_max = float(v["x"][0]["low"]), float(v["x"][0]["high"])
    yv = v["y"][pT_definition]
    assert yv["group"] == pT_definition
    xSec = float(yv["value"])
    errs = {e["label"]: float(e["symerror"]) for e in yv["errors"]}
    stat, sys = errs["stat"], errs["sys"]

    #### arTeMiDe computes the average over bin, this factor compensates this
    atmdeFactor = (Q_max - Q_min) * (y_max - y_min) * (qT_max - qT_min)

    ds.add_point(dict(
        id=f"A7_W-muon.{i}", ps_def=ps_def, h_1=h_1, h_2=h_2, proc_id=proc_id,
        s=s, Q_min=Q_min, Q_max=Q_max, Q_avg=M_W, y_min=y_min, y_max=y_max,
        qT_min=qT_min, qT_max=qT_max,
        ### data per GeV -> divide by qT bin; full y range -> no factor 2
        thFactor=atmdeFactor / (qT_max - qT_min),
        includeCuts=includeCuts,
        cutParams_0=cutParams[0], cutParams_1=cutParams[1],
        cutParams_2=cutParams[2], cutParams_3=cutParams[3],
        xSec=xSec,
        uncorrErr_0=stat,
        uncorrErr_1=sys,
    ))

ds.save_csv(path_to_save + ds.name + ".csv")


#%%
# ============================================================================
# ATLAS 7 TeV, W -> l nu, e+mu combination -- arXiv:1108.6308, Table II
# ============================================================================

with open(path_to_data + "ATLAS/hepdata_1108_6308_combined.json") as f:
    values = json.load(f)["values"]

ds = DataSet.empty("DY", name="A7_W-combined", comment="ATLAS 7TeV W combined, BORN pT, normalized",
                    reference="arXiv:1108.6308", normErr=normErr, isNormalized=True)

for i, v in enumerate(values):
    qT_min, qT_max = float(v["x"][0]["low"]), float(v["x"][0]["high"])
    ### single (Born) column in the combined table
    y0 = v["y"][0]
    xSec = float(y0["value"])
    errs = {e["label"]: float(e["symerror"]) for e in y0["errors"]}
    stat, sys = errs["stat"], errs["sys"]

    #### arTeMiDe computes the average over bin, this factor compensates this
    atmdeFactor = (Q_max - Q_min) * (y_max - y_min) * (qT_max - qT_min)

    ds.add_point(dict(
        id=f"A7_W-combined.{i}", ps_def=ps_def, h_1=h_1, h_2=h_2, proc_id=proc_id,
        s=s, Q_min=Q_min, Q_max=Q_max, Q_avg=M_W, y_min=y_min, y_max=y_max,
        qT_min=qT_min, qT_max=qT_max,
        ### data per GeV -> divide by qT bin; full y range -> no factor 2
        thFactor=atmdeFactor / (qT_max - qT_min),
        includeCuts=includeCuts,
        cutParams_0=cutParams[0], cutParams_1=cutParams[1],
        cutParams_2=cutParams[2], cutParams_3=cutParams[3],
        xSec=xSec,
        uncorrErr_0=stat,
        uncorrErr_1=sys,
    ))

ds.save_csv(path_to_save + ds.name + ".csv")
