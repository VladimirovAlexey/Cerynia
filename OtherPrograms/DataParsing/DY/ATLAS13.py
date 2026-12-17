"""
Parsing of ATLAS 13 TeV Z/gamma* -> l+l- transverse-momentum spectrum,
normalized to 1/sigma, rapidity-inclusive.

Source: /data/arTeMiDe_Repository/data/ATLAS/A13.json  (HEPData JSON export)
Output: /data/arTeMiDe_Repository/Cerynia/DataLib/DY/A13-norm.csv

Ported from the old
DataProcessor/OtherPrograms/DataParsing/ReadDYdataFiles(ATLAS13).py --
definitions (process code, s, Q/y-range, thFactor, cuts, error split) are
kept identical to the old parsing.

Raw format: HEPData JSON, "values" is a flat list of 44 points, each with
x[0].low/high (qT bin) and two y-entries: y[0] (group 0) is the actual
(1/sigma)dsigma/dqT value with two percentage errors (errors[0]=correlated,
errors[1]=uncorrelated, both "N.NNNN%" strings); y[1] (group 1) is an
unrelated correction/acceptance factor, unused, exactly as old parsing.

Dataset:
    A13-norm -- arXiv:1912.02844

Result of inspection 17.12.2026 (KPC27 project, after the preliminary fit gave
chi2/N ~ 5.8-6.5 for this set):
    The uncertainty treatment was checked against the paper, ATLAS,
    Eur.Phys.J.C 80 (2020) 616 [arXiv:1912.02844], Sec. 4, Sec. 5.1, Tables 3-4.
    - The combined normalized pT(ll) spectrum (Table 4 = HEPData Table 4a) is
      published with two uncertainties per bin only: "Corr." (bin-to-bin
      correlated systematics, largely cancelled by the 1/sigma_fid
      normalization) and "Uncorr." (data and MC statistics + bin-to-bin
      uncorrelated systematics). No breakdown by source is given in the paper.
      corrErr_0 = Corr. (one fully correlated source), uncorrErr_0 = Uncorr.:
      this is the best possible with the published information. Correct.
    - Luminosity (2.1%) applies only to the absolute measurements: normErr=[]
      is correct.
    - Values are at Born level (QED FSR removed); y[1] (group 1) is the k_dr
      factor Born->dressed. Using group 0 and ignoring k_dr is correct for
      artemide (no QED FSR in the theory).
    - Fiducial cuts pT(l)>27 GeV, |eta(l)|<2.5, m(ll)=66-116 GeV: as in the
      parsing.
    - Spot-check of values and percentages at low qT against Table 4: agree.
    - HEPData error in the last bin (900-2500 GeV): JSON value 2.51767e-06,
      paper 1.5735e-09; ratio = 1600 = bin width, i.e. that HEPData bin is not
      divided by the bin width. Irrelevant for TMD fits (far outside the cuts).
    - Absolute values: only the integrated fiducial cross section is published
      (Table 3, Born, combined: 736.2 +- 0.2 (stat) +- 6.4 (sys) +- 15.5 (lumi)
      pb). The differential spectrum is published only normalized. HEPData
      (ins1768911) could not be checked for extra tables (absolute, per-channel,
      breakdown by source): automated access refused.
    - Remarks (not errors of the parsing): (1) for a normalized spectrum the
      true correlated shifts change sign across qT; a single same-sign source
      acts like a normalization change, which the "integral" normalization
      removes (hence sys.shift = 0.000% in the fit). (2) With
      normalizationMethod="integral" the theory is rescaled to the data
      integral over the points passing the cut (qT = 0-10 GeV, 5 points), while
      the data are normalized to the full sigma_fid; the fluctuation of the
      in-window data sum is not in the covariance. (3) Errors are 0.05-0.18%
      per point, so a ~0.3% shape mismatch already gives chi2/N of several
      units: the high chi2 is due to the precision of the data, not to the
      error treatment.
"""

import sys
import json
sys.path.append("/data/arTeMiDe_Repository/Cerynia")

from Cerynia import DataSet

path_to_data = "/data/arTeMiDe_Repository/data/"
path_to_save = "/data/arTeMiDe_Repository/Cerynia/DataLib/DY/"

M_Z = 91.  # forces <Q> = Z-boson mass rather than the (very close) bin midpoint,
           # matching the old parsing's explicit p["<Q>"]=M_Z override

#%%
# ============================================================================
# ATLAS 13 TeV -- arXiv:1912.02844
# ============================================================================
with open(path_to_data + "ATLAS/A13.json") as f:
    values = json.load(f)["values"]

### M(ll) window and lepton pT>27 GeV, |eta|<2.5 cuts (as in old parsing)
Q_min, Q_max = 66., 116.
### 13 TeV
s = 13000.**2
### Process is Z-DY for p-p
ps_def, h_1, h_2, proc_id = 1, 1, 1, 3
### full rapidity window (as in old parsing; no symmetrize factor needed)
y_min, y_max = -2.5, 2.5
includeCuts = True
cutParams = [27., 27., -2.5, 2.5]
### normalized (1/sigma)dsigma/dqT measurement -- no luminosity/normalization
### error (old parsing's normErr.append(lumUncertainty) line was commented out)
normErr = []

ds = DataSet.empty("DY", name="A13-norm", comment="ATLAS 13TeV normalized to 1/sigma",
                    reference="arXiv:1912.02844", normErr=normErr, isNormalized=True)

for i, v in enumerate(values):
    qT_min, qT_max = float(v["x"][0]["low"]), float(v["x"][0]["high"])
    y0 = v["y"][0]  # group 0 = the actual cross-section value; y[1] (group 1) is unused, as in old parsing
    xSec = float(y0["value"])
    ### errors are given as percentages ("N.NNNN%"): errors[0]=correlated, errors[1]=uncorrelated
    corrErr_0 = xSec * 0.01 * float(y0["errors"][0]["symerror"][:-1])
    uncorrErr_0 = xSec * 0.01 * float(y0["errors"][1]["symerror"][:-1])

    #### artemide computes the avarage over bin, this factor compensates this
    atmdeFactor = (Q_max - Q_min) * (y_max - y_min) * (qT_max - qT_min)

    ds.add_point(dict(
        id=f"A13-norm.{i}", ps_def=ps_def, h_1=h_1, h_2=h_2, proc_id=proc_id,
        s=s, Q_min=Q_min, Q_max=Q_max, Q_avg=M_Z, y_min=y_min, y_max=y_max,
        qT_min=qT_min, qT_max=qT_max,
        ### divide by bin size, no symmetrize factor (as in old parsing)
        thFactor=atmdeFactor / (qT_max - qT_min),
        includeCuts=includeCuts,
        cutParams_0=cutParams[0], cutParams_1=cutParams[1],
        cutParams_2=cutParams[2], cutParams_3=cutParams[3],
        xSec=xSec,
        uncorrErr_0=uncorrErr_0,
        corrErr_0=corrErr_0,
    ))

ds.save_csv(path_to_save + ds.name + ".csv")
