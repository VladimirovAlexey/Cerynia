"""
Parsing of ATLAS 13 TeV W+ -> l+ nu and W- -> l- nu transverse-momentum
spectra in the FULL phase space of the decay leptons (low pile-up data):
absolute dsigma/dpT(W) [pb/GeV].

Source: /data/arTeMiDe_Repository/data/ATLAS/HEPData-ins2970689-v1-csv/
        Measureddifferentialcross-sectionforW^+.csv   (HEPData Table 4)
        Measureddifferentialcross-sectionforW^-.csv
Output: /data/arTeMiDe_Repository/Cerynia/DataLib/DY_W/A13_W+.csv, A13_W-.csv

Reference: ATLAS, arXiv:2509.13759, EPJC 86 (2026) 483, HEPData ins2970689 (v1).
Written 15.12.2026 (KPC27 project); new parsing, not ported from old scripts.

Datasets:
    A13_W+  -- W+ -> l+ nu, 10 pT bins (0-600 GeV)
    A13_W-  -- W- -> l- nu, 10 pT bins (0-600 GeV)

---------------------------------------------------------------------------
KINEMATICS
    * The cross section is measured in the full phase space of the decay
      leptons (paper, abstract and Sec.1): no lepton cuts -> includeCuts=False.
    * Born-level leptons, l = e, mu combined; the cross section includes the
      branching ratio to a SINGLE lepton flavour (paper, caption of Fig.10).
      artemide proc_id=4 (W+) / 5 (W-) is the l nu pair of one flavour.
    * No mass window is given (full phase space). Q-range set to 20-300 GeV,
      as in CMS_W.py; <Q> forced to M_W=80 as in the other W sets.
    * Full rapidity range. Maximal possible |y| is ~5.1; set to +-10 for
      safety, as for the full-y Tevatron sets.

NORMALIZATION (thFactor)
    Absolute dsigma/dpT in pb/GeV, integrated over Q and y ->
    thFactor = atmdeFactor/dqT = (Q_max-Q_min)*(y_max-y_min).
    No factor 2: y_min,y_max already span both signs of y.

UNCERTAINTIES
    HEPData gives stat (symmetric) and sys (asymmetric for some W- bins).
    * stat -> uncorrErr_0
    * sys  -> symmetrized as (sys+ - sys-)/2, then the 0.92% luminosity
              uncertainty is removed in quadrature -> uncorrErr_1.
              (The paper states that the 0.92% is included in the breakdown
              of Fig.11; we assume that the HEPData sys column includes it.)
    * luminosity 0.92% (paper, Sec. on systematic uncertainties) -> normErr.
    The HEPData record also has a matrix of STATISTICAL correlations between
    the pT bins (and the angular coefficients), supplied as a separate file.
    The CSV tables "CorrelationTableforW^{+/-}.csv" in this download contain
    only the header, so the correlations are not used (all errors uncorrelated).
"""

import sys
import numpy as np
sys.path.append("/data/arTeMiDe_Repository/Cerynia")

from Cerynia import DataSet

path_to_data = "/data/arTeMiDe_Repository/data/ATLAS/HEPData-ins2970689-v1-csv/"
path_to_save = "/data/arTeMiDe_Repository/Cerynia/DataLib/DY_W/"

M_W = 80.  # <Q> forced to W mass, as for the other W sets


def _read_hepdata_csv(path):
    """
    Read a HEPData CSV table: "#:" header lines, one column-header line, then
    data rows "x, x_low, x_high, y, stat+, stat-, sys+, sys-" (signed +/- pairs).
    Returns a list of float rows.
    """
    with open(path) as f:
        lines = [line.strip() for line in f]
    lines = [line for line in lines if line and not line.startswith("#")]
    return [[float(v) for v in line.split(",")] for line in lines[1:]]  # drop column header


### 13 TeV
s = 13000.**2
### No mass window in full phase space; same Q-range as CMS_W.py
Q_min, Q_max = 20., 300.
### Full y-range, maximum possible |y|~5.1. I set +-10 for safety
y_min, y_max = -10., 10.
### Full phase space of the decay leptons -> no fiducial cuts
includeCuts = False
cutParams = [0., 0., -10., 10.]
### 0.92% luminosity uncertainty (paper, section on systematic uncertainties)
lumUncertainty = 0.0092
normErr = [lumUncertainty]

#%%
# ============================================================================
# ATLAS 13 TeV, W+ -> l+ nu, full phase space -- arXiv:2509.13759
# ============================================================================
rows = _read_hepdata_csv(path_to_data + "Measureddifferentialcross-sectionforW^+.csv")

### Process is W+ for p-p
ps_def, h_1, h_2, proc_id = 1, 1, 1, 4

ds = DataSet.empty("DY", name="A13_W+", comment="ATLAS 13TeV W+ full lepton phase space, BORN pT, absolute",
                    reference="arXiv:2509.13759", normErr=normErr, isNormalized=False)

for i, (x, qT_min, qT_max, xSec, statp, statm, sysp, sysm) in enumerate(rows):
    sys_sym = (sysp - sysm) / 2.
    ### remove the luminosity part (it is carried by normErr)
    assert sys_sym > lumUncertainty * xSec
    sys_noLum = np.sqrt(sys_sym**2 - (lumUncertainty * xSec)**2)

    #### arTeMiDe computes the average over bin, this factor compensates this
    atmdeFactor = (Q_max - Q_min) * (y_max - y_min) * (qT_max - qT_min)

    ds.add_point(dict(
        id=f"A13_W+.{i}", ps_def=ps_def, h_1=h_1, h_2=h_2, proc_id=proc_id,
        s=s, Q_min=Q_min, Q_max=Q_max, Q_avg=M_W, y_min=y_min, y_max=y_max,
        qT_min=qT_min, qT_max=qT_max,
        ### data per GeV -> divide by qT bin; full y range -> no factor 2
        thFactor=atmdeFactor / (qT_max - qT_min),
        includeCuts=includeCuts,
        cutParams_0=cutParams[0], cutParams_1=cutParams[1],
        cutParams_2=cutParams[2], cutParams_3=cutParams[3],
        xSec=xSec,
        uncorrErr_0=(statp - statm) / 2.,
        uncorrErr_1=sys_noLum,
    ))

ds.save_csv(path_to_save + ds.name + ".csv")

#%%
# ============================================================================
# ATLAS 13 TeV, W- -> l- nu, full phase space -- arXiv:2509.13759
# ============================================================================
rows = _read_hepdata_csv(path_to_data + "Measureddifferentialcross-sectionforW^-.csv")

### Process is W- for p-p
ps_def, h_1, h_2, proc_id = 1, 1, 1, 5

ds = DataSet.empty("DY", name="A13_W-", comment="ATLAS 13TeV W- full lepton phase space, BORN pT, absolute",
                    reference="arXiv:2509.13759", normErr=normErr, isNormalized=False)

for i, (x, qT_min, qT_max, xSec, statp, statm, sysp, sysm) in enumerate(rows):
    ### sys is asymmetric in some bins (e.g. 17-27 GeV: +9.18/-3.98) -> symmetrized
    sys_sym = (sysp - sysm) / 2.
    ### remove the luminosity part (it is carried by normErr)
    assert sys_sym > lumUncertainty * xSec
    sys_noLum = np.sqrt(sys_sym**2 - (lumUncertainty * xSec)**2)

    #### arTeMiDe computes the average over bin, this factor compensates this
    atmdeFactor = (Q_max - Q_min) * (y_max - y_min) * (qT_max - qT_min)

    ds.add_point(dict(
        id=f"A13_W-.{i}", ps_def=ps_def, h_1=h_1, h_2=h_2, proc_id=proc_id,
        s=s, Q_min=Q_min, Q_max=Q_max, Q_avg=M_W, y_min=y_min, y_max=y_max,
        qT_min=qT_min, qT_max=qT_max,
        ### data per GeV -> divide by qT bin; full y range -> no factor 2
        thFactor=atmdeFactor / (qT_max - qT_min),
        includeCuts=includeCuts,
        cutParams_0=cutParams[0], cutParams_1=cutParams[1],
        cutParams_2=cutParams[2], cutParams_3=cutParams[3],
        xSec=xSec,
        uncorrErr_0=(statp - statm) / 2.,
        uncorrErr_1=sys_noLum,
    ))

ds.save_csv(path_to_save + ds.name + ".csv")
