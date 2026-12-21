"""
Parsing of ATLAS 13 TeV W+ -> l+ nu and W- -> l- nu angular coefficients
A0-A7 (Collins-Soper frame) in the FULL phase space of the decay leptons
(low pile-up data), as a function of pT(W).

Source: /data/arTeMiDe_Repository/data/ATLAS/HEPData-ins2970689-v1-csv/
        MeasuredangularcoefficientsforW^+.csv   (HEPData Table 2)
        MeasuredangularcoefficientsforW^-.csv
Output: /data/arTeMiDe_Repository/Cerynia/DataLib/DY_angular/A13_Wp-A{0..7}.csv,
        A13_Wm-A{0..7}.csv

Reference: ATLAS, arXiv:2509.13759, EPJC 86 (2026) 483, HEPData ins2970689 (v1).
Written 21.12.2026 (KPC27 project); new parsing, not ported from old scripts.
Sibling of DY_W/ATLAS13_W.py (the pT spectra of the same measurement).

Datasets: 16, one per coefficient and charge, 10 pT bins each (0-600 GeV)
    A13_Wp-A0 ... A13_Wp-A7   (W+)
    A13_Wm-A0 ... A13_Wm-A7   (W-)
All coefficients are parsed (user request, 21.12.2026), also those that are
not used in fits:
    * A1, A3 have linear (qT/Q) power corrections not included in the KPC
      formalism;
    * A5, A6, A7 are zero in TMD factorization for W (r^{WW} = 0, no
      Boer-Mulders contribution; A7 is pure higher twist). artemide has NO
      process for them (codes 45-47 / 55-57 are not implemented and give an
      'undefined process' error stop). Do not include them in a fit.

---------------------------------------------------------------------------
KINEMATICS
    * Full phase space of the decay leptons -> includeCuts = False.
    * Q-range 50-300 GeV, <Q> = M_W = 80. The lower limit is HIGHER than the
      20 GeV of DY_W/ATLAS13_W.py (user decision, 21.12.2026): low Q pushes
      the integration to small x (x ~ Q/sqrt(s) e^{-|y|}), where the TMD
      description is problematic. The cut removes only the far Breit-Wigner
      tail of the W (~1-2% of the cross section below 50 GeV), which mainly
      affects the normalization and largely cancels in the A_i ratio.
    * Rapidity: the CS z-axis is oriented along the longitudinal momentum of
      the W (paper, Sec.3). The coefficients odd in y for p-p (A1, A3, A4,
      ...) are therefore measured as functions of |y|; integrated over the
      full y-range with a fixed z-axis they would vanish. -> 0 < y < y_max
      (same convention as the |y| bins of ATLAS8.py / CMS13.py).
    * y_max = 4.5, not the full range (user decision, 21.12.2026). artemide
      clips y at the kinematic edge |y| = ln(1/tau), tau = sqrt(Q^2+qT^2)/sqrt(s),
      where x2 -> tau^2 (1.5e-5 at Q=50), and the KPC convolution reaches
      xi2 ~ x2*(1-qT/tau)/2: below the 1e-5 edge of the TMD x-grid
      ('Enlarge boundaries' error stop, seen with y up to 10). With
      |y| < 4.5 the smallest xi is ~2.1e-5 (qT=0) and ~1.3e-5 (qT=27, Q=50).
      Above qT ~ 40 GeV it again drops below 1e-5, so the high-pT bins
      (removed by the TMD cut) cannot be computed with the standard grid.
      The cut removes only very forward W (~1% of events); since it acts on
      numerator and denominator alike, the effect on A_i is small compared
      with the data errors.
    * Angles of the FERMION: theta_CS of the negatively charged lepton for
      W-, of the neutrino for W+ (paper, Sec.3). This is the same convention
      as the Z angular data and as the quark-first antisymmetric combinations
      of artemide processes 43/44, 53/54 (checked 21.12.2026).

NORMALIZATION
  Same scheme as CMS13.py / ATLAS8.py:
    * thFactor = 1: A_i is a dimensionless ratio, all bin-size factors cancel.
    * proc_id = 40+i (W+) / 50+i (W-) for A_i, artemide v3.06 numbering
      (tens digit = boson, units digit = coefficient).
    * Weight-process columns (ps_def,h_1,h_2,proc_id) = (1,1,1,4) for W+ and
      (1,1,1,5) for W-: the unpolarized W cross section is the denominator.
    * normErr = [], isNormalized = False: luminosity cancels in a ratio.

UNCERTAINTIES
    * stat (symmetric)           -> uncorrErr_0
    * sys (asymmetric in places) -> uncorrErr_1 = (sys+ - sys-)/2
    HEPData also provides STATISTICAL correlations between all A_i and
    dsigma/dpT bins. In this download "CorrelationTableforW^{+/-}.csv" holds
    only the header (the matrix is an attached file), so they are not used
    (all errors uncorrelated).
"""

import sys
sys.path.append("/data/arTeMiDe_Repository/Cerynia")

from Cerynia import DataSet

path_to_data = "/data/arTeMiDe_Repository/data/ATLAS/HEPData-ins2970689-v1-csv/"
path_to_save = "/data/arTeMiDe_Repository/Cerynia/DataLib/DY_angular/"

M_W = 80.  # <Q> forced to W mass, as for the other W sets


def _read_hepdata_angular_csv(path):
    """
    Read the HEPData CSV with several A_i tables. Each table starts with a
    "#: Ai,,,A<n>" line, then a column-header line, then data rows
    "x, x_low, x_high, A_i, stat+, stat-, sys+, sys-" (signed +/- pairs).
    Returns {n: list of float rows}.
    """
    tables = {}
    current = None
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith("#: Ai,,,A"):
                current = int(line.split(",,,A")[1])
                tables[current] = []
            elif not line or line.startswith("#") or line.startswith("PT(W)"):
                continue
            else:
                tables[current].append([float(v) for v in line.split(",")])
    return tables


### 13 TeV
s = 13000.**2
### No mass window in full phase space. Q_min=50 (not 20 as in DY_W/ATLAS13_W.py)
### to keep away from small x; only the far W Breit-Wigner tail (~1-2%) is lost,
### mostly a normalization effect that cancels in the ratio A_i
Q_min, Q_max = 50., 300.
### |y| integration (CS z-axis along the W direction). y_max=4.5 instead of the
### full range: keeps the KPC convolution above x=1e-5 (TMD grid edge), see docstring
y_min, y_max = 0., 4.5
### Full phase space of the decay leptons -> no fiducial cuts
includeCuts = False
ps_def, h_1, h_2 = 1, 1, 1


def _make_datasets(file_name, charge, tag, proc_base, proc_id_weight):
    """
    One dataset per coefficient A0..A7 for one W charge.
    proc_id = proc_base + i; weight process = (1,1,1,proc_id_weight).
    tag = "p"/"m" for the dataset name (W+/W-).
    """
    tables = _read_hepdata_angular_csv(path_to_data + file_name)
    assert sorted(tables) == list(range(8))

    for i in range(8):
        name = f"A13_W{tag}-A{i}"
        ds = DataSet.empty("DY", name=name,
                           comment=f"ATLAS 13TeV W{charge} angular coefficient A{i}, full lepton phase space, |y|",
                           reference="arXiv:2509.13759", normErr=[], isNormalized=False)

        for n, (x, qT_min, qT_max, xSec, statp, statm, sysp, sysm) in enumerate(tables[i]):
            ds.add_point(dict(
                id=f"{name}.{n}", ps_def=ps_def, h_1=h_1, h_2=h_2, proc_id=proc_base + i,
                ps_def_weight=1, h_1_weight=1, h_2_weight=1, proc_id_weight=proc_id_weight,
                s=s, Q_min=Q_min, Q_max=Q_max, Q_avg=M_W, y_min=y_min, y_max=y_max,
                qT_min=qT_min, qT_max=qT_max,
                ### dimensionless ratio
                thFactor=1.,
                includeCuts=includeCuts,
                xSec=xSec,
                uncorrErr_0=(statp - statm) / 2.,
                uncorrErr_1=(sysp - sysm) / 2.,
            ))

        ds.save_csv(path_to_save + ds.name + ".csv")


#%%
# ============================================================================
# ATLAS 13 TeV, W+ -> l+ nu, angular coefficients -- arXiv:2509.13759
# ============================================================================
### A_i -> proc 40+i; denominator = unpolarized W+ (proc 4)
_make_datasets("MeasuredangularcoefficientsforW^+.csv", "+", "p", proc_base=40, proc_id_weight=4)

#%%
# ============================================================================
# ATLAS 13 TeV, W- -> l- nu, angular coefficients -- arXiv:2509.13759
# ============================================================================
### A_i -> proc 50+i; denominator = unpolarized W- (proc 5)
_make_datasets("MeasuredangularcoefficientsforW^-.csv", "-", "m", proc_base=50, proc_id_weight=5)
