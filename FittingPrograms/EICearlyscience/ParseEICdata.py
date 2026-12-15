"""
Parsing of EIC early-science SIDIS single-spin-asymmetry (A_UT-Sivers)
pseudo-data, ep and e-3He collider configurations, pi+/pi-/K+/K- final
states.

Source: FittingPrograms/EICearlyscience/aut9gev/aut_*.txt
        (16-field lines: "q2 <v> x <v> z <v> pt <v> Col <v v v> Siv <v v v>",
        bin-average kinematics per point)
Output: FittingPrograms/EICearlyscience/Data2/*.csv

NOTE: only the "Siv" triplet is used (per user instruction) -- "Col" is a
different asymmetry not needed here. Siv's 3 numbers are [value, stat.unc.,
sys.unc.-as-fraction-of-value]; sysErr = |value * fraction| (per user
instruction, applied literally, no extra /100).

NOTE: bin edges. The raw tables give only bin-AVERAGE (Q2,x,z,pT) per point,
not edges. binning_SIDIS.pdf's three candidate schemes (Original/
Intermediate/R-based) turned out not to be the one actually used; the
correct edges are the ones in binning.png (a table from the pseudodata
author's own presentation). Every one of the 25701 raw points across all 12
files was checked to fall inside exactly one bin of this scheme (script
verified, no ambiguous/out-of-range points) -- confirmed by the user as the
right source.

NOTE: s (collider CM energy^2). Per user instruction: massless approx,
s = 4*E_e*E_h, with E_h the quoted per-nucleon hadron-beam energy (the
"9x130"/"9x166"/"9x275" naming) used identically for the ep and e-3He
configurations (3He treated as a neutron target, see below).

NOTE: target. ep files -> proton target, h_1=1. e-3He files -> per user
instruction, 3He is treated as an (isoscalar) neutron target, h_1=11 (the
standing artemide isospin-transform neutron code, same as JLab.py/
hermes3D.sivers "neutron target" cases). M_target uses the nucleon mass
0.938 in both cases (negligible p/n mass difference, matches established
convention).

NOTE: process code. Same standing Sivers-asymmetry pattern as every other
SIDIS-Sivers case in DataLib (confirmed by the user): primary
proc_id=12001, weight proc_id_weight=2001, thFactor=1 -- artemide builds the
weighted A_UT-Sivers asymmetry internally from the two process codes.
h_2 = pi+/pi-/K+/K- = 1/-1/2/-2 (standard convention, same as hermes3D.py).

NOTE: no cuts, no normErr (confirmed by the user) -- includeCuts=False,
normErr=[]; the EIC acceptance is already fully reflected in which points
exist in the tables, and per-point stat+sys already captures the pseudodata
uncertainty.

Datasets, 12 total = 3 beam configs x 4 hadrons:
    9x130_ep_km,    9x130_ep_kp,    9x130_ep_pim,    9x130_ep_pip
    9x166_eHe3_km,  9x166_eHe3_kp,  9x166_eHe3_pim,  9x166_eHe3_pip
    9x275_ep_km,    9x275_ep_kp,    9x275_ep_pim,    9x275_ep_pip
"""

import sys
sys.path.append("/data/arTeMiDe_Repository/Cerynia")

from Cerynia import DataSet

path_to_data = "/data/arTeMiDe_Repository/Cerynia/FittingPrograms/EICearlyscience/aut9gev/"
path_to_save = "/data/arTeMiDe_Repository/Cerynia/FittingPrograms/EICearlyscience/Data2/"

M_nucleon = 0.938
m_pion = 0.139
m_kaon = 0.494

### 4-dimensional binning (Q2,x,z,pT) actually used for the A_UT-Sivers
### pseudodata, taken from the author's own table (binning.png), NOT the
### candidate schemes discussed in binning_SIDIS.pdf
Q2_edges = [1.0, 3.162, 10.0, 31.62, 100.0, 316.2, 1000.0, 3162.0, 10000.0]
x_edges = [1.0e-4, 2.154e-4, 4.641e-4, 1.0e-3, 2.154e-3, 4.641e-3,
           1.0e-2, 2.154e-2, 4.641e-2, 1.0e-1, 2.154e-1, 4.641e-1, 1.0]
z_edges = [0.0, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]
pT_edges = [0.0, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.9, 1.2, 1.5, 1.8, 2.4, 4.0]

includeCuts = False

### primary process (A_UT-Sivers weighted moment) + weight process (unpolarized
### denominator), standing SIDIS-Sivers convention
ps_def, proc_id = 1, 12001
proc_id_weight = 2001


def _find_bin(val, edges):
    """Locate the (lo, hi) bin edges containing val; raises if none matches."""
    for lo, hi in zip(edges[:-1], edges[1:]):
        if lo <= val <= hi:
            return lo, hi
    raise ValueError(f"value {val} not inside any bin of {edges}")


def _read_aut_table(path):
    """
    Read one "aut_*.txt" table: lines of
    "q2 <v> x <v> z <v> pt <v> Col <v v v> Siv <v v v>".
    Returns a list of (Q2, x, z, pT, xSec, stat, sysFrac) tuples, using only
    the "Siv" triplet.
    """
    rows = []
    with open(path) as f:
        for line in f:
            parts = line.split()
            if not parts:
                continue
            siv = parts.index("Siv")
            q2, x, z, pt = float(parts[1]), float(parts[3]), float(parts[5]), float(parts[7])
            xSec, stat, sysFrac = (float(parts[siv + 1]), float(parts[siv + 2]), float(parts[siv + 3]))
            rows.append((q2, x, z, pt, xSec, stat, sysFrac))
    return rows


def _add_aut_points(ds, rows, s, h_1, h_2, M_product):
    for i, (q2, x, z, pt, xSec, stat, sysFrac) in enumerate(rows):
        Q_min, Q_max = _find_bin(q2, Q2_edges)
        x_min, x_max = _find_bin(x, x_edges)
        z_min, z_max = _find_bin(z, z_edges)
        pT_min, pT_max = _find_bin(pt, pT_edges)
        ds.add_point(dict(
            id=f"{ds.name}.{i}", ps_def=ps_def, h_1=h_1, h_2=h_2, proc_id=proc_id,
            ps_def_weight=ps_def, h_1_weight=h_1, h_2_weight=h_2, proc_id_weight=proc_id_weight,
            s=s,
            ### Q2 bin -> Q bin
            Q_min=Q_min**0.5, Q_max=Q_max**0.5, Q_avg=q2**0.5,
            x_min=x_min, x_max=x_max, x_avg=x,
            z_min=z_min, z_max=z_max, z_avg=z,
            pT_min=pT_min, pT_max=pT_max, pT_avg=pt,
            M_target=M_nucleon, M_product=M_product,
            includeCuts=includeCuts,
            thFactor=1.,
            xSec=xSec,
            uncorrErr_0=stat,
            uncorrErr_1=abs(xSec * sysFrac),
        ))


#%% ============================= 9x130, ep =============================
### 9 GeV electron x 130 GeV proton, s = 4*E_e*E_p (massless approx, per user)
s_9x130 = 4 * 9 * 130

rows = _read_aut_table(path_to_data + "aut_9x130_km_mergez1pt2_lumi0.50.txt")
ds = DataSet.empty("SIDIS", name="9x130_ep_km",
                    comment="EIC early-science pseudodata, A_UT-Sivers, ep, 9x130 GeV, K-",
                    reference="EIC-earlyscience-pseudodata", normErr=[], isNormalized=False)
_add_aut_points(ds, rows, s_9x130, h_1=1, h_2=-2, M_product=m_kaon)
ds.save_csv(path_to_save + ds.name + ".csv")

rows = _read_aut_table(path_to_data + "aut_9x130_kp_mergez1pt2_lumi0.50.txt")
ds = DataSet.empty("SIDIS", name="9x130_ep_kp",
                    comment="EIC early-science pseudodata, A_UT-Sivers, ep, 9x130 GeV, K+",
                    reference="EIC-earlyscience-pseudodata", normErr=[], isNormalized=False)
_add_aut_points(ds, rows, s_9x130, h_1=1, h_2=2, M_product=m_kaon)
ds.save_csv(path_to_save + ds.name + ".csv")

rows = _read_aut_table(path_to_data + "aut_9x130_pim_mergez1pt2_lumi0.50.txt")
ds = DataSet.empty("SIDIS", name="9x130_ep_pim",
                    comment="EIC early-science pseudodata, A_UT-Sivers, ep, 9x130 GeV, pi-",
                    reference="EIC-earlyscience-pseudodata", normErr=[], isNormalized=False)
_add_aut_points(ds, rows, s_9x130, h_1=1, h_2=-1, M_product=m_pion)
ds.save_csv(path_to_save + ds.name + ".csv")

rows = _read_aut_table(path_to_data + "aut_9x130_pip_mergez1pt2_lumi0.50.txt")
ds = DataSet.empty("SIDIS", name="9x130_ep_pip",
                    comment="EIC early-science pseudodata, A_UT-Sivers, ep, 9x130 GeV, pi+",
                    reference="EIC-earlyscience-pseudodata", normErr=[], isNormalized=False)
_add_aut_points(ds, rows, s_9x130, h_1=1, h_2=1, M_product=m_pion)
ds.save_csv(path_to_save + ds.name + ".csv")


#%% ========================== 9x166, e-3He =============================
### 9 GeV electron x 166 GeV/nucleon 3He beam, treated as a neutron target
### (h_1=11), s = 4*E_e*E_h (per-nucleon, massless approx, per user)
s_9x166 = 4 * 9 * 166

rows = _read_aut_table(path_to_data + "aut_9x166_eHe3_km_mergez1pt2_lumi0.75_tag.txt")
ds = DataSet.empty("SIDIS", name="9x166_eHe3_km",
                    comment="EIC early-science pseudodata, A_UT-Sivers, e-3He (neutron target), 9x166 GeV, K-",
                    reference="EIC-earlyscience-pseudodata", normErr=[], isNormalized=False)
_add_aut_points(ds, rows, s_9x166, h_1=11, h_2=-2, M_product=m_kaon)
ds.save_csv(path_to_save + ds.name + ".csv")

rows = _read_aut_table(path_to_data + "aut_9x166_eHe3_kp_mergez1pt2_lumi0.75_tag.txt")
ds = DataSet.empty("SIDIS", name="9x166_eHe3_kp",
                    comment="EIC early-science pseudodata, A_UT-Sivers, e-3He (neutron target), 9x166 GeV, K+",
                    reference="EIC-earlyscience-pseudodata", normErr=[], isNormalized=False)
_add_aut_points(ds, rows, s_9x166, h_1=11, h_2=2, M_product=m_kaon)
ds.save_csv(path_to_save + ds.name + ".csv")

rows = _read_aut_table(path_to_data + "aut_9x166_eHe3_pim_mergez1pt2_lumi0.75_tag.txt")
ds = DataSet.empty("SIDIS", name="9x166_eHe3_pim",
                    comment="EIC early-science pseudodata, A_UT-Sivers, e-3He (neutron target), 9x166 GeV, pi-",
                    reference="EIC-earlyscience-pseudodata", normErr=[], isNormalized=False)
_add_aut_points(ds, rows, s_9x166, h_1=11, h_2=-1, M_product=m_pion)
ds.save_csv(path_to_save + ds.name + ".csv")

rows = _read_aut_table(path_to_data + "aut_9x166_eHe3_pip_mergez1pt2_lumi0.75_tag.txt")
ds = DataSet.empty("SIDIS", name="9x166_eHe3_pip",
                    comment="EIC early-science pseudodata, A_UT-Sivers, e-3He (neutron target), 9x166 GeV, pi+",
                    reference="EIC-earlyscience-pseudodata", normErr=[], isNormalized=False)
_add_aut_points(ds, rows, s_9x166, h_1=11, h_2=1, M_product=m_pion)
ds.save_csv(path_to_save + ds.name + ".csv")


#%% ============================= 9x275, ep =============================
### 9 GeV electron x 275 GeV proton, s = 4*E_e*E_p (massless approx, per user)
s_9x275 = 4 * 9 * 275

rows = _read_aut_table(path_to_data + "aut_9x275_km_mergez1pt2_lumi1.25.txt")
ds = DataSet.empty("SIDIS", name="9x275_ep_km",
                    comment="EIC early-science pseudodata, A_UT-Sivers, ep, 9x275 GeV, K-",
                    reference="EIC-earlyscience-pseudodata", normErr=[], isNormalized=False)
_add_aut_points(ds, rows, s_9x275, h_1=1, h_2=-2, M_product=m_kaon)
ds.save_csv(path_to_save + ds.name + ".csv")

rows = _read_aut_table(path_to_data + "aut_9x275_kp_mergez1pt2_lumi1.25.txt")
ds = DataSet.empty("SIDIS", name="9x275_ep_kp",
                    comment="EIC early-science pseudodata, A_UT-Sivers, ep, 9x275 GeV, K+",
                    reference="EIC-earlyscience-pseudodata", normErr=[], isNormalized=False)
_add_aut_points(ds, rows, s_9x275, h_1=1, h_2=2, M_product=m_kaon)
ds.save_csv(path_to_save + ds.name + ".csv")

rows = _read_aut_table(path_to_data + "aut_9x275_pim_mergez1pt2_lumi1.25.txt")
ds = DataSet.empty("SIDIS", name="9x275_ep_pim",
                    comment="EIC early-science pseudodata, A_UT-Sivers, ep, 9x275 GeV, pi-",
                    reference="EIC-earlyscience-pseudodata", normErr=[], isNormalized=False)
_add_aut_points(ds, rows, s_9x275, h_1=1, h_2=-1, M_product=m_pion)
ds.save_csv(path_to_save + ds.name + ".csv")

rows = _read_aut_table(path_to_data + "aut_9x275_pip_mergez1pt2_lumi1.25.txt")
ds = DataSet.empty("SIDIS", name="9x275_ep_pip",
                    comment="EIC early-science pseudodata, A_UT-Sivers, ep, 9x275 GeV, pi+",
                    reference="EIC-earlyscience-pseudodata", normErr=[], isNormalized=False)
_add_aut_points(ds, rows, s_9x275, h_1=1, h_2=1, M_product=m_pion)
ds.save_csv(path_to_save + ds.name + ".csv")
