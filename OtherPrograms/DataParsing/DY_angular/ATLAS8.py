"""
Parsing of ATLAS 8 TeV Z-boson angular coefficients A0-A7 (Collins-Soper frame),
3 rapidity bins, near the Z peak.

Source: /data/arTeMiDe_Repository/data/ATLAS/Zangular_1606_00689/Table*.csv
        (HEPData record for arXiv:1606.00689; since 21.12.2026 the main sets
        use the "unregularised" tables, the "regularised" ones go to *_reg,
        see the note "Regularised vs unregularised" below)
Output: /data/arTeMiDe_Repository/Cerynia/DataLib/DY_angular/*.csv

Ported from the "A8_A*" blocks of the old
DataProcessor/OtherPrograms/DataParsing/ReadDYdataFiles(angular).py --
definitions (process code, s, Q-range, y-ranges, thFactor, cuts, error split)
are kept identical to the old parsing.

NOTE: proc_id numbering (20-27 for A0-A7) confirmed correct by the user --
matches modern artemide's TMDX_DY process-code convention.

NOTE: the old library's "A8_Auu_*" datasets are NOT ported. They read the
exact same raw tables (and the exact same numeric column) as the A4 datasets
(Table36/56/75) -- i.e. they were byte-for-byte duplicates of A4 mislabeled
as the Auu/normalization observable, not real cross-section data. In the old
scheme these were used to build a weighting cross-section for the angular
coefficients; per user instruction, this is no longer ported as a separate
dataset. Instead, every point here carries the new weight-process columns
(ps_def_weight, h_1_weight, h_2_weight, proc_id_weight) = (1,1,1,3), telling
artemide which process to use as the normalization/weighting cross section
when computing the theoretical prediction for each ratio observable.

NOTE: thFactor=1 (ported verbatim, not given the usual atmdeFactor bin-width
correction) -- these are dimensionless ratio observables, and the weight-
process columns above let artemide bin-average numerator and denominator
consistently, so no extra Jacobian is applied here.

NOTE: Regularised vs unregularised (decision of AV, 21.12.2026).
HEPData gives every A_i in two versions, each with its own covariance table:
  * "unregularised" (Tables 22-29, 42-49, 61-64, 71-72): the plain unfolded
    result. Columns: stat, sys. Bin-to-bin correlations are moderate and
    negative (A4, 0<|y|<1: about -0.3 to -0.4 between neighbours, Table 30).
  * "regularised" (Tables 32-39, 52-59, 66-69, 74-75): smoothed in pT by the
    regularisation. Columns: stat, sys, reg_bias. Errors about 2x smaller,
    but neighbouring bins are strongly correlated (A4, 0<|y|<1: +0.5 to
    +0.86, Table 40).
Cerynia uses these errors as uncorrelated. For the regularised version this
overweights the points (the same smoothed information is counted several
times) and was the likely reason for the high chi2 of A8-A4 in the KPC27 fit.
Using the full covariance instead is not clean either: the qT cut of the fit
drops bins and breaks the correlation structure with them. So the smaller the
neglected correlation, the better, hence:
  * A8-Ai-<ybin>      = unregularised (main sets, used in fits)
                        uncorrErr_0 = stat, uncorrErr_1 = sys
  * A8-Ai-<ybin>_reg  = regularised (kept for comparison/plots only)
                        uncorrErr_0 = stat, uncorrErr_1 = sys, uncorrErr_2 = reg_bias
Before 21.12.2026 the main sets (names without _reg) were the regularised
tables, as in the old parsing.

Datasets (arXiv:1606.00689), 22 total (A1 and A6 are missing at 2<|y|<3.5,
not measured in the source):
    A8-A0-00y10, A8-A0-10y20, A8-A0-20y35
    A8-A1-00y10, A8-A1-10y20
    A8-A2-00y10, A8-A2-10y20, A8-A2-20y35
    A8-A3-00y10, A8-A3-10y20, A8-A3-20y35
    A8-A4-00y10, A8-A4-10y20, A8-A4-20y35
    A8-A5-00y10, A8-A5-10y20, A8-A5-20y35
    A8-A6-00y10, A8-A6-10y20
    A8-A7-00y10, A8-A7-10y20, A8-A7-20y35
and the same 22 names with the suffix _reg (regularised tables).
"""

import sys
sys.path.append("/data/arTeMiDe_Repository/Cerynia")

from Cerynia import DataSet

path_to_data = "/data/arTeMiDe_Repository/data/ATLAS/Zangular_1606_00689/"
path_to_save = "/data/arTeMiDe_Repository/Cerynia/DataLib/DY_angular/"

M_Z = 91.1876  # forces <Q> = Z-boson mass, matching old parsing's explicit p["<Q>"]=M_Z

### 8 TeV, near the Z peak (as in old parsing)
s = 8000.**2
Q_min, Q_max = 80., 100.
### ATLAS 8 lepton fiducial cuts, unused since includeCuts=False (as in old parsing)
includeCuts = False
cutParams = [20., 20., 2., 4.5]
### weighting process: plain unpolarized DY cross section (ps_def,h_1,h_2,proc_id),
### used by artemide to build the normalization for these ratio observables
ps_def_weight, h_1_weight, h_2_weight, proc_id_weight = 1, 1, 1, 3
ps_def, h_1, h_2 = 1, 1, 1


def _read_atlas_angular_table(path):
    """
    Read a HEPData A_i-vs-pT table. Columns: PT_avg, PT_low, PT_high, A_i,
    stat+, stat-, sys+, sys-, and (regularised tables only) reg_bias+, reg_bias-.
    """
    with open(path) as f:
        lines = [line.rstrip("\n") for line in f]
    rows = []
    for line in lines:
        if not line or line[0] in ("#", "P"):
            continue
        rows.append([float(v) for v in line.split(",")])
    return rows


def _add_atlas_angular_points(ds, rows, y_min, y_max, proc_id):
    for i, row in enumerate(rows):
        qT_min, qT_max = row[1], row[2]
        xSec = row[3]

        ### symmetric errors from the (+,-) pairs after A_i:
        ### unregularised -> stat, sys; regularised -> stat, sys, reg_bias
        errors = {f"uncorrErr_{k}": (row[4+2*k] - row[5+2*k]) / 2.
                  for k in range((len(row) - 4) // 2)}

        ds.add_point(dict(
            id=f"{ds.name}.{i}", ps_def=ps_def, h_1=h_1, h_2=h_2, proc_id=proc_id,
            ps_def_weight=ps_def_weight, h_1_weight=h_1_weight,
            h_2_weight=h_2_weight, proc_id_weight=proc_id_weight,
            s=s, Q_min=Q_min, Q_max=Q_max, Q_avg=M_Z, y_min=y_min, y_max=y_max,
            qT_min=qT_min, qT_max=qT_max,
            thFactor=1.,
            includeCuts=includeCuts,
            cutParams_0=cutParams[0], cutParams_1=cutParams[1],
            cutParams_2=cutParams[2], cutParams_3=cutParams[3],
            xSec=xSec,
            **errors,
        ))


def _make_both(name, comment, table_unreg, table_reg, y_min, y_max, proc_id):
    """
    Write <name> from the unregularised table and <name>_reg from the
    regularised one (see the note "Regularised vs unregularised").
    """
    for table, suffix, version in ((table_unreg, "", "unregularised"),
                                   (table_reg, "_reg", "regularised")):
        rows = _read_atlas_angular_table(path_to_data + table)
        ds = DataSet.empty("DY", name=name + suffix, comment=comment + " (" + version + ")",
                           reference="1606.00689", normErr=[], isNormalized=False)
        _add_atlas_angular_points(ds, rows, y_min, y_max, proc_id=proc_id)
        ds.save_csv(path_to_save + ds.name + ".csv")


#%% -- A0, 0<|y|<1
_make_both("A8-A0-00y10", "ATLAS 8TeV angular coefficient A0, 0<|y|<1",
           table_unreg="Table22.csv", table_reg="Table32.csv",
           y_min=0., y_max=1., proc_id=20)

#%% -- A0, 1<|y|<2
_make_both("A8-A0-10y20", "ATLAS 8TeV angular coefficient A0, 1<|y|<2",
           table_unreg="Table42.csv", table_reg="Table52.csv",
           y_min=1., y_max=2., proc_id=20)

#%% -- A0, 2<|y|<3.5
_make_both("A8-A0-20y35", "ATLAS 8TeV angular coefficient A0, 2<|y|<3.5",
           table_unreg="Table71.csv", table_reg="Table74.csv",
           y_min=2., y_max=3.5, proc_id=20)

#%% -- A1, 0<|y|<1
_make_both("A8-A1-00y10", "ATLAS 8TeV angular coefficient A1, 0<|y|<1",
           table_unreg="Table23.csv", table_reg="Table33.csv",
           y_min=0., y_max=1., proc_id=21)

#%% -- A1, 1<|y|<2
_make_both("A8-A1-10y20", "ATLAS 8TeV angular coefficient A1, 1<|y|<2",
           table_unreg="Table43.csv", table_reg="Table53.csv",
           y_min=1., y_max=2., proc_id=21)

#################################################################
##### there is no A1 measurement for 2<|y|<3.5

#%% -- A2, 0<|y|<1
_make_both("A8-A2-00y10", "ATLAS 8TeV angular coefficient A2, 0<|y|<1",
           table_unreg="Table24.csv", table_reg="Table34.csv",
           y_min=0., y_max=1., proc_id=22)

#%% -- A2, 1<|y|<2
_make_both("A8-A2-10y20", "ATLAS 8TeV angular coefficient A2, 1<|y|<2",
           table_unreg="Table44.csv", table_reg="Table54.csv",
           y_min=1., y_max=2., proc_id=22)

#%% -- A2, 2<|y|<3.5
_make_both("A8-A2-20y35", "ATLAS 8TeV angular coefficient A2, 2<|y|<3.5",
           table_unreg="Table61.csv", table_reg="Table66.csv",
           y_min=2., y_max=3.5, proc_id=22)

#%% -- A3, 0<|y|<1
_make_both("A8-A3-00y10", "ATLAS 8TeV angular coefficient A3, 0<|y|<1",
           table_unreg="Table25.csv", table_reg="Table35.csv",
           y_min=0., y_max=1., proc_id=23)

#%% -- A3, 1<|y|<2
_make_both("A8-A3-10y20", "ATLAS 8TeV angular coefficient A3, 1<|y|<2",
           table_unreg="Table45.csv", table_reg="Table55.csv",
           y_min=1., y_max=2., proc_id=23)

#%% -- A3, 2<|y|<3.5
_make_both("A8-A3-20y35", "ATLAS 8TeV angular coefficient A3, 2<|y|<3.5",
           table_unreg="Table62.csv", table_reg="Table67.csv",
           y_min=2., y_max=3.5, proc_id=23)

#%% -- A4, 0<|y|<1
_make_both("A8-A4-00y10", "ATLAS 8TeV angular coefficient A4, 0<|y|<1",
           table_unreg="Table26.csv", table_reg="Table36.csv",
           y_min=0., y_max=1., proc_id=24)

#%% -- A4, 1<|y|<2
_make_both("A8-A4-10y20", "ATLAS 8TeV angular coefficient A4, 1<|y|<2",
           table_unreg="Table46.csv", table_reg="Table56.csv",
           y_min=1., y_max=2., proc_id=24)

#%% -- A4, 2<|y|<3.5
_make_both("A8-A4-20y35", "ATLAS 8TeV angular coefficient A4, 2<|y|<3.5",
           table_unreg="Table72.csv", table_reg="Table75.csv",
           y_min=2., y_max=3.5, proc_id=24)

#%% -- A5, 0<|y|<1
_make_both("A8-A5-00y10", "ATLAS 8TeV angular coefficient A5, 0<|y|<1",
           table_unreg="Table27.csv", table_reg="Table37.csv",
           y_min=0., y_max=1., proc_id=25)

#%% -- A5, 1<|y|<2
_make_both("A8-A5-10y20", "ATLAS 8TeV angular coefficient A5, 1<|y|<2",
           table_unreg="Table47.csv", table_reg="Table57.csv",
           y_min=1., y_max=2., proc_id=25)

#%% -- A5, 2<|y|<3.5
_make_both("A8-A5-20y35", "ATLAS 8TeV angular coefficient A5, 2<|y|<3.5",
           table_unreg="Table63.csv", table_reg="Table68.csv",
           y_min=2., y_max=3.5, proc_id=25)

#%% -- A6, 0<|y|<1
_make_both("A8-A6-00y10", "ATLAS 8TeV angular coefficient A6, 0<|y|<1",
           table_unreg="Table28.csv", table_reg="Table38.csv",
           y_min=0., y_max=1., proc_id=26)

#%% -- A6, 1<|y|<2
_make_both("A8-A6-10y20", "ATLAS 8TeV angular coefficient A6, 1<|y|<2",
           table_unreg="Table48.csv", table_reg="Table58.csv",
           y_min=1., y_max=2., proc_id=26)

#################################################################
##### there is no A6 measurement for 2<|y|<3.5

#%% -- A7, 0<|y|<1
_make_both("A8-A7-00y10", "ATLAS 8TeV angular coefficient A7, 0<|y|<1",
           table_unreg="Table29.csv", table_reg="Table39.csv",
           y_min=0., y_max=1., proc_id=27)

#%% -- A7, 1<|y|<2
_make_both("A8-A7-10y20", "ATLAS 8TeV angular coefficient A7, 1<|y|<2",
           table_unreg="Table49.csv", table_reg="Table59.csv",
           y_min=1., y_max=2., proc_id=27)

#%% -- A7, 2<|y|<3.5
_make_both("A8-A7-20y35", "ATLAS 8TeV angular coefficient A7, 2<|y|<3.5",
           table_unreg="Table64.csv", table_reg="Table69.csv",
           y_min=2., y_max=3.5, proc_id=27)
