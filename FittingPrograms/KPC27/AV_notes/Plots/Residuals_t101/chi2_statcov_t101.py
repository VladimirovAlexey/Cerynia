#!/usr/bin/env python3
# chi2 at the t101 point with the HERMES statistical covariance, from the saved theory
# (residuals_t101.csv, written by residuals_t101_eval.py). No harpy call, no fit.
#   V_old = diag(stat^2 + syst^2) + c c^T              (as in DataLib now; c = corrErr_0, DIS norm)
#   V_new = Cov_stat(HERMES, symmetrized) + diag(syst^2) + c c^T
# chi2 = r^T V^-1 r, r = data - theory. Symmetrization: average of (i,j) and (j,i), except
# when they differ in sign or by >10x, then the smaller in modulus (the d.K+ (293,300) defect).
import sys, numpy, pandas
sys.path.append("/data/arTeMiDe_Repository/Cerynia")
import Cerynia

HERMES = "/data/arTeMiDe_Repository/data/HERMES/"
LIB = "/data/arTeMiDe_Repository/Cerynia/DataLib/unpolSIDIS/"
R = pandas.read_csv("residuals_t101.csv")
tg = {"p": "proton", "d": "deuteron"}
hcol = {"pi+": 2, "pi-": 3, "k+": 4, "k-": 5}
hname = {"pi+": "piplus", "pi-": "piminus", "k+": "kplus", "k-": "kminus"}
order = ['hermes3D.p.pi+', 'hermes3D.p.pi-', 'hermes3D.p.k+', 'hermes3D.p.k-',
         'hermes3D.d.pi+', 'hermes3D.d.pi-', 'hermes3D.d.k+', 'hermes3D.d.k-']

def chi2(r, V):
    L = numpy.linalg.cholesky(V)
    y = numpy.linalg.solve(L, r)
    return float(y @ y)

rows = []
for s in order:
    t, h = s.split(".")[1], s.split(".")[2]
    d = HERMES + f"hermes.{tg[t]}.zxpt-3D.vmsub.mults/"
    Lst = numpy.loadtxt(d + f"hermes.{tg[t]}.zxpt-3D.vmsub.mults_{hname[h]}.list", comments="#")
    C = numpy.loadtxt(d + f"hermes.{tg[t]}.zxpt-3D.vmsub.covmat_mults.list", comments="#")
    n = int(C[:, 0].max()) + 1
    M = numpy.zeros((n, n))
    M[C[:, 0].astype(int), C[:, 1].astype(int)] = C[:, hcol[h]]
    A, B = M, M.T
    bad = (numpy.sign(A) != numpy.sign(B)) | (numpy.abs(A) > 10 * numpy.abs(B)) | (numpy.abs(B) > 10 * numpy.abs(A))
    Msym = numpy.where(bad, numpy.where(numpy.abs(A) < numpy.abs(B), A, B), 0.5 * (A + B))

    ds = Cerynia.DataSet.from_csv(LIB + s + ".csv").df.set_index("id")
    g = R[R.set == s].reset_index(drop=True)
    idx = []
    for _, p in g.iterrows():
        k = numpy.where((numpy.abs(Lst[:, 5] - p.x_avg) < 1e-6) & (numpy.abs(Lst[:, 6] - p.z_avg) < 1e-6)
                        & (numpy.abs(Lst[:, 7] - p.pT_avg) < 1e-6))[0]
        assert len(k) == 1, (s, p.id)
        idx.append(int(Lst[k[0], 0]))
    stat = ds.loc[g.id, "uncorrErr_0"].values
    syst = ds.loc[g.id, "uncorrErr_1"].values
    c = ds.loc[g.id, "corrErr_0"].values
    assert numpy.allclose(numpy.sqrt(numpy.diag(Msym)[idx]), stat, rtol=1e-4)
    r = g.xSec.values - g.theory.values
    V_old = numpy.diag(stat**2 + syst**2) + numpy.outer(c, c)
    S = Msym[numpy.ix_(idx, idx)]
    V_new = S + numpy.diag(syst**2) + numpy.outer(c, c)
    ev = numpy.linalg.eigvalsh(S)
    c_old, c_new = chi2(r, V_old), chi2(r, V_new)
    ### same, without the large-z low-x bin (x 0.2-0.35, z > 0.6), to see where the change sits
    keep = ~((g.x_min.values == 0.2) & (g.z_avg.values > 0.6))
    c_old_k = chi2(r[keep], V_old[numpy.ix_(keep, keep)])
    c_new_k = chi2(r[keep], V_new[numpy.ix_(keep, keep)])
    rows.append(dict(set=s, N=len(g), chi2_old=c_old, chi2_new=c_new, delta=c_new - c_old,
                     old_noLZ=c_old_k, new_noLZ=c_new_k, minEigStat=ev.min() / numpy.diag(S).mean()))

T = pandas.DataFrame(rows)
tot = T[["N", "chi2_old", "chi2_new", "delta", "old_noLZ", "new_noLZ"]].sum()
pandas.set_option("display.width", 200)
print(T.round(3).to_string(index=False))
print(f"TOTAL  N={int(tot.N)}  chi2 old {tot.chi2_old:.2f} ({tot.chi2_old/tot.N:.3f})  new {tot.chi2_new:.2f} "
      f"({tot.chi2_new/tot.N:.3f})  delta {tot.delta:+.2f}")
print(f"without the large-z low-x bin (24 pts): old {tot.old_noLZ:.2f}  new {tot.new_noLZ:.2f}  delta {tot.new_noLZ-tot.old_noLZ:+.2f}")
T.to_csv("chi2_statcov_t101.csv", index=False)
