#!/usr/bin/env python3
# Per-point residuals for HERMES vmsub at the t101 point (KPC, F_UU,L 2041, masses T,T), no fit.
# t101 point written in FF-M1 form (artemide build 16:30 = FF-M1; identical to FF-M0 at this point,
# t102 wiring check call 1 = 492.29).
# pull = (data - theory - shift)/sigma_uncorr, shift = nuisance-parameter systematic shift (Cerynia).
import os, sys, numpy, pandas
KPC = "/data/arTeMiDe_Repository/Cerynia/FittingPrograms/KPC27"
ROOT = "/data/arTeMiDe_Repository/Cerynia/"
sys.path.append(ROOT)
sys.path.append("/data/arTeMiDe_Repository/artemide/harpy/")
import Cerynia, harpy

harpy.initialize(KPC + "/INI/ART25_SIDIS_KPC.atmde")
### t101 point (PDF/CS at t89; FF-M1 form of FF-M0 pi lambda_a=0, lambda_b=0.1998; K lambda_a=0.0906, lambda_b=0.1999)
TMDR = [1.2, 0.0774868, 0.0282233, 0.236881]
PDF = [0.655258, 0.330587, 0.614791, 5.53932, 44.5678, 0.83603, 0.0383789, 7.37422, 0.0, 1.0, 0.0, 0.04]
FF = [0.1998, 0.1998, 0.1998, 0, 0.0, 0.1999, 0.1999, 0.1999, 0, 0.0906, 0, 0]
harpy.setNPparameters_TMDR(TMDR); harpy.setNPparameters_uTMDPDF(PDF); harpy.setNPparameters_uTMDFF(FF)

### cut: copied verbatim from DY+SIDIS_fit.py (cutFuncSIDIS) and makeFUUL
def cutFuncSIDIS(p):
    if p["z_avg"]>0.8:
        return False , p
    if p["z_avg"]<0.2:
        return False , p
    if p["xSec"]<0.00000001:
        return False , p
    gamma2=(2.0*p["M_target"]*p["x_avg"]/p["Q_avg"])**2
    rho2=(p["M_product"]/p["z_avg"]/(p["Q_avg"]))**2
    qT=p["pT_avg"]/p["z_avg"]*numpy.sqrt((1+gamma2)/(1-gamma2*rho2))
    delta=qT/(p["Q_avg"])
    gamma2WORST=(2.0*p["M_target"]*p["x_max"]/p["Q_avg"])**2
    if gamma2WORST*rho2>1:
        return False , p
    qTWORST=p["pT_max"]/p["z_min"]*numpy.sqrt((1+gamma2WORST)/(1-gamma2WORST*rho2))
    if qTWORST>p["Q_avg"]/2:
        return False , p
    if p["Q_avg"]<2 :
        return False , p
    return delta<0.25 , p

def makeFUUL(p):
    p["proc_id"]=p["proc_id"]+40
    return True, p

names = ['hermes3D.p.pi+', 'hermes3D.p.pi-', 'hermes3D.p.k+', 'hermes3D.p.k-',
         'hermes3D.d.pi+', 'hermes3D.d.pi-', 'hermes3D.d.k+', 'hermes3D.d.k-']
data = Cerynia.DataMultiSet([Cerynia.DataSet.from_csv(ROOT + "DataLib/unpolSIDIS/" + n + ".csv") for n in names])
sL = data.cut(cutFuncSIDIS).cut(makeFUUL); sL.prepare()

th = Cerynia.harpyInterface.xsec(sL)
c, clist = sL.chi2(th)
print(f"CHECK chi2 2041 = {c:.2f} (t101: 492.29)")
print("per set chi2/N:", [round(v/24, 3) for v in clist])

shifts = sL.systematic_shift(th)
rows = []
k = 0
for s, sh in zip(sL, shifts):
    n = s.numberOfPoints
    d = s.df.copy().reset_index(drop=True)
    d["set"] = s.name
    d["theory"] = th[k:k+n]
    d["shift"] = sh
    d["sigma_unc"] = numpy.sqrt(s._variances)
    k += n
    rows.append(d)
df = pandas.concat(rows, ignore_index=True)
df["pull"] = (df["xSec"] - df["theory"] - df["shift"]) / df["sigma_unc"]
df["pull_noshift"] = (df["xSec"] - df["theory"]) / df["sigma_unc"]
df["ratio"] = (df["xSec"] - df["shift"]) / df["theory"]
df["ratio_err"] = df["sigma_unc"] / df["theory"]
g2 = (2.0 * df["M_target"] * df["x_avg"] / df["Q_avg"])**2
r2 = (df["M_product"] / df["z_avg"] / df["Q_avg"])**2
df["qT_over_Q"] = df["pT_avg"] / df["z_avg"] * numpy.sqrt((1 + g2) / (1 - g2 * r2)) / df["Q_avg"]
cols = ["set", "id", "x_avg", "z_avg", "Q_avg", "pT_avg", "qT_over_Q", "x_min", "x_max", "z_min", "z_max",
        "pT_min", "pT_max", "xSec", "theory", "shift", "sigma_unc", "pull", "pull_noshift", "ratio", "ratio_err"]
df[cols].to_csv("residuals_t101.csv", index=False)
print("written residuals_t101.csv", len(df), "points; sum pull^2 =", round(float((df.pull**2).sum()), 2))
