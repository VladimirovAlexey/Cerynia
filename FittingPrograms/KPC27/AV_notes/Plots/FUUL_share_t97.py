#!/usr/bin/env python3
# eps*F_UU,L / F_UU,T per point for HERMES vmsub at the t97 point (FF-M0, KPC), no fit.
# ratio = xsec(2041)/xsec(2001) - 1 (thFactor and normalization identical, they cancel).
import os, sys, numpy, pandas
KPC = "/data/arTeMiDe_Repository/Cerynia/FittingPrograms/KPC27"
ROOT = "/data/arTeMiDe_Repository/Cerynia/"
sys.path.append(ROOT)
sys.path.append("/data/arTeMiDe_Repository/artemide/harpy/")
import Cerynia, harpy

harpy.initialize(KPC + "/INI/ART25_SIDIS_KPC.atmde")
### t97 point (PDF/CS at t89, FF-M0 with lambda_a=0)
TMDR = [1.2, 0.0774868, 0.0282233, 0.236881]
PDF = [0.655258, 0.330587, 0.614791, 5.53932, 44.5678, 0.83603, 0.0383789, 7.37422, 0.0, 1.0, 0.0, 0.04]
FF = [0.0, 0.155832, 0, 0, 0, 0.0, 0.182986, 0, 0, 0, 0, 0]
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
sT = data.cut(cutFuncSIDIS); sT.prepare()
sL = data.cut(cutFuncSIDIS).cut(makeFUUL); sL.prepare()

xT = Cerynia.harpyInterface.xsec(sT)
xL = Cerynia.harpyInterface.xsec(sL)
cT, _ = sT.chi2(xT); cL, _ = sL.chi2(xL)
print(f"CHECK chi2 2001 = {cT:.2f} (t97: 691.51)   chi2 2041 = {cL:.2f} (t97 F_UU,L table: 602.5)")

df = sT.df.copy().reset_index(drop=True)
df["set"] = [n for s in sT for n in [s.name] * s.numberOfPoints]
df["th2001"] = xT; df["th2041"] = xL
df["ratio"] = xL / xT - 1.
g2 = (2.0 * df["M_target"] * df["x_avg"] / df["Q_avg"])**2
r2 = (df["M_product"] / df["z_avg"] / df["Q_avg"])**2
df["qT_over_Q"] = df["pT_avg"] / df["z_avg"] * numpy.sqrt((1 + g2) / (1 - g2 * r2)) / df["Q_avg"]
out = "/tmp/claude-1000/s/560829252034/scratchpad/fuul_ratio_t97.csv"
df[["set", "id", "x_avg", "z_avg", "Q_avg", "pT_avg", "qT_over_Q", "x_min", "z_min", "pT_min",
    "th2001", "th2041", "ratio", "xSec"]].to_csv(out, index=False)
print("written", out, len(df), "points")
