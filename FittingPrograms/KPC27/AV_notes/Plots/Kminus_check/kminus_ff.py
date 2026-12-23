#!/usr/bin/env python3
# Where does the negative K- prediction at large z come from? (t97 point, KPC INI, no fit)
# FF order: (bbar,cbar,sbar,ubar,dbar,g,d,u,s,c,b) -> index 3 = ubar, 2 = sbar, 7 = u, 8 = s, 1? no: 6 = d
import sys, numpy
sys.path.append("/data/arTeMiDe_Repository/Cerynia/")
sys.path.append("/data/arTeMiDe_Repository/artemide/harpy/")
import harpy
KPC = "/data/arTeMiDe_Repository/Cerynia/FittingPrograms/KPC27"
harpy.initialize(KPC + "/INI/ART25_SIDIS_KPC.atmde")
harpy.setNPparameters_TMDR([1.2, 0.0774868, 0.0282233, 0.236881])
harpy.setNPparameters_uTMDPDF([0.655258, 0.330587, 0.614791, 5.53932, 44.5678, 0.83603, 0.0383789, 7.37422, 0.0, 1.0, 0.0, 0.04])
harpy.setNPparameters_uTMDFF([0.0, 0.155832, 0, 0, 0, 0.0, 0.182986, 0, 0, 0, 0, 0])
IDX = dict(sbar=2, ubar=3, dbar=4, g=5, d=6, u=7, s=8)
Z = [0.22, 0.30, 0.40, 0.50, 0.55, 0.60, 0.65, 0.70, 0.75]

print("\n=== 1) collinear FF z*D(z,mu) used by uTMDFF, hadron 2 (K+) and 1 (pi+)")
for h, lab in [(2, "K+"), (1, "pi+")]:
    for mu in [1.0, 2.0, 3.0]:
        print(f"-- {lab}  mu = {mu}")
        print("   z     " + "  ".join(f"{k:>10s}" for k in IDX))
        for z in Z:
            f = harpy.get_uFF(z, mu, h)
            print(f"   {z:4.2f}  " + "  ".join(f"{f[i]:10.3e}" for i in IDX.values()))

print("\n=== 2) optimal TMDFF in b-space, K+ (ubar = u->K-, sbar = s->K-, u = favoured)")
B = [0.01, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0]
for z in [0.30, 0.55, 0.65, 0.70]:
    print(f"-- z = {z}")
    print("   b      " + "  ".join(f"{k:>10s}" for k in ["ubar", "sbar", "u", "dbar"]))
    for b in B:
        f = harpy.get_uTMDFF(z, b, 2)
        print(f"   {b:5.2f}  " + "  ".join(f"{f[IDX[k]]:10.3e}" for k in ["ubar", "sbar", "u", "dbar"]))

print("\n=== 3) optimal TMDFF in kT-space, K+")
KT = [0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 1.0, 1.5, 2.0]
for z in [0.30, 0.55, 0.65, 0.70]:
    print(f"-- z = {z}")
    print("   kT     " + "  ".join(f"{k:>10s}" for k in ["ubar", "sbar", "u", "dbar"]))
    for kT in KT:
        f = harpy.get_uTMDFF_kT(z, kT, 2)
        print(f"   {kT:5.2f}  " + "  ".join(f"{f[IDX[k]]:10.3e}" for k in ["ubar", "sbar", "u", "dbar"]))
