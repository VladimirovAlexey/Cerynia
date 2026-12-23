import sys
sys.path.append("/data/arTeMiDe_Repository/artemide/harpy/")
import harpy
harpy.initialize("/data/arTeMiDe_Repository/Cerynia/FittingPrograms/KPC27/INI/ART25_SIDIS_KPC.atmde")
IDX=dict(sbar=2, ubar=3, dbar=4, g=5, u=7)
for mu in [5.0, 6.0, 8.0]:
    print(f"-- K+ collinear z*D at mu={mu}")
    for z in [0.5,0.6,0.7,0.8,0.85,0.9,0.95]:
        f=harpy.get_uFF(z,mu,2); print(f"   {z:4.2f} "+"  ".join(f"{k}={f[i]:10.3e}" for k,i in IDX.items()))
