import sys
sys.path.append("/data/arTeMiDe_Repository/artemide/harpy/")
import harpy
ini=sys.argv[1]
harpy.initialize(ini)
harpy.setNPparameters_TMDR([1.2, 0.0774868, 0.0282233, 0.236881])
harpy.setNPparameters_uTMDPDF([0.655258, 0.330587, 0.614791, 5.53932, 44.5678, 0.83603, 0.0383789, 7.37422, 0.0, 1.0, 0.0, 0.04])
harpy.setNPparameters_uTMDFF([0.0, 0.155832, 0, 0, 0, 0.0, 0.182986, 0, 0, 0, 0, 0])
for z in [0.55,0.65]:
    row=[]
    for b in [0.01,0.5,1.0,2.0,3.0]:
        f=harpy.get_uTMDFF(z,b,2); row.append(f"b={b}: ubar {f[3]:+.2e} sbar {f[2]:.2e}")
    print(f"RES z={z} | "+" | ".join(row))
    kt=[harpy.get_uTMDFF_kT(z,k,2) for k in [0.1,0.2,0.3,0.7,1.0]]
    print(f"RESKT z={z} | "+" | ".join(f"kT={k}: ubar {f[3]:+.2e} sbar {f[2]:+.2e}" for k,f in zip([0.1,0.2,0.3,0.7,1.0],kt)))
