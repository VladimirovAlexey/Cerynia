#!/usr/bin/env python2
# -*- coding: utf-8 -*-
"""
Created on Thu Jan 24 16:40:59 2019

@author: vla18041
"""
#######################################
# importing libraries
#######################################
import os
THIS_DIR= os.path.dirname(__file__)
ROOT_DIR = os.path.realpath(os.path.join(os.path.dirname(__file__), '..', '..'))+"/"

ATMDE_DIR = os.path.realpath(os.path.join(os.path.dirname(__file__), '..', '..','..'))+"/artemide/"
HARPY_DIR = os.path.realpath(os.path.join(os.path.dirname(__file__), '..', '..','..'))+"/artemide/harpy/"

### The log file to track the fit.
### iMinuit copy of DY+SIDIS_fit.py (2026-12-22): its own log, so the DFO-LS log stays clean
logFile=THIS_DIR+"/Logs/DY+SIDIS_calls_iminuit.csv"

import sys
import numpy
sys.path.append(ROOT_DIR)
sys.path.append(HARPY_DIR)

###### RUN_CONFIGURATION to select what is what
#RUN_CONFIGURATION="LP"    ### LP usual
RUN_CONFIGURATION="KPC"

#DATA_CONFIGURATION="DY"
DATA_CONFIGURATION="SIDIS"
#DATA_CONFIGURATION="DY+SIDIS"

#%%
import Cerynia
import harpy


if RUN_CONFIGURATION=="LP" :
    path_to_constants=THIS_DIR+"/INI/ART25_main.atmde"
else:
    path_to_constants=THIS_DIR+"/INI/ART25_SIDIS_KPC.atmde"


harpy.initialize(path_to_constants)

inARRAY_TMDR=[1.2, 0.0776185, 0.0286204, 0.228418]
inARRAY_PDF=[0.658882, 0.342487, 0.615768, 5.48631, 45.3501, 0.861241, 0.0396983, 7.65184, 0.0, 1.0, 0.0, 0.04]
inARRAY_FF=[0.5, 0.0, 0.0, 0.0, 0.5, 0.0, 0.0, 0.0,0.0,0.0,0.0,0.0]


harpy.setNPparameters_TMDR(inARRAY_TMDR)
harpy.setNPparameters_uTMDPDF(inARRAY_PDF)
harpy.setNPparameters_uTMDFF(inARRAY_FF)

#%%
def loadData(listOfNames, dirs):
    dataCollection = []
    for name in listOfNames:
        for d in dirs:
            path = ROOT_DIR + d + name + ".csv"
            if os.path.isfile(path):
                dataCollection.append(Cerynia.DataSet.from_csv(path))
                break
        else:
            raise FileNotFoundError(f"'{name}.csv' not found in any of {dirs}")
    return Cerynia.DataMultiSet(dataCollection)


#%%    
def cutFuncDY(p):
    par=0.5
    
    if(p["xSec"]>0):
        err=Cerynia.Point.uncorrTotal(p)/p["xSec"]
    else:
        err=100.
    delta=p["qT_avg"]/p["Q_avg"]
    
    if(p["id"][0] == "E"):
        delta=p["qT_avg"]/p["Q_max"]
    
    if("1_W" in p["id"]):
        delta=p["qT_min"]/(p["Q_min"]+5.)
    
    
    if(p["id"][0:4] == "E605"):
        if(p["Q_min"]==10.5):#UPSILON resonance-bin
            return False , p
    elif(p["id"][0:4] == "E772"):
        if(p["Q_min"]<10):#these bins seems broken
            return False , p
    elif(p["id"][0:4] == "E615"):
        if(9<p["Q_avg"]<11.2):#UPSILON resonance-bin
            return False , p
    elif(p["id"][0:4] == "E228"):
        if(9<p["Q_avg"]<11):#UPSILON resonance-bin
            return False , p
    else:
        if(9<p["Q_avg"]<11):#UPSILON resonance-bin
            return False , p    
    
    return ((delta<0.25 and p["qT_avg"]<10.) or (delta<0.25 and par/err*delta**2<1)) , p

#%%
### SIDIS cut, from ART25 (FittingPrograms/TEST_SAVE/ART25.py, 2026-07-14).
def cutFuncSIDIS(p):          
    if p["z_avg"]>0.8:
        return False , p
    ## bins with low z drop
    if p["z_avg"]<0.2:
        return False , p
    
    ## empty bins
    if p["xSec"]<0.00000001:
        return False , p
    
    gamma2=(2.0*p["M_target"]*p["x_avg"]/p["Q_avg"])**2
    rho2=(p["M_product"]/p["z_avg"]/(p["Q_avg"]))**2
    qT=p["pT_avg"]/p["z_avg"]*numpy.sqrt((1+gamma2)/(1-gamma2*rho2))
    delta=qT/(p["Q_avg"])
    
    ### compute the largest possible qT (approximate)
    gamma2WORST=(2.0*p["M_target"]*p["x_max"]/p["Q_avg"])**2
    # it is definitely not a TMD point
    if gamma2WORST*rho2>1:
        return False , p
    qTWORST=p["pT_max"]/p["z_min"]*numpy.sqrt((1+gamma2WORST)/(1-gamma2WORST*rho2))

    ## drop if qT>Q/2
    if qTWORST>p["Q_avg"]/2:
        return False , p

    ### drop Q<2
    if p["Q_avg"]<2 :
        return False , p
    
    return delta<0.25 , p

#%%
def makeWeight(p):
    p["ps_def"]=p["ps_def_weight"]
    p["h_1"]=p["h_1_weight"]
    p["h_2"]=p["h_2_weight"]
    p["proc_id"]=p["proc_id_weight"]
    return True, p

### SIDIS with F_UU,L: proc_id 2001 (F_UU,T) -> 2041 (F_UU,T + eps*F_UU,L), artemide KERNELpairs_SIDIS.f90
### (the multiplicity is normalized by the full DIS xSec, which contains F_L)
def makeFUUL(p):
    p["proc_id"]=p["proc_id"]+40
    return True, p

#%%
### Main set to fit
theData=loadData([
                'CDF1', 'CDF2', 'D01', 'D02','D02m',
                'A8-46Q66', 'A8-116Q150', 'A8_full_dy',                
                'CMS7', 'CMS8', 
                'CMS13-00y04','CMS13-04y08','CMS13-08y12','CMS13-12y16','CMS13-16y24',                
                'CMS13_dQ_106to170','CMS13_dQ_170to350','CMS13_dQ_350to1000',
                'LHCb7', 'LHCb8', 'LHCb13_dy', 'LHCb5',
                'A7_W-combined','CMS8_W-electron', 'CMS8_W-muon',
                'PHE200', 'STAR510', 
                'E288-200', 'E288-300', 'E288-400', 
                'E772',
                'E605',
                'E537-dQ'                
                ],    
                ["DataLib/DY/","DataLib/DY_W/","DataLib/DY_angular/"])

#### Set to check in the end
theData_candidates=loadData([                
                "A7-00y10", "A7-10y20", "A7-20y24",
                'A8-00y04', 'A8-04y08', 'A8-08y12', 'A8-12y16', 'A8-16y20', 'A8-20y24',                                 
                'A7_W-electron', 'A7_W-muon',
                'A13-norm',
                'E537-dxF'
                ],    
                ["DataLib/DY/","DataLib/DY_W/","DataLib/DY_angular/"])

setDY=theData.cut(cutFuncDY) 
setDY.prepare()

setDY_candidates=theData_candidates.cut(cutFuncDY) 
setDY_candidates.prepare()

print(setDY)
print(setDY_candidates)

#%%
import copy
### Main set to fit A4
theData_A=loadData([
                'A8-A4-00y10','A8-A4-10y20','A8-A4-20y35',
                'CMS13-A4',
                'CMS8-A4-00y10', 'CMS8-A4-10y21',
                'A13_Wp-A4','A13_Wm-A4'
                ],    
                ["DataLib/DY/","DataLib/DY_W/","DataLib/DY_angular/"])

#### Set to check in the end
theData_A_candidates=loadData([
                'A13_Wp-A0','A13_Wm-A0',
                'A13_Wp-A2','A13_Wm-A2',
                'A8-A4-00y10_reg','A8-A4-10y20_reg','A8-A4-20y35_reg',
                ],    
                ["DataLib/DY/","DataLib/DY_W/","DataLib/DY_angular/"])


setDYA=theData_A.cut(cutFuncDY) 
setDYA.prepare()

setDYA_w=copy.deepcopy(setDYA)
setDYA_w=setDYA_w.cut(makeWeight) 
setDYA_w.prepare()

setDYA_candidates=theData_A_candidates.cut(cutFuncDY) 
setDYA_candidates.prepare()

print(setDYA)
print(setDYA_candidates)

#%%
### Main set to fit
theData=loadData([
                'hermes3D.p.pi+', 'hermes3D.p.pi-', 'hermes3D.p.k+', 'hermes3D.p.k-',
                'hermes3D.d.pi+', 'hermes3D.d.pi-', 'hermes3D.d.k+', 'hermes3D.d.k-',
                ],    
                ["DataLib/unpolSIDIS/"])

#### Set to check in the end
theData_candidates=loadData([                 
                'compass.d.h+', 'compass.d.h-',       
                'hermes3D.p.pi+', 'hermes3D.p.pi-', 'hermes3D.p.k+', 'hermes3D.p.k-',
                'hermes3D.d.pi+', 'hermes3D.d.pi-', 'hermes3D.d.k+', 'hermes3D.d.k-',
                'hermes3D.p.pi+.no-vmsub', 'hermes3D.p.pi-.no-vmsub', 'hermes3D.p.k+.no-vmsub', 'hermes3D.p.k-.no-vmsub',
                'hermes3D.d.pi+.no-vmsub', 'hermes3D.d.pi-.no-vmsub', 'hermes3D.d.k+.no-vmsub', 'hermes3D.d.k-.no-vmsub'
                ],    
                ["DataLib/unpolSIDIS/"])

theData_FUUL=loadData([    
                'hermes3D.p.pi+', 'hermes3D.p.pi-', 'hermes3D.p.k+', 'hermes3D.p.k-',
                'hermes3D.d.pi+', 'hermes3D.d.pi-', 'hermes3D.d.k+', 'hermes3D.d.k-',
                'compass.d.h+', 'compass.d.h-'
                ],    
                ["DataLib/unpolSIDIS/"])

setSIDIS=theData.cut(cutFuncSIDIS) 
setSIDIS=setSIDIS.cut(makeFUUL) 
setSIDIS.prepare()

setSIDIS_candidates=theData_candidates.cut(cutFuncSIDIS) 
setSIDIS_candidates.prepare()

setSIDIS_FUUL=theData_FUUL.cut(cutFuncSIDIS) 
setSIDIS_FUUL=setSIDIS_FUUL.cut(makeFUUL) 
setSIDIS_FUUL.prepare()

print(setSIDIS)
print(setSIDIS_candidates)

#%%
harpy.setNPparameters_TMDR(inARRAY_TMDR)
harpy.setNPparameters_uTMDPDF(inARRAY_PDF)

Cerynia.harpyInterface.print_chi2_table(setDY,sys_shift=True)
Cerynia.harpyInterface.print_chi2_table(setDY_candidates,sys_shift=True)
#%%
weightA=Cerynia.harpyInterface.compute_weight(setDYA)
weightA_c=Cerynia.harpyInterface.compute_weight(setDYA_candidates)

Cerynia.harpyInterface.print_chi2_table(setDYA,sys_shift=True,weights=weightA)
Cerynia.harpyInterface.print_chi2_table(setDYA_candidates,sys_shift=True,weights=weightA_c)

#%%
Cerynia.harpyInterface.print_chi2_table(setSIDIS,sys_shift=True)
Cerynia.harpyInterface.print_chi2_table(setSIDIS_candidates,sys_shift=True)

#%%
#######################################
# Parameters: FF-M1 (flavour groups, sech((lambda_i (1-z)/z + lambda_c) b)),
# setup as t102, START SHIFTED away from the t102 minimum (check that the fit is not trapped)
#######################################
### t102 minimum (DFO-LS): pi fav 0.2080, unfav 0.1916, sea 0.1998 (fixed), pi const 0 (limit),
###                        K u 0.2551, K sbar 0.1777, K rest 0.2052, K const 0.0190
### start below: fav/unfav ordering inverted, constants off the 0 limit, kaon widths moved by 15-70%
inARRAY_TMDR=[1.2, 0.0774868, 0.0282233, 0.236881]
inARRAY_PDF=[0.655258, 0.330587, 0.614791, 5.53932, 44.5678, 0.83603, 0.0383789, 7.37422, 0.0, 1.0, 0.0, 0.04]
### FF: pion [fav, unfav, sea, -, const] = x16..x20 ; kaon [u, sbar, rest, -, const] = x21..x25
inARRAY_FF=[0.18, 0.22, 0.1998, 0, 0.03, 0.22, 0.30, 0.18, 0, 0.05, 0, 0]
initialValues=(inARRAY_TMDR+inARRAY_PDF+inARRAY_FF)

searchLimits=((1.0,2.5),(0.005,0.3) ,(-0.05,0.2), (0.005,3.),
              ### PDF:
              (0.0001,100.), (0.0001,100.),(0.0001,100.),(0.0001,100.),
              (0.0001,100.), (0.0001,100.),(0.0001,100.),(0.0001,100.),
              (0.,100.), (0.25,30.),(0.,1.),(0.04,100.),
              ### FF:
              (0.,5.), (0.,5.), (0.,5.), (0.,1.),
              (0.,1.), (0.,5.), (0.,5.), (0.,5.),
              (0.,1.), (0.,1.), (0.,1.), (0.,1.))

# True=Fit; False=FIX 
paramToMin=numpy.array((False, False, False, False,
                      ### PDF:
                      False, False, False, False,
                      False, False, False, False,
                      False, False, False, False,
                      ### FF:
                      True,  True,  False, False,
                      True,  True,  True,  True,
                      False, True,  False, False))

### same scales as t102 (free: x16 x17 x20 x21 x22 x23 x25 -> 0.1 0.1 0.22 0.25 0.25 0.25 0.5)
scale=numpy.array([1, 0.02062, 0.01133, 0.1566, 
                   ### PDF:
                   0.3076, 0.8814, 0.3085, 8.594, 10, 1.288, 0.07402, 10, 1, 1, 1, 1,
                   ### FF:
                   0.1, 0.1, 1, 1, 0.22, 0.25, 0.25, 0.25, 1, 0.5, 1, 1])[paramToMin]

#%%
#######################################
# Free parameters in scaled units u_i = x_i / s_i (as in the DFO-LS script),
# so the iMinuit step sizes mean the same thing in every direction
#######################################
#### initial values
x0_full = numpy.array(initialValues, dtype=float)
#### low-limit/high-limit
lo_full = numpy.array([l for (l, u) in searchLimits])
hi_full = numpy.array([u for (l, u) in searchLimits])

def to_full(u):
    """scaled free parameters u -> full n-parameter vector"""
    x = x0_full.copy()
    x[paramToMin] = numpy.asarray(u) * scale
    return x

u0 = x0_full[paramToMin] / scale
lo = lo_full[paramToMin] / scale
hi = hi_full[paramToMin] / scale

#%%
#######################################
# Logging functions
#######################################
import time

### start of a new run: time stamp + header, and restart the call counter
def start_run():
    global nCalls
    nCalls=0
    with open(logFile,"a") as f:
        f.write(f"# --- new run (iMinuit) {time.strftime('%Y-%m-%d %H:%M:%S')} ---\n")
        f.write(",".join(["call","chi2","time"]
                         +[f"{s.name}(N={s.numberOfPoints})" for s in setsInFit]
                         +[f"p{i}" for i in range(len(x0_full))])+"\n")

#%%
#######################################
# Residual function (identical to DY+SIDIS_fit.py)
#######################################

### data set used in the fit
setFIT  = setDY
setA    = setDYA
### expensive A/weight tasks FIRST: artemide runs the list with OpenMP SCHEDULE(DYNAMIC) in order,
### so they start first and the cheap DY partitions fill the tail
setCALC = setA + setDYA_w + setFIT
N_fit   = setFIT.numberOfPoints
N_A     = setA.numberOfPoints
totN    = N_fit + N_A

setFITs  = setSIDIS
Ns_fit   = setFITs.numberOfPoints
totNs    = Ns_fit

### sets in the fit for the selected DATA_CONFIGURATION
### (same order as the residual vector and the per-set chi2 list: DY, A, SIDIS)
if(DATA_CONFIGURATION=="DY"):
    setsInFit = list(setFIT)+list(setA)
    totNfit   = totN
elif(DATA_CONFIGURATION=="SIDIS"):
    setsInFit = list(setFITs)
    totNfit   = totNs
elif(DATA_CONFIGURATION=="DY+SIDIS"):
    setsInFit = list(setFIT)+list(setA)+list(setFITs)
    totNfit   = totN+totNs
else:
    raise ValueError(f"unknown DATA_CONFIGURATION: {DATA_CONFIGURATION}")

def resid_DY():
    """DY + A: residuals and chi2 per set"""
    YY  = Cerynia.harpyInterface.xsec(setCALC)
    YA  = YY[:N_A] / YY[N_A:2*N_A]
    YDY = YY[2*N_A:]
    r = numpy.concatenate([setFIT.residuals(YDY), setA.residuals(YA)])
    ch2_dy, ch2_list_dy = setFIT.chi2(YDY)
    ch2_a,  ch2_list_a  = setA.chi2(YA)
    return r, ch2_list_dy + ch2_list_a

def resid_SIDIS():
    """SIDIS: residuals and chi2 per set"""
    YY = Cerynia.harpyInterface.xsec(setFITs)
    r  = setFITs.residuals(YY)
    ch2, ch2_list = setFITs.chi2(YY)
    return r, ch2_list

def resid(u):
    """scaled free parameters u -> residual vector (chi2 = sum(r**2)) for DATA_CONFIGURATION"""
    global nCalls
    nCalls+=1
    startT=time.time()

    x=to_full(u)
    harpy.setNPparameters_TMDR(list(x[0:4]))
    harpy.setNPparameters_uTMDPDF(list(x[4:16]))
    harpy.setNPparameters_uTMDFF(list(x[16:28]))
    
    if(DATA_CONFIGURATION=="DY"):
        r, ch2_list = resid_DY()
    elif(DATA_CONFIGURATION=="SIDIS"):
        r, ch2_list = resid_SIDIS()
    elif(DATA_CONFIGURATION=="DY+SIDIS"):
        r_dy, ch2_list_dy = resid_DY()
        r_s,  ch2_list_s  = resid_SIDIS()
        r        = numpy.concatenate([r_dy, r_s])
        ch2_list = ch2_list_dy + ch2_list_s
    ch2 = float(numpy.sum(ch2_list))

    endT=time.time()
    
    print(f"call {nCalls:4d}   chi2/N = {ch2/totNfit:.4f}   time = {endT-startT:.1f} s")
    print('    np set =['+", ".join(["{:8.4g}".format(v) for v in x])+"]")
    
    if not numpy.all(numpy.isfinite(r)):
        print("    WARNING: non-finite residuals at this parameter point")

    with open(logFile,"a") as f:
        f.write(",".join([str(nCalls), f"{ch2:.6f}", f"{endT-startT:.1f}"]
                         +[f"{c:.4f}" for c in ch2_list]          
                         +[f"{v:.12g}" for v in x])+"\n")
    return r

### iMinuit minimizes a scalar: chi2 = sum r^2 (errordef = 1)
def chi2_u(u):
    r=resid(u)
    return float(numpy.sum(r**2))

#%%
#######################################
# iMinuit: MIGRAD + HESSE (as the t62 check: scaled u, errors 0.1 = 10% of each scale,
# tol = 0.1*N, strategy 1)
#######################################
from iminuit import Minuit

start_run()
startTglobal=time.time()

m = Minuit(chi2_u, numpy.array(u0, dtype=float))
m.errordef=1
m.limits=list(zip(lo, hi))
m.errors=[0.1]*len(u0)
### AV: This gives chi2 good up to 4 digits, if multiply it by N chi2/N is good up to 4 digits
m.tol=0.1*totNfit
m.strategy=1

m.migrad()
print(m)
nCalls_migrad=nCalls
m.hesse()
print(m)

endTglobal=time.time()
print("iMinuit: valid =", m.valid, "  chi2 =", m.fval, "  chi2/N =", m.fval/totNfit)
print("Total number of chi2 calls: ", nCalls, "  (MIGRAD", nCalls_migrad, ", HESSE", nCalls-nCalls_migrad, ")")
print("Total time of minimization: ", endTglobal-startTglobal)
if not m.valid:
    print("WARNING: iMinuit minimum is NOT valid (fmin:", m.fmin, ")")

#%%
### best point -> full parameters (+ HESSE errors), set them in artemide, print tables
x_best = to_full(numpy.array(m.values))
err_full = numpy.zeros(len(x_best)); err_full[paramToMin] = numpy.array(m.errors)*scale
print("chi2 =", m.fval, "   chi2/N =", m.fval/totNfit, "   calls =", nCalls)
print([round(v,1 if v >100 else 4 if v>1 else 6) for v in x_best])
for i in numpy.where(paramToMin)[0]:
    onLimit = numpy.isclose(x_best[i], lo_full[i], atol=1e-3*(hi_full[i]-lo_full[i])) or \
              numpy.isclose(x_best[i], hi_full[i], atol=1e-3*(hi_full[i]-lo_full[i]))
    print(f"   x{i:<3d} {x_best[i]:12.6g} +- {err_full[i]:.4g}" + ("   <-- on a limit" if onLimit else ""))
### correlation matrix of the free parameters (HESSE)
corr = numpy.array(m.covariance.correlation())
free_idx = numpy.where(paramToMin)[0]
print("correlations (HESSE):")
print("        "+"".join(f"  x{i:<5d}" for i in free_idx))
for a, i in enumerate(free_idx):
    print(f"   x{i:<4d}"+"".join(f"{corr[a,b]:+8.3f}" for b in range(len(free_idx))))

with open(logFile, "a") as f:
    f.write(f"# --- iMinuit end {time.strftime('%Y-%m-%d %H:%M:%S')}: valid={m.valid}, chi2={m.fval}, "
            f"calls={nCalls} (MIGRAD {nCalls_migrad}), time={endTglobal-startTglobal:.0f} s ---\n")
    f.write("#   values = [" + ", ".join(f"{v:.6g}" for v in x_best) + "]\n")
    f.write("#   errors = [" + ", ".join(f"{v:.4g}" for v in err_full) + "]\n")
    f.write("#   correlations (free: " + " ".join(f"x{i}" for i in free_idx) + ") = "
            + "; ".join(" ".join(f"{v:+.3f}" for v in row) for row in corr) + "\n")

harpy.setNPparameters_TMDR(list(x_best[0:4]))
harpy.setNPparameters_uTMDPDF(list(x_best[4:16]))
harpy.setNPparameters_uTMDFF(list(x_best[16:28]))

### all tables at the best point, whatever DATA_CONFIGURATION was fitted (as in DY+SIDIS_fit.py)
import io, contextlib
buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    print("### in the fit:" if DATA_CONFIGURATION in ("DY","DY+SIDIS") else "### not in the fit:")
    Cerynia.harpyInterface.print_chi2_table(setFIT,sys_shift=True)
    Cerynia.harpyInterface.print_chi2_table(setA,sys_shift=True,weights=Cerynia.harpyInterface.compute_weight(setA))
    print("### in the fit:" if DATA_CONFIGURATION in ("SIDIS","DY+SIDIS") else "### not in the fit:")
    Cerynia.harpyInterface.print_chi2_table(setFITs,sys_shift=True)
    print("### candidates:")
    Cerynia.harpyInterface.print_chi2_table(setDY_candidates,sys_shift=True)
    Cerynia.harpyInterface.print_chi2_table(setDYA_candidates,sys_shift=True,
                                            weights=Cerynia.harpyInterface.compute_weight(setDYA_candidates))
    Cerynia.harpyInterface.print_chi2_table(setSIDIS_candidates,sys_shift=True)
    print("### SIDIS with F_UU,L (proc_id 2041 = F_UU,T + eps F_UU,L), for comparison with the 2001 tables above:")
    Cerynia.harpyInterface.print_chi2_table(setSIDIS_FUUL,sys_shift=True)
print(buf.getvalue(), end="")
with open(logFile, "a") as f:
    f.write(f"# --- tables at the best point ({DATA_CONFIGURATION} fit, iMinuit) {time.strftime('%Y-%m-%d %H:%M:%S')} ---\n")
    f.write("".join("#   "+l+"\n" for l in buf.getvalue().splitlines()))
