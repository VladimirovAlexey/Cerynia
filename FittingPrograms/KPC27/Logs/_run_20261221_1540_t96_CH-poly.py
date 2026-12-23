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
logFile=THIS_DIR+"/Logs/DY+SIDIS_calls_20261221_1540_t96_CH-poly.csv"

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
setSIDIS.prepare()

setSIDIS_candidates=theData_candidates.cut(cutFuncSIDIS) 
setSIDIS_candidates.prepare()

setSIDIS_FUUL=theData_FUUL.cut(cutFuncSIDIS) 
setSIDIS_FUUL=setSIDIS_FUUL.cut(makeFUUL) 
setSIDIS_FUUL.prepare()

print(setSIDIS)
print(setSIDIS_candidates)

#%%
inARRAY_TMDR=[1.2, 0.0774868, 0.0282233, 0.236881]
inARRAY_PDF=[0.655258, 0.330587, 0.614791, 5.53932, 44.5678, 0.83603, 0.0383789, 7.37422, 0.0, 1.0, 0.0, 0.04]
inARRAY_FF=[0.104116, 0, 0, 0, 0.129601, 0, 0, 0, 0, 0, 0, 0]
initialValues=(inARRAY_TMDR+inARRAY_PDF+inARRAY_FF)

searchLimits=((1.0,2.5),(0.005,0.3) ,(-0.05,0.2), (0.005,3.),
              ### PDF:
              (0.0001,100.), (0.0001,100.),(0.0001,100.),(0.0001,100.),
              (0.0001,100.), (0.0001,100.),(0.0001,100.),(0.0001,100.),
              (0.,100.), (0.25,30.),(0.,1.),(0.04,100.),
              ### FF:
              (0.01,5.), (0.,10.),(0.,10.),(0.,10.),
              (0.01,5.), (0.,10.),(0.,10.),(0.,10.),
              (0.,10.),  (0.,10.),(0.,1.), (0.,1.))

# True=Fit; False=FIX 
paramToMin=numpy.array((False, False, False, False,
                      ### PDF:
                      False, False, False, False,
                      False, False, False, False,
                      False, False, False, False,
                      ### FF:
                      True,  False, False, False,
                      True,  False, False, False,
                      False, False, False, False))

scale=numpy.array([1, 0.02062, 0.01133, 0.1566, 
                   ### PDF:
                   0.3076, 0.8814, 0.3085, 8.594, 10, 1.288, 0.07402, 10, 1, 1, 1, 1,
                   ### FF:
                   0.5, 0.1, 0.1, 0.1, 0.5, 0.1, 0.1, 0.1, 0.1, 0.1, 1, 1])[paramToMin]


#%%
#### run_night_SIDIS.py: t96_CH-poly
import json as _json
DATA_CONFIGURATION="SIDIS"
setSIDIS=loadData(['hermes3D.p.pi+', 'hermes3D.p.pi-', 'hermes3D.p.k+', 'hermes3D.p.k-', 'hermes3D.d.pi+', 'hermes3D.d.pi-', 'hermes3D.d.k+', 'hermes3D.d.k-', 'compass.d.h+', 'compass.d.h-'],["DataLib/unpolSIDIS/"]).cut(cutFuncSIDIS)
setSIDIS.prepare()
print("run_night_SIDIS: SIDIS data of this run")
print(setSIDIS)
_par = None
for _n in ['t93_CH-widths', 't91_H-widths']:
    _fn = THIS_DIR + "/Logs/result_SIDIS_20261221_1540_" + _n + ".json"
    if os.path.isfile(_fn):
        _par = _json.load(open(_fn))
        print("run_night_SIDIS: start from", _n, " chi2 =", _par["chi2"])
        break
if _par is None:
    raise RuntimeError("run_night_SIDIS: no parent result found in ['t93_CH-widths', 't91_H-widths']")
_DEFAULT_SCALE = numpy.array([1, 0.02062, 0.01133, 0.1566, 0.3076, 0.8814, 0.3085, 8.594, 10, 1.288, 0.07402, 10, 1, 1, 1, 1, 0.5, 0.1, 0.1, 0.1, 0.5, 0.1, 0.1, 0.1, 0.1, 0.1, 1, 1], dtype=float)
initialValues = list(_par["x_min"])
_sc = numpy.array(_par["scale_full"], dtype=float)
_parfree = numpy.array(_par["free"], dtype=bool)
paramToMin = numpy.zeros(28, dtype=bool)
paramToMin[[16, 17, 18, 19, 20, 21, 22, 23, 24, 25]] = True
for _i in range(28):                  # free here but fixed in the parent: default scale
    if paramToMin[_i] and not _parfree[_i]:
        _sc[_i] = _DEFAULT_SCALE[_i]
scale = _sc[paramToMin]
print('run_night_SIDIS: initialValues =', initialValues)
print('run_night_SIDIS: free =', [i for i in range(28) if paramToMin[i]], ' scale =', list(scale))

#%%
#######################################
# DFO-LS: free parameters and scaling
#######################################
import dfols

### this section prepare the parameters for DFO-LS
#DFO-LS only sees the fitting parameters, in scaled units u, where u_i = x_i / s_i. 
# The scale s_i is the starting size of parameter i: |x0_i|, or its initialErrors value if the start is 0. 
# That way every free parameter starts at u = \pm 1, and the trust-region radius means the same thing in every direction.

#### initial values
x0_full = numpy.array(initialValues, dtype=float)
#### low-limit/high-limit
lo_full = numpy.array([l for (l, u) in searchLimits])
hi_full = numpy.array([u for (l, u) in searchLimits])

### scale of each free parameter: max(|x0|, initialErrors)
### (relative steps for large parameters, absolute steps for parameters starting near 0)
#scale = numpy.maximum(numpy.abs(x0_full), numpy.array(initialErrors))[paramToMin]
### Scale computed with 
#scale=numpy.array([1, 0.02, 0.0094, 0.16, 0.308, 0.88, 0.31, 8.5, 1, 10, 1, 1.29, 0.068, 10, 1, 1])[paramToMin]


### scale of each free parameter = its starting size (initialErrors if it starts at 0)
#scale = numpy.where(x0_full != 0, numpy.abs(x0_full), numpy.array(initialErrors))[paramToMin]

def to_full(u):
    """scaled free parameters u -> full n-parameter vector"""
    x = x0_full.copy()
    x[paramToMin] = u * scale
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
        f.write(f"# --- new run {time.strftime('%Y-%m-%d %H:%M:%S')} ---\n")
        f.write(",".join(["call","chi2","time"]
                         +[f"{s.name}(N={s.numberOfPoints})" for s in setsInFit]
                         +[f"p{i}" for i in range(len(x0_full))])+"\n")
        
### end of a run: DFO-LS exit status, number of calls, best chi2, total time
def end_run(soln, totalTime):
    with open(logFile,"a") as f:
        f.write(f"# --- end of run {time.strftime('%Y-%m-%d %H:%M:%S')}: "
                f"flag={soln.flag}, calls={nCalls}, best chi2={soln.obj}, "
                f"time={totalTime:.0f} s, {soln.msg} ---\n")
#%%
#######################################
# DFO-LS: residual function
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

### The two parts compute at the NP parameters already set in artemide (by resid)
### and return (residual vector, list of chi2 per set). Printing and logging are done in resid.
def resid_DY():
    """DY + A: residuals and chi2 per set"""
    ### just DY
    #YY=Cerynia.harpyInterface.xsec(setFIT)
    #r=setFIT.residuals(YY)
    #ch2, ch2_list = setFIT.chi2(YY)
    
    ### DY+A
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
    

#%%
#######################################
# DFO-LS: the fit
#######################################
start_run()
startTglobal=time.time()

soln = dfols.solve(resid, u0,
                   bounds=(lo, hi),
                   rhobeg=0.1,              # first steps: ~10% of each parameter's size
                   rhoend=1e-3,             # stop when steps are ~0.1% of each parameter's size
                   maxfun=500,              # Maximum number of calls for chi2
                   objfun_has_noise=False,
                   print_progress=True)

endTglobal=time.time()
end_run(soln, endTglobal-startTglobal)
print(soln)                                  # DFO-LS summary: best point, chi2, calls, exit message
print("Total number of chi2 calls: ", nCalls)
print("Total time of minimization: ", endTglobal-startTglobal)

if soln.flag != soln.EXIT_SUCCESS:
    print("WARNING: DFO-LS did not finish normally:", soln.msg)
#%%
### best point -> full parameters, set them in artemide, print tables
x_best = to_full(soln.x)
print("chi2 =", soln.obj, "   chi2/N =", soln.obj/totNfit, "   calls =", soln.nf)
print([round(v,1 if v >100 else 4 if v>1 else 6) for v in x_best])

harpy.setNPparameters_TMDR(list(x_best[0:4]))
harpy.setNPparameters_uTMDPDF(list(x_best[4:16]))
harpy.setNPparameters_uTMDFF(list(x_best[16:28]))

### all tables at the best point, whatever DATA_CONFIGURATION was fitted:
### DY, A, SIDIS, then the candidates DY, A, SIDIS.
### Printed as usual, and the same tables are written into this run's block of the log
### (lines start with "#", as the other comment lines)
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
    f.write(f"# --- tables at the best point ({DATA_CONFIGURATION} fit) {time.strftime('%Y-%m-%d %H:%M:%S')} ---\n")
    f.write("".join("#   "+l+"\n" for l in buf.getvalue().splitlines()))

#%%
#######################################
# After a fit: scales at the minimum (from DFO-LS's own Jacobian, no extra chi2 calls)
# compared with the scales used. Result is printed and written into this run's block of the log.
#######################################
x_min = to_full(soln.x)                               # uses the scale of THIS fit
with numpy.errstate(divide="ignore"):
    sigma_free = scale / numpy.linalg.norm(soln.jacobian, axis=0)   # sigma_i = s_i/|dr/du_i|
cap = (hi_full-lo_full)[paramToMin]/10.
new_free = numpy.minimum(20.*sigma_free, cap)
ratio = new_free/scale
dev = ratio/numpy.median(ratio)                       # only the unevenness matters, not a common factor
capped = numpy.isclose(new_free, cap)
bad = ((dev > 10.) | (dev < 0.1)) & ~capped
scale_full_new = numpy.ones(len(x_min))
scale_full_new[paramToMin] = new_free

lines = [f"# --- scale check {time.strftime('%Y-%m-%d %H:%M:%S')}: scales at the minimum vs scales used in this fit ---",
         "#   param   used_scale    new_scale    new/used   sigma_at_min"]
for i, su, sn, rt, sg, b, cp in zip(numpy.where(paramToMin)[0], scale, new_free, ratio, sigma_free, bad, capped):
    lines.append(f"#   x{i:<4d} {su:11.4g}  {sn:11.4g}  {rt:10.3g}  {sg:12.4g}"
                 + ("  (cap)" if cp else "") + ("  <-- off by >10x" if b else ""))
lines.append(f"#   spread of new/used (max/min) = {ratio.max()/ratio.min():.3g}: "
             + ("RERUN suggested, parameters " + ", ".join(f"x{i}" for i in numpy.where(paramToMin)[0][bad])
                if bad.any() else "scales consistent (all within 10x of the median)"))
lines.append("#   initialValues = [" + ", ".join(f"{v:.6g}" for v in x_min) + "]")
lines.append("#   scale_full = numpy.array([" + ", ".join(f"{v:.4g}" for v in scale_full_new) + "])")
with open(logFile, "a") as f:
    f.write("\n".join(lines) + "\n")
print("\n".join(lines))


#%%
#### run_night_SIDIS.py: result file for chained runs
_res=dict(name="t96_CH-poly", chi2=float(soln.obj), N=int(totNfit), flag=int(soln.flag), calls=int(soln.nf),
          x_min=[float(v) for v in x_min], scale_full=[float(v) for v in scale_full_new],
          free=[bool(v) for v in paramToMin])
_json.dump(_res, open(THIS_DIR+"/Logs/result_SIDIS_20261221_1540_t96_CH-poly.json","w"), indent=1)
print("run_night_SIDIS: result written", _res)
