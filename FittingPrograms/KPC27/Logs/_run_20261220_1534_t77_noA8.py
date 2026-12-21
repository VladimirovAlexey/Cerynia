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
logFile=THIS_DIR+"/Logs/DY_only_calls_20261220_1534_t77_noA8.csv"

import sys
import numpy
sys.path.append(ROOT_DIR)
sys.path.append(HARPY_DIR)

###### RUN_CONFIGURATION to select what is what
#RUN_CONFIGURATION="LP"    ### LP usual
RUN_CONFIGURATION="KPC"

#%%
import Cerynia
import harpy


if RUN_CONFIGURATION=="LP" :
    path_to_constants=THIS_DIR+"/INI/ART25_main.atmde"
else:
    path_to_constants=THIS_DIR+"/INI/ART25_DY_KPC.atmde"


harpy.initialize(path_to_constants)

inARRAY_TMDR=[1.5004, 0.073018, 0.038048, 0.0]
inARRAY_PDF=[0.521462, 0.000206, 0.402948, 7.0219, 1.0, 20.4051, 1.0, 0.000123, 1.1037, 0.660734, 0.0, 0.04]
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
### Main set to fit
theData=loadData([
                'CDF1', 'CDF2', 'D01', 'D02','D02m',
                'A8-46Q66', 'A8-116Q150', 'A8_full_dy',                
                'CMS7', 'CMS8', 
                'CMS13-00y04','CMS13-04y08','CMS13-08y12','CMS13-12y16','CMS13-16y24',                
                'CMS13_dQ_106to170','CMS13_dQ_170to350','CMS13_dQ_350to1000',
                'LHCb7', 'LHCb8', 'LHCb13_dy', 'LHCb5',
                'PHE200', 'STAR510', 
                'E288-200', 'E288-300', 'E288-400', 
                'E772',
                'E605',
                'E537-dQ',
                'A7_W-combined','CMS8_W-electron', 'CMS8_W-muon',                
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

#### list of exlucded due to some problems
theData_excluded=loadData([
                'D01_W','CDF1_W', ### better not, they are from run0, and generally ugly
                'CMS8_full_dy', ### no TMD points
                'CMS13_dQ_50to76','CMS13_dQ_76to106',### FSR bad??
                'A13_W+','A13_W-'### require too small x
                ],    
                ["DataLib/DY/","DataLib/DY_W/","DataLib/DY_angular/"])

setDY=theData.cut(cutFuncDY) 
setDY.prepare()

setDY_candidates=theData_candidates.cut(cutFuncDY) 
setDY_candidates.prepare()

setDY_excluded=theData_excluded.cut(cutFuncDY) 
setDY_excluded.prepare()


print(setDY)
print(setDY_candidates)
print(setDY_excluded)

#%%
Cerynia.harpyInterface.print_chi2_table(setDY,sys_shift=True)
Cerynia.harpyInterface.print_chi2_table(setDY_candidates,sys_shift=True)

#%%
inARRAY_TMDR=[1.2, 0.06311, 0.023511, 0.215817]
inARRAY_PDF=[0.655425, 0.309129, 0.601681, 5.596, 44.6743, 0.795884, 0.035469, 6.855, 0.0, 1.0, 0.0, 0.04]
initialValues=(inARRAY_TMDR+inARRAY_PDF)

searchLimits=((1.0,2.5),(0.005,0.3) ,(-0.05,0.2), (0.005,3.),
              (0.0001,100.), (0.0001,100.),(0.0001,100.),(0.0001,100.),
              (0.0001,100.), (0.0001,100.),(0.0001,100.),(0.0001,100.),
              (0.,100.), (0.25,30.),(0.,1.),(0.04,100.))

# True=Fit; False=FIX 
paramToMin=numpy.array((False, True, True, True,
                      True, True, True, True,
                      True, True, True, True,
                      False, False, False, False))

#### run_night.py: t77_noA8

#### run_night.py: cut factory (standard cut = _cut_factory(0.25, 0.25, 0.5))
FT_PREFIX = ('E288', 'E605', 'E772', 'E537', 'PHE200')
def _cut_factory(dFT, dColl, par=0.5):
    def _cutf(p):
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
            if(p["Q_min"]==10.5):
                return False , p
        elif(p["id"][0:4] == "E772"):
            if(p["Q_min"]<10):
                return False , p
        elif(p["id"][0:4] == "E615"):
            if(9<p["Q_avg"]<11.2):
                return False , p
        elif(p["id"][0:4] == "E228"):
            if(9<p["Q_avg"]<11):
                return False , p
        else:
            if(9<p["Q_avg"]<11):
                return False , p
        dmax = dFT if str(p["id"]).startswith(FT_PREFIX) else dColl
        return ((delta<dmax and p["qT_avg"]<10.) or (delta<dmax and par/err*delta**2<1)) , p
    return _cutf

#### run_night.py: start from the parent result (first existing of ['t65_A1_B12'])
import json as _json
_par = None
for _n in ['t65_A1_B12']:
    _fn = THIS_DIR + "/Logs/result_20261220_1534_" + _n + ".json"
    if os.path.isfile(_fn):
        _par = _json.load(open(_fn))
        print("run_night: start from", _n, " chi2 =", _par["chi2"])
        break
_DEFAULT_SCALE = numpy.array([0.15, 0.02, 0.01, 0.16, 0.38, 1.26, 0.32, 8.5, 10, 1.35, 0.07, 10, 1, 0.5, 0.3, 1], dtype=float)
if _par is not None:
    initialValues = list(_par["x_min"])
    _sc = numpy.array(_par["scale_full"], dtype=float)
    _parfree = numpy.array(_par["free"], dtype=bool)
else:
    if True:
        print("run_night: WARNING no parent result found, start from DY_only_fit.py values")
    initialValues = list(initialValues)
    _sc = _DEFAULT_SCALE.copy()
    _parfree = numpy.zeros(16, dtype=bool)
paramToMin = numpy.array(paramToMin).copy()
setDY=loadData(['CDF1', 'CDF2', 'D01', 'D02', 'D02m', 'A8-46Q66', 'A8-116Q150', 'CMS7', 'CMS8', 'CMS13-00y04', 'CMS13-04y08', 'CMS13-08y12', 'CMS13-12y16', 'CMS13-16y24', 'CMS13_dQ_106to170', 'CMS13_dQ_170to350', 'CMS13_dQ_350to1000', 'LHCb7', 'LHCb8', 'LHCb13_dy', 'LHCb5', 'PHE200', 'STAR510', 'E288-200', 'E288-300', 'E288-400', 'E772', 'E605', 'E537-dQ', 'A7_W-combined', 'CMS8_W-electron', 'CMS8_W-muon'],["DataLib/DY/","DataLib/DY_W/","DataLib/DY_angular/"]).cut(cutFuncDY)
setDY.prepare()
setDY_candidates=loadData(['A7-00y10', 'A7-10y20', 'A7-20y24', 'A8-00y04', 'A8-04y08', 'A8-08y12', 'A8-12y16', 'A8-16y20', 'A8-20y24', 'A7_W-electron', 'A7_W-muon', 'A13-norm', 'E537-dxF'],["DataLib/DY/","DataLib/DY_W/","DataLib/DY_angular/"]).cut(cutFuncDY)
setDY_candidates.prepare()
print(setDY)
print(setDY_candidates)

for _i in range(16):                      # free here but fixed in the parent: default scale
    if paramToMin[_i] and not _parfree[_i]:
        _sc[_i] = _DEFAULT_SCALE[_i]
searchLimits=tuple(searchLimits)
print('run_night: initialValues =', initialValues)
print('run_night: free =', [i for i in range(len(paramToMin)) if paramToMin[i]])

scale=numpy.array([0.15, 0.02, 0.01, 0.16, 0.38, 1.26, 0.32, 8.5, 10, 1.35, 0.07, 10, 1, 1, 1, 1])[paramToMin]
scale=_sc[paramToMin]   # run_night.py: chained scales

#%%
#### This function estimates the possible initial scale of the paramter variation.
#### Basiacally,  varyies the parameter and looks for the modification of the chi2, and then select
#### s_i = min( 20 · σ_i , (high_i − low_i) / 10 ), σ_i = h_i / |Δr_i|
#### Can be run before start t oextimate what to place into the scales!
def search_for_ParameterScales():
    def resid0(x):
        harpy.setNPparameters_TMDR(list(x[0:4]))
        harpy.setNPparameters_uTMDPDF(list(x[4:16]))
        
        return setDY.residuals(Cerynia.harpyInterface.xsec(setDY))
    xS = numpy.array(initialValues, dtype=float)
    r0 = resid0(xS)
    scale_full = numpy.ones(len(xS))
    for i in numpy.where(paramToMin)[0]:
        lo_i, hi_i = searchLimits[i]
        h = max(0.05*abs(xS[i]), 1e-4)
        for t in range(8):
            h = min(h, (hi_i-lo_i)/2.)
            x = xS.copy()
            x[i] += h if xS[i]+h <= hi_i else -h
            dr2 = numpy.sum((resid0(x)-r0)**2)
            sigma = h/numpy.sqrt(dr2) if dr2 > 0 else numpy.inf
            if dr2 < 1.:     h *= 10.
            elif dr2 > 100.: h /= 3.
            else:            break
        scale_full[i] = min(20.*sigma, (hi_i-lo_i)/10.)
        print(f"   x{i:<2d}: step {x[i]-xS[i]:+.3g}  |dr|^2 = {dr2:.3g}  sigma ~ {sigma:.3g}  scale = {scale_full[i]:.4g}")
    harpy.setNPparameters_TMDR(list(xS[0:4]))
    harpy.setNPparameters_uTMDPDF(list(xS[4:16]))
    print("scale_full = numpy.array(["+", ".join(f"{v:.4g}" for v in scale_full)+"])")

#%%
#### run this to test the scales.
#search_for_ParameterScales()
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
                         +[f"{s.name}(N={s.numberOfPoints})" for s in setFIT]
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
setFIT=setDY
totN=setFIT.numberOfPoints

def resid_DY(u):
    """scaled free parameters u -> residual vector (chi2 = sum(r**2))"""
    global nCalls
    nCalls+=1
    startT=time.time()

    x=to_full(u)
    harpy.setNPparameters_TMDR(list(x[0:4]))
    harpy.setNPparameters_uTMDPDF(list(x[4:16]))

    YY=Cerynia.harpyInterface.xsec(setFIT)
    r=setFIT.residuals(YY)
    ch2, ch2_list = setFIT.chi2(YY)

    endT=time.time()
    
    print(f"call {nCalls:4d}   chi2/N = {ch2/totN:.4f}   time = {endT-startT:.1f} s")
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

soln = dfols.solve(resid_DY, u0,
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
print("chi2 =", soln.obj, "   chi2/N =", soln.obj/totN, "   calls =", soln.nf)
print([round(v,1 if v >100 else 4 if v>1 else 6) for v in x_best])

harpy.setNPparameters_TMDR(list(x_best[0:4]))
harpy.setNPparameters_uTMDPDF(list(x_best[4:16]))
Cerynia.harpyInterface.print_chi2_table(setFIT,sys_shift=True)

### candidates at the best point: printed as usual, and the same table is also
### written into this run's block of the log (lines start with "#", as the other comment lines)
import io, contextlib
buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    Cerynia.harpyInterface.print_chi2_table(setDY_candidates,sys_shift=True)
print(buf.getvalue(), end="")
with open(logFile, "a") as f:
    f.write(f"# --- candidates at the best point {time.strftime('%Y-%m-%d %H:%M:%S')} ---\n")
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
#######################################
# run_night.py: minimum on the standard and core sets, result file for chained runs
#######################################
harpy.setNPparameters_TMDR(list(x_min[0:4]))
harpy.setNPparameters_uTMDPDF(list(x_min[4:16]))
def _eval(_s, _label):
    _YY=Cerynia.harpyInterface.xsec(_s)
    _c, _ = _s.chi2(_YY)
    _n=_s.numberOfPoints
    print(f"run_night: {_label}: chi2 = {_c:.3f}   N = {_n}   chi2/N = {_c/_n:.4f}")
    return _c, _n
_std=theData.cut(_cut_factory(0.25, 0.25, 0.5)); _std.prepare()
print("run_night: standard set (main list, delta<0.25, par=0.5) at this minimum")
Cerynia.harpyInterface.print_chi2_table(_std,sys_shift=True)
_c_std, _n_std = _eval(_std, "standard set")
_core=theData.cut(_cut_factory(0.15, 0.15, 0.5)); _core.prepare()
_c_core, _n_core = _eval(_core, "core set (delta<0.15)")
_res=dict(name="t77_noA8", chi2=float(soln.obj), N=int(totN), flag=int(soln.flag), calls=int(soln.nf),
          x_min=[float(v) for v in x_min], scale_full=[float(v) for v in scale_full_new],
          free=[bool(v) for v in paramToMin], chi2_std=float(_c_std), N_std=int(_n_std),
          chi2_core=float(_c_core), N_core=int(_n_core))
_json.dump(_res, open(THIS_DIR+"/Logs/result_20261220_1534_t77_noA8.json","w"), indent=1)
print("run_night: result written", _res)
