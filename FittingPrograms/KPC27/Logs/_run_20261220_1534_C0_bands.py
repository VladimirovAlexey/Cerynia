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
logFile=THIS_DIR+"/Logs/DY_only_calls.csv"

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

#### run_night.py: C0 band diagnostic at the t65 minimum (no fit)
import json as _json
_fn=THIS_DIR+"/Logs/result_20261220_1534_t65_A1_B12.json"
if not os.path.isfile(_fn):
    print("C0: no t65 result, skipped"); sys.exit(4)
_x=_json.load(open(_fn))["x_min"]
harpy.setNPparameters_TMDR(_x[0:4]); harpy.setNPparameters_uTMDPDF(_x[4:16])
print("C0: parameters", _x)
_loose=theData.cut(_cut_factory(0.30, 0.30, 0.5)); _loose.prepare()
YY=Cerynia.harpyInterface.xsec(_loose)
print("C0: loose set (delta<0.30 both, par=0.5):", _loose.numberOfPoints, "points")
Cerynia.harpyInterface.print_chi2_table(_loose,sys_shift=True)
### per point: pull after the nuisance shift, (data - theory - shift)/sigma_uncorr; per set the
### remainder chi2 - sum(pull^2) is the nuisance penalty. delta as in the cut function.
EDGES=[0.0,0.15,0.175,0.2,0.225,0.25,0.275,0.30]
bands={g:[[0,0.] for _ in range(len(EDGES)-1)] for g in ("FT","coll")}
penal={"FT":0.,"coll":0.}
worst=[]
shifts=_loose.systematic_shift(YY)
for k in range(len(_loose)):
    ds=_loose[k]; th=_loose._slice(YY,k); df=ds.df
    var=df[ds._uncorr_cols].pow(2).sum(axis=1).values
    pull2=(df["xSec"].values-th-shifts[k])**2/var
    g="FT" if ds.name.startswith(FT_PREFIX) else "coll"
    penal[g]+=ds.chi2(th)-pull2.sum()
    for i in range(len(df)):
        p=df.iloc[i]
        d=p["qT_avg"]/p["Q_avg"]
        if p["id"][0]=="E": d=p["qT_avg"]/p["Q_max"]
        if "1_W" in p["id"]: d=p["qT_min"]/(p["Q_min"]+5.)
        b=max(j for j in range(len(EDGES)-1) if d>=EDGES[j])
        bands[g][b][0]+=1; bands[g][b][1]+=pull2[i]
        if d>=0.15: worst.append((pull2[i],p["id"],d,p["qT_avg"],p["Q_avg"],float(var[i]**0.5/p["xSec"]) if p["xSec"]>0 else 0.))
print("C0: chi2 by delta band (pull^2 after nuisance shifts)")
print("   band           |  FT N   FT chi2  FT /pt | coll N  coll chi2 coll /pt")
for j in range(len(EDGES)-1):
    a=bands["FT"][j]; c=bands["coll"][j]
    print(f"   {EDGES[j]:.3f}-{EDGES[j+1]:.3f}  | {a[0]:5d} {a[1]:9.2f} {(a[1]/a[0] if a[0] else 0):7.3f} | {c[0]:5d} {c[1]:9.2f} {(c[1]/c[0] if c[0] else 0):7.3f}")
print(f"   nuisance penalties: FT {penal['FT']:.2f}, coll {penal['coll']:.2f}")
worst.sort(reverse=True)
print("C0: largest pull^2 at delta >= 0.15 (pull2, id, delta, qT, Q, uncorr rel. err)")
for w in worst[:30]:
    print("   %8.2f  %-28s  %.3f  %6.2f  %7.2f  %.4f" % w)
