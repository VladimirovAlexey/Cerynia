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
logFile=THIS_DIR+"/Logs/DY+SIDIS_calls.csv"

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


#### run_night_SIDIS.py: t91 check (one chi2 evaluation of HERMES at the t91 point)
_x=[1.2, 0.0774868, 0.0282233, 0.236881, 0.655258, 0.330587, 0.614791, 5.53932, 44.5678, 0.83603, 0.0383789, 7.37422, 0, 1, 0, 0.04, 0.104116, 0, 0, 0, 0.129601, 0, 0, 0, 0, 0, 0, 0]
harpy.setNPparameters_TMDR(_x[0:4]); harpy.setNPparameters_uTMDPDF(_x[4:16]); harpy.setNPparameters_uTMDFF(_x[16:28])
_c,_=setSIDIS.chi2(Cerynia.harpyInterface.xsec(setSIDIS))
print("run_night_SIDIS CHECK: chi2 at the t91 point =", _c, " expected 783.06 +- 0.5")
sys.exit(0 if abs(_c-783.06)<0.5 else 3)
