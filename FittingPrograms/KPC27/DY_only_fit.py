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
### Loading the DY data set
theData=loadData([
                'CDF1', 'CDF2', 'D01', 'D02',                 
                'A8-46Q66', 'A8-116Q150', 
                'A13-norm',
                'CMS7', 'CMS8', 
                'CMS13-00y04','CMS13-04y08','CMS13-08y12','CMS13-12y16','CMS13-16y24',
                'LHCb7', 'LHCb8', 'LHCb13_dy', 
                'PHE200', 'STAR510', 
                'E288-200', 'E288-300', 'E288-400', 
                'E772',
                'E605'                
                ],    
                ["DataLib/DY/","DataLib/DY_W/","DataLib/DY_angular/"])

theData_preliminary=loadData([
                'CDF1', 'CDF2', 'D01', 'D02',                 
                'A8-46Q66', 'A8-116Q150', 'A8_full_dy',
                'A13-norm',
                'CMS7', 'CMS8', 
                'CMS13-00y04','CMS13-04y08','CMS13-08y12','CMS13-12y16','CMS13-16y24',
                'LHCb7', 'LHCb8', 'LHCb13_dy', 'LHCb5',
                'PHE200', 'STAR510', 
                'E288-200', 'E288-300', 'E288-400', 
                'E772',
                'E605',
                'E537-dQ',
                'A7_W-combined',
                'CMS8_W-electron', 'CMS8_W-muon',                
                ],    
                ["DataLib/DY/","DataLib/DY_W/","DataLib/DY_angular/"])

theData_candidates=loadData([
                'D02m', 
                "A7-00y10", "A7-10y20", "A7-20y24",
                'A8-00y04', 'A8-04y08', 'A8-08y12', 'A8-12y16', 'A8-16y20', 'A8-20y24', 
                'CMS13_dQ_106to170','CMS13_dQ_170to350','CMS13_dQ_350to1000',                
                'CMS8_W-electron', 'CMS8_W-muon',                
                'A7_W-combined', 'A7_W-electron', 'A7_W-muon',
                'A8_full_dy',
                'A13_W+','A13_W-',                
                'LHCb5',
                'E537-dQ', 'E537-dxF'
                ],    
                ["DataLib/DY/","DataLib/DY_W/","DataLib/DY_angular/"])

theData_excluded=loadData([
                'D01_W','CDF1_W',
                'A8-00y04-norm', 'A8-04y08-norm', 'A8-08y12-norm', 'A8-12y16-norm', 'A8-16y20-norm', 'A8-20y24-norm',
                'A8-46Q66-norm', 'A8-116Q150-norm',
                'CMS13-00y04-norm','CMS13-04y08-norm','CMS13-08y12-norm','CMS13-12y16-norm','CMS13-16y24-norm',
                'CMS8_full_dy',
                'CMS13_dQ_50to76','CMS13_dQ_76to106',
                'LHCb13(2016)','LHCb13(2021)'
                ],    
                ["DataLib/DY/","DataLib/DY_W/","DataLib/DY_angular/"])

setDY=theData.cut(cutFuncDY) 
setDY.prepare()

setDY_candidates=theData_candidates.cut(cutFuncDY) 
setDY_candidates.prepare()

setDY_excluded=theData_excluded.cut(cutFuncDY) 
setDY_excluded.prepare()

setDY_preliminary=theData_preliminary.cut(cutFuncDY) 
setDY_preliminary.prepare()

print(setDY)
print(setDY_candidates)
print(setDY_excluded)
print(setDY_preliminary)

#%%
#### be carefull running this. Some has points which could not be processes simply (with low-x)
#Cerynia.harpyInterface.print_chi2_table(setDY,sys_shift=False)
#Cerynia.harpyInterface.print_chi2_table(setDY_candidates,sys_shift=False)
#Cerynia.harpyInterface.print_chi2_table(setDY_excluded,sys_shift=False)
#%%
Cerynia.harpyInterface.print_chi2_table(setDY_preliminary,sys_shift=True)


#%%
#######################################
# Single fit (iMinuit), modeled on DataProcessor/FittingPrograms/ART25/DYonly-fit.py
#######################################
import time
from iminuit import Minuit

### data set used in the fit
setFIT=setDY_preliminary
totN=setFIT.numberOfPoints

def chi2_DY(x):
    startT=time.time()
    harpy.setNPparameters_TMDR(list(x[0:4]))
    harpy.setNPparameters_uTMDPDF(list(x[4:16]))
    print('np set =['+", ".join(["{:8.3f}".format(i) for i in x])+"]")

    YY=Cerynia.harpyInterface.xsec(setFIT)
    ccDY,cc3=setFIT.chi2(YY)

    endT=time.time()
    print(':->    ',"{:.4f}".format(ccDY/totN),"    time=",endT-startT)
    return ccDY

#%%
#---- start from ART25 (= inARRAY_TMDR + inARRAY_PDF)
initialValues=(inARRAY_TMDR+inARRAY_PDF)

initialErrors=(0.1,0.1,0.1,0.1,
                0.1,  1.0, 0.1,  1.0,
                0.1,  1.0, 0.1,  1.0,
                0.1,  1.0, 10.,  1.)

searchLimits=((1.0,2.5),(0.005,0.15) ,(0.0,.2), (-5.,5.),
              (0.0001,100.), (0.0001,100.),(0.0001,100.),(0.0001,100.),
              (-100.,100.), (0.0001,100.),(-100.,100.),(0.0001,100.),
              (0.0001,100.), (0.0001,100.),(0.,100.),(0.04,100.))

# True= FIX  (as in ART25 DYonly-fit)
parametersToMinimize=(True, False,False,True,
                      False, False, False,False,
                      True, False, True, False,
                      False, False, True,True)

#%%
m = Minuit(chi2_DY, initialValues)

m.errors=initialErrors
m.limits=searchLimits
m.fixed=parametersToMinimize
m.errordef=1

### AV: This gives chi2 good up to 4 digits, if multiply it by N chi2/N is good up to 4 digits
m.tol=0.1*totN
m.strategy=1

print(m.params)

m.migrad()

print(m.params)

chi2_DY(list(m.values))

Cerynia.harpyInterface.print_chi2_table(setFIT,sys_shift=True)

print([round(x,1 if x >100 else 4 if x>1 else 6) for x in list(m.values)])
