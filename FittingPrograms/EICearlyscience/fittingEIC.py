#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri May 16 13:54:42 2025

@author: alexey
"""

#######################################
# importing libraries
#######################################
import os
ROOT_DIR = os.path.realpath(os.path.join(os.path.dirname(__file__), '..', '..','..'))+"/"
DATAP_DIR = os.path.realpath(os.path.join(os.path.dirname(__file__), '..', '..'))+"/"
MAIN_DIR=os.path.dirname(__file__)

SNOWFLAKE_DIR = ROOT_DIR+"artemide/harpy/"
MODEL_DIR = ROOT_DIR+"artemide/Models/"

ResFile=MAIN_DIR+"/LOGS/fitResult_P.csv"

import sys
import csv
import numpy
if('/data/arTeMiDe_Repository/artemide/harpy' in sys.path):
    sys.path.remove('/data/arTeMiDe_Repository/artemide/harpy')
sys.path.append(DATAP_DIR)
sys.path.append(SNOWFLAKE_DIR)
#%%
import Cerynia
import harpy
#%%
#######################################
#Initialize snowflake
#######################################
path_to_INI=MAIN_DIR+"/INI/snowflake_forRep.ini"
harpy.initialize_snowflake(path_to_INI)

NP_par=numpy.zeros(24)+0.2
harpy.setNPparameters_tw3(NP_par)
harpy.UpdateTables(1.0, 105.0)

#%%
#######################################
#Initialize artemide
#######################################
path_to_constants=MAIN_DIR+"/INI/TMD+tw3.atmde"


harpy.initialize(path_to_constants)

rSet=Cerynia.aTMDeReplicaSet.from_json(MODEL_DIR+"ART25/Replica-files/ART25_main.json")
    
rSet.set(0)

#%%
rSNOW=Cerynia.aTMDeReplicaSet.from_json(MODEL_DIR+"SnowART26/Replicas/SnowART26.json")
    
rSNOW.set(0)

harpy.UpdateTables(1.0, 105.0)

#%%
def loadData(listOfNames):
    dirs=["/Data2/"]
    dataCollection = []
    for name in listOfNames:
        for d in dirs:
            path = MAIN_DIR + d + name + ".csv"
            if os.path.isfile(path):
                dataCollection.append(Cerynia.DataSet.from_csv(path))
                break
        else:
            print(DATAP_DIR + d + name + ".csv")
            raise FileNotFoundError(f"'{name}.csv' not found in any of {dirs}")
    return Cerynia.DataMultiSet(dataCollection)

#%%
def cutFunc_TMD_SIDIS(p):    
        
    deltaTEST=0.25        
    if(p["pT_avg"]/p["z_avg"]<0.0):
        delta=0.0
    else:
        delta=p["pT_avg"]/p["z_avg"]/p["Q_avg"]
               
    return delta<deltaTEST and p["x_avg"]>0.01 and p["Q_avg"]>2., p

#%%
def substituteTheory(p):    
    
    Xold=p["xSec"]
    
    weight=Cerynia.harpyInterface.compute_weight(p,method="central")
    X=Cerynia.harpyInterface.xsec(p,method="central",weights=weight)
    
    p["xSec"]=X
    p["uncorrErr_1"]=p["uncorrErr_1"]/abs(Xold)*abs(X)
               
    return True, p

#%%
### Loading the D2 data set
theData=loadData([                
                "9x130_ep_pip","9x130_ep_pim","9x130_ep_kp","9x130_ep_km",
                #"9x166_eHe3_pip","9x166_eHe3_pim","9x166_eHe3_kp","9x166_eHe3_km",
                "9x275_ep_pip","9x275_ep_pim","9x275_ep_kp","9x275_ep_km"
                ])


setSivers=theData.cut(cutFunc_TMD_SIDIS) 
setSiversTH=theData.cut(cutFunc_TMD_SIDIS) 
setSivers.prepare()

print(setSivers)

weights_Sivers = Cerynia.harpyInterface.compute_weight(setSivers, method="central")

#%%
#### Here I prepare the data set with exact values of the theory
for ds in setSiversTH:
    Xold=ds.df["xSec"]
    w=Cerynia.harpyInterface.compute_weight(ds,method="central")
    X=Cerynia.harpyInterface.xsec(ds,method="central",weights=w)    
    ds.df["xSec"]=X
    ds.df["uncorrErr_1"]=ds.df["uncorrErr_1"]*abs(X)/abs(Xold)
    
setSiversTH.prepare()

#%%
Cerynia.harpyInterface.print_chi2_table(setSivers,sys_shift=False,method="central",weights=weights_Sivers)
Cerynia.harpyInterface.print_chi2_table(setSiversTH,sys_shift=False,method="central",weights=weights_Sivers)

#%%
from iminuit import Minuit

#---- PDFbias-like row (0.083931)
initialValues=(8.36294, 1.65213, 8.34495, -1.70699,
   1.75156, 7.61401, 6.16115, 1.63741,
   2.37191, 7.28985, -1.72824, -5.57106,
   -6.26536, -2.62078, -2.33708, -16.3945,
   1.94687, 10.1587, 7.30857, 7.32376,
   6.55848, -2.90664, 5.91184, 4.16807,
   0.5)

initialErrors=(0.1, 0.1, 0.1, 0.1,
                .1, .1, .1, .1, 
                .1, .1, 
                .1, .1, .1, .1, 
                .1, .1,  
                .1, .1, .1, .1, 
                .1, .1,  
                .1, .1,
                .1)


searchLimits=((1.,10.),(0.1,10.), (1.,10.) ,(-10.,0.95),
              (-50.,50.), (-50.,50.), (-50.,50.),(-50.,50.),
              (-50.,50.), (-50.,50.), 
              (-50.,50.), (-50.,50.), (-50.,50.),(-50.,50.),
              (-50.,50.), (-50.,50.), 
              (-50.,50.), (-50.,50.), (-50.,50.),(-50.,50.),
              (-50.,50.), (-50.,50.), 
              (-50.,50.), (-50.,50.),
              (0.01,2.))
              
# True= FIX
parametersToMinimize=(False, False,False,False,
                      False, False,False,False,
                      False, False,
                      False, False,False,False,
                      False, False,
                      False, False,False,False,
                      False, False,
                      False, False,
                      False)

#Default: None. If set to None, Minuit assumes the cost function is computed in double precision. 
#If the precision of the cost function is lower (because it computes in single precision, for example) 
#set this to some multiple of the smallest relative change of a parameter that still changes the function.
precisionToMinuit=0.0001

# The convergence is detected when edm < edm_max, where edm_max is calculated as
# Migrad: edm_max = 0.002 * tol * errordef (errordef=1. by default)
# Users can set tol (default: 0.1) to a different value to either speed up convergence
### AV: This gives chi2 good up to 4 digits, if multiply it by N chi2/N is good up to 4 digits
tolToMinuit=0.1*setSivers.numberOfPoints

#%%
#######################################
# Minimisation
#######################################
import time

totN=setSivers.numberOfPoints

lastChi2=None

def chi2(x):

    startT=time.time()
    harpy.setNPparameters_tw3(x[0:24])
    harpy.setNPparameters_SiversTMDPDF([x[24],0])
    harpy.UpdateTables(1.0, 105.0)
    print('np set =['+", ".join(["{:8.3f}".format(i) for i in x])+"]")

    X=Cerynia.harpyInterface.xsec(setSiversTH2,method="central",weights=weights_Sivers)

    ccSivers,cc3=setSiversTH2.chi2(X)
   
    endT=time.time()
    
    lastChi2=ccSivers/totN
    
    print(':->    ',"{:.4f}".format(ccSivers/totN),
          ")    time=",endT-startT)
    return ccSivers

#%%

def minimizeAndSave():
    
    print("------------------")    
    
    m = Minuit(chi2, initialValues)

    m.errors=initialErrors
    m.limits=searchLimits
    m.fixed=parametersToMinimize
    m.errordef=1

    #Default: None. If set to None, Minuit assumes the cost function is computed in double precision. 
    #If the precision of the cost function is lower (because it computes in single precision, for example) 
    #set this to some multiple of the smallest relative change of a parameter that still changes the function.
    m.precision=0.0001

    # The convergence is detected when edm < edm_max, where edm_max is calculated as
    # Migrad: edm_max = 0.002 * tol * errordef (errordef=1. by default)
    # Users can set tol (default: 0.1) to a different value to either speed up convergence
    ### AV: This gives chi2 good up to 4 digits, if multiply it by N chi2/N is good up to 4 digits
    m.tol=0.1*totN

    print(m.params)

    #m.tol=0.0001*(setSIDIS.numberOfPoints+setDY.numberOfPoints)*10000 ### the last 0.0001 is to compensate MINUIT def
    m.strategy=1
    m.migrad()

    print(m.params)

    chi2(list(m.values))

    print([round(x,1 if x >100 else 4 if x>1 else 6) for x in list(m.values)])
    print(" ")

    with open(ResFile, "a", newline="") as f:
        csv.writer(f).writerow(list(m.values) + [lastChi2])

#%%
setSiversTH1=setSiversTH.generate_replica()
setSiversTH2=setSiversTH1.generate_replica()

for i in range(150):
    print(" ")
    print(" ")
    print("----------------- ",i, " ------------------------" )
    print(" ")
    print(" ")
    setSiversTH1=setSiversTH.generate_replica()
    setSiversTH2=setSiversTH1.generate_replica()    
    minimizeAndSave()