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

SNOWFLAKE_DIR = ROOT_DIR+"artemide/harpy/"
MODEL_DIR = ROOT_DIR+"artemide/Models/"

ResFile=DATAP_DIR+"FittingPrograms/SnowART26/LOGS/lambdaScan2_chi2.csv"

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
path_to_INI=DATAP_DIR+"FittingPrograms/SnowART26/INI/snowflake_forRep.ini"
harpy.initialize_snowflake(path_to_INI)

NP_par=numpy.zeros(24)+0.2
harpy.setNPparameters_tw3(NP_par)
harpy.UpdateTables(1.0, 105.0)

#%%
#######################################
#Initialize artemide
#######################################
path_to_constants=DATAP_DIR+"FittingPrograms/SnowART26/INI/TMD+tw3.atmde"


harpy.initialize(path_to_constants)

rSet=Cerynia.aTMDeReplicaSet.from_json(MODEL_DIR+"ART25/Replica-files/ART25_main.json")
    
rSet.set(0)

#%%
rSNOW=Cerynia.aTMDeReplicaSet.from_json(MODEL_DIR+"SnowART26/Replicas/SnowART26.json")
rDIS=Cerynia.aTMDeReplicaSet.from_json(MODEL_DIR+"SnowART26/Replicas/SnowART26_disONLY.json")
rTMD=Cerynia.aTMDeReplicaSet.from_json(MODEL_DIR+"SnowART26/Replicas/SnowART26_tmdONLY.json")
#%%

rSNOW.set(0)

harpy.UpdateTables(1.0, 105.0)

#%%
def loadData(listOfNames):
    dirs=["DataLib/D2/","DataLib/G2/","DataLib/Sivers/","DataLib/wgt/"]
    dataCollection = []
    for name in listOfNames:
        for d in dirs:
            path = DATAP_DIR + d + name + ".csv"
            if os.path.isfile(path):
                dataCollection.append(Cerynia.DataSet.from_csv(path))
                break
        else:
            print(DATAP_DIR + d + name + ".csv")
            raise FileNotFoundError(f"'{name}.csv' not found in any of {dirs}")
    return Cerynia.DataMultiSet(dataCollection)

#%%
##################Cut function
def cutFuncG2(p):    
    if p["Q_avg"]<numpy.sqrt(2.):
        return False, p
    
    return True, p

##################Cut function
def cutFuncD2(p):
    if p["Q_avg"]<numpy.sqrt(2.):
        return False, p
    
    if "E143" in p["id"] and p["proc_id"]==101:
        return False, p
    
    return True, p

##################Cut function
def cutFunc_TMD_DY(p):
    
    deltaTEST=0.3        
    delta=p["qT_avg"]/p["Q_avg"]       
    
    
    if(9<p["Q_avg"]<11):#UPSILON resonance-bin
        return False , p
   
    # if delta<deltaTEST:
    #     pNew=copy.deepcopy(p)    
    #     pNew["process"]=pNew["weightProcess"]
    #     normX=DataProcessor.harpyInterface.ComputeXSec(pNew)        
    #     p["thFactor"]=p["thFactor"]/normX        #### this minus is because of star
    
    #### This is because star measures AN
    if "star" in p["id"]:
        p["thFactor"]=+p["thFactor"]
          
    return delta<deltaTEST and p["Q_avg"]>1.41, p

def cutFunc_TMD_SIDIS(p):    

    deltaTEST=0.35        
    if(p["pT_avg"]/p["z_avg"]<0.0):
        delta=0.0
        #delta=p["<pT>"]/p["<z>"]/p["<Q>"]        
    else:
        delta=p["pT_avg"]/p["z_avg"]/p["Q_avg"]        
        
    if "compass23" in p["id"]:
        deltaTEST=0.5
    if "compass08" in p["id"]:
        deltaTEST=0.47
    if "jlab" in p["id"]:
        deltaTEST=0.45
    if "JLab" in p["id"]:
        deltaTEST=0.45
    
    # if delta<deltaTEST:
    #     pNew=copy.deepcopy(p)    
    #     pNew["process"]=pNew["weightProcess"]        
    #     normX=DataProcessor.harpyInterface.ComputeXSec(pNew,method="central")        
    #     p["thFactor"]=p["thFactor"]/normX        #### this minus is because of star
       
    return delta<deltaTEST and p["Q_avg"]>1.41, p

#%%
### Loading the D2 data set
theDataD2=loadData([                
                "E143_d2",#"E154_d2",
                "E155-1999_d2","E155_d2",
                "HallA-2016_d2","HERMES_d2","SANE_d2",       
                #"RSS-2006_d2","RSS-2008_d2",    
                "RQCD_d2_ud",
                #"RQCD_d2_singlet","RQCD_d2_pn",
                #"GHMP26_d2","QCDSF_d2"
                ])

setD2=theDataD2.cut(cutFuncD2) 
setD2.prepare()

print(setD2)

#%%
### Loading the G2 data set
theDataG2=loadData([
    #"E142.n", 
    "E143.p", "E143.d",#"E143.n", 
    "E154.n",
    "E155-29.p","E155-32.p","E155-38.p",
    "E155-29.d","E155-32.d","E155-38.d",
    #"SMC.p",
    "HERMES",
    #"HallA-2004.n",
    "HallA-2016-4.He3","HallA-2016-5.He3"
    ])

setG2=theDataG2.cut(cutFuncG2) 
setG2.prepare()

print(setG2)

#%%
### Loading the data set for Sivers
theDataS=loadData([
                    'compass08.sivers.pi+.dpt', 'compass08.sivers.pi-.dpt',
                    'compass08.sivers.k+.dpt', 'compass08.sivers.k-.dpt',
                    'compass08.sivers.pi+.dx', 'compass08.sivers.pi-.dx',
                    'compass08.sivers.k+.dx', 'compass08.sivers.k-.dx',
                    'compass08.sivers.pi+.dz', 'compass08.sivers.pi-.dz',
                    'compass08.sivers.k+.dz', 'compass08.sivers.k-.dz',
                    'compass16.sivers.h+.1<z<2.dpt','compass16.sivers.h-.1<z<2.dpt',
                    'compass16.sivers.h+.2<z.dpt' ,'compass16.sivers.h-.2<z.dpt',
                    'compass16.sivers.h+.1<z<2.dz','compass16.sivers.h-.1<z<2.dz',
                    'compass16.sivers.h+.2<z.dz' ,'compass16.sivers.h-.2<z.dz',
                    'compass16.sivers.h+.1<z<2.dx','compass16.sivers.h-.1<z<2.dx',
                    'compass16.sivers.h+.2<z.dx' ,'compass16.sivers.h-.2<z.dx',
                    'compass23.sivers.h+.dpt', 'compass23.sivers.h-.dpt',
                    'compass23.sivers.h+.dx', 'compass23.sivers.h-.dx',
                    'compass23.sivers.h+.dz', 'compass23.sivers.h-.dz',
                    'hermes3D.sivers.pi+','hermes3D.sivers.pi-',
                    'hermes3D.sivers.k+','hermes3D.sivers.k-',
                    'jlab.sivers.pi+','jlab.sivers.pi-','jlab.sivers.k+','jlab.sivers.k-'
                    ])

setSivers=theDataS.cut(cutFunc_TMD_SIDIS) 
setSivers.prepare()

print(setSivers)

weights_Sivers = Cerynia.harpyInterface.compute_weight(setSivers, method="central")

#%%
### Loading the WGT data set
theDataW=loadData([
                      'hermes3D.wgt.pi+','hermes3D.wgt.pi-',
                      'hermes3D.wgt.k+','hermes3D.wgt.k-',
                      'compass16.wgt.h+.2<z.dpt','compass16.wgt.h-.2<z.dpt',
                      'compass16.wgt.h+.2<z.dz','compass16.wgt.h-.2<z.dz',
                      'compass16.wgt.h+.2<z.dx','compass16.wgt.h-.2<z.dx',
                      'JLab6.wgt.pi+','JLab6.wgt.pi-'
                      ])

setALT=theDataW.cut(cutFunc_TMD_SIDIS) 
setALT.prepare()

print(setALT)

weights_wgt      = Cerynia.harpyInterface.compute_weight(setALT, method="central")

#%%
setDY=loadData(['star26.sivers.W-.dy', 'star26.sivers.W+.dy','star23.sivers.Z'])
setDY.prepare()
weights_dy      = Cerynia.harpyInterface.compute_weight(setDY)
print(setDY)
#%%
Cerynia.harpyInterface.print_chi2_table(setD2,sys_shift=False)
Cerynia.harpyInterface.print_chi2_table(setG2,sys_shift=False)

Cerynia.harpyInterface.print_chi2_table(setSivers,sys_shift=False,method="central",weights=weights_Sivers)
Cerynia.harpyInterface.print_chi2_table(setALT,sys_shift=False,method="central",weights=weights_wgt)

#Cerynia.harpyInterface.print_chi2_table(setDY,sys_shift=False,weights=weights_dy)

#%%
#######################################
# Minimisation
#######################################
import time

totN=setD2.numberOfPoints+setG2.numberOfPoints+setSivers.numberOfPoints+setALT.numberOfPoints

lastChi2=[None,None,None,None] #ccD2, ccG2, ccSivers, ccWGT of the most recent chi2(x) call

def chi2(x):

    startT=time.time()
    harpy.setNPparameters_tw3(x[0:24])
    harpy.UpdateTables(1.0, 105.0)
    print('np set =['+", ".join(["{:8.3f}".format(i) for i in x])+"]")

    X1=Cerynia.harpyInterface.xsec(setD2)
    X2=Cerynia.harpyInterface.xsec(setG2)
    X3=Cerynia.harpyInterface.xsec(setSivers,method="central",weights=weights_Sivers)
    X5=Cerynia.harpyInterface.xsec(setALT,method="central",weights=weights_wgt)

    ccD2,cc3=setD2.chi2(X1)
    ccG2,cc3=setG2.chi2(X2)
    ccSivers,cc3=setSivers.chi2(X3)
    ccWGT,cc3=setALT.chi2(X5)

    lastChi2[0]=ccD2
    lastChi2[1]=ccG2
    lastChi2[2]=ccSivers
    lastChi2[3]=ccWGT

    #chiTOTAL=(ccD2/setD2.numberOfPoints+
    #          (ccG2/setG2.numberOfPoints)+
    #          (ccSivers/setSivers.numberOfPoints)+
    #          (ccWGT/setALT.numberOfPoints))*totN
    chiTOTAL=ccD2+ccG2+ccSivers+ccWGT
    
    endT=time.time()
    print(':->    ',"{:.4f}".format(chiTOTAL/totN),"    = ("
          "{:.2f}".format(ccD2/setD2.numberOfPoints),
          " + ","{:.2f}".format(ccG2/setG2.numberOfPoints),
          " + ","{:.2f}".format(ccSivers/setSivers.numberOfPoints),       
          " + ","{:.2f}".format(ccWGT/setALT.numberOfPoints),
          ")    time=",endT-startT)
    return chiTOTAL

#%%
from iminuit import Minuit

#---- PDFbias-like row (0.083931)
initialValues=(8.36294, 1.65213, 8.34495, -1.70699,
               1.75156, 7.61401, 6.16115, 1.63741,
               2.37191, 7.28985,-1.72824,-5.57106,
               -6.26536,-2.62078,-2.33708,-16.3945,
               1.94687,10.1587,7.30857,7.32376,
               6.55848,-2.90664,5.91184,4.16807)


initialErrors=(0.1, 0.1, 0.1, 0.1,
                .1, .1, .1, .1, 
                .1, .1, 
                .1, .1, .1, .1, 
                .1, .1,  
                .1, .1, .1, .1, 
                .1, .1,  
                .1, .1)


searchLimits=((1.,10.),(0.1,10.), (1.,10.) ,(-10.,0.95),
              (-50.,50.), (-50.,50.), (-50.,50.),(-50.,50.),
              (-50.,50.), (-50.,50.), 
              (-50.,50.), (-50.,50.), (-50.,50.),(-50.,50.),
              (-50.,50.), (-50.,50.), 
              (-50.,50.), (-50.,50.), (-50.,50.),(-50.,50.),
              (-50.,50.), (-50.,50.), 
              (-50.,50.), (-50.,50.))
              
# True= FIX
parametersToMinimize=(False, False,False,False,
                      False, False,False,False,
                      False, False,
                      False, False,False,False,
                      False, False,
                      False, False,False,False,
                      False, False,
                      False, False)

#Default: None. If set to None, Minuit assumes the cost function is computed in double precision. 
#If the precision of the cost function is lower (because it computes in single precision, for example) 
#set this to some multiple of the smallest relative change of a parameter that still changes the function.
precisionToMinuit=0.0001

# The convergence is detected when edm < edm_max, where edm_max is calculated as
# Migrad: edm_max = 0.002 * tol * errordef (errordef=1. by default)
# Users can set tol (default: 0.1) to a different value to either speed up convergence
### AV: This gives chi2 good up to 4 digits, if multiply it by N chi2/N is good up to 4 digits
tolToMinuit=0.1*totN


#%%
def minimizeAndSave(L1,L2):
    
    print("---------",L1,L2,"---------")
    
    harpy.setNPparameters_SiversTMDPDF([L1,0])
    harpy.setNPparameters_wgtTMDPDF([L2,0])
    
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

    Cerynia.harpyInterface.print_chi2_table(setD2,sys_shift=False)
    Cerynia.harpyInterface.print_chi2_table(setG2,sys_shift=False)
    Cerynia.harpyInterface.print_chi2_table(setSivers,sys_shift=False,method="central",weights=weights_Sivers)
    Cerynia.harpyInterface.print_chi2_table(setALT,sys_shift=False,method="central",weights=weights_wgt)

    print([round(x,1 if x >100 else 4 if x>1 else 6) for x in list(m.values)])
    print(" ")

    with open(ResFile, "a", newline="") as f:
        csv.writer(f).writerow([L1, L2] + list(m.values) + lastChi2)

#%%
lambda1=0.5
lambda2=0.5 
dL=0.05

for i in range(1):
    for j in range(1):
        print("---------",i,"+",j,"---------")
        
        minimizeAndSave(lambda1+i*dL,lambda2+j*dL)
