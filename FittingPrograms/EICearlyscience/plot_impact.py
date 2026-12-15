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

ResFile=MAIN_DIR+"/LOGS/fitResult_P_clean.csv"
#ResFile=MAIN_DIR+"/LOGS/fitResult_clean.csv"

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
#harpy.UpdateTables(1.0, 105.0)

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
#######################################
# Reading the NP parameters from LOGS
#######################################
### Each line of fitResult.csv = [24 tw3 parameters, Sivers parameter, chi2]
### The last column (chi2) is ignored (it is empty in the current logs)

def readNPsets(fileName):
    NPsets=[]
    with open(fileName, newline="") as f:
        for row in csv.reader(f):
            if len(row)==0:
                continue
            NPsets.append([float(v) for v in row])
    return NPsets

NPsets=readNPsets(ResFile)
print("Loaded",len(NPsets),"NP sets from",ResFile)

#%%
def setNP(i):
    x=NPsets[i]
    harpy.setNPparameters_tw3(x[:-1])
    harpy.setNPparameters_SiversTMDPDF([x[-1],0.])
    harpy.UpdateTables(1.0, 105.0)

setNP(0)

#%%
#path_to_saveTMD="/data/WorkingFiles/TMD/EIC/EarlyScience/RESULTS/Sivers_fit_complete/"
path_to_saveTMD="/data/WorkingFiles/TMD/EIC/EarlyScience/RESULTS/Sivers_fit_P/"
xList=[0.005*i+0.01 for i in range(18)]+[0.02*i+0.1 for i in range(46)]
qListD2=[0.1+10**(i*0.1) for i in range(21)]
bList=[0.01]+[0.05+i*0.05 for i in range(40)]+[2.2+i*0.2 for i in range(15)]
toSave=[]

fNAMESqs=["u","d","s","g","uB","dB","sB"]
fNUMqs=[2,1,3,0,-2,-1,-3]

fNAMESwgt=["u","d","s","uB","dB","sB"]
fNUMwgt=[2,1,3,-2,-1,-3]

QNAMES=["2GeV","4GeV","10GeV"]
QNUM=[2.,4.,10.]

xBList=[0.05,0.1,0.2,0.3,0.4]
xBNAMES=["x005","x01","x02","x03"]

for path_to_save in [path_to_saveTMD]:
    
    
    for j in range(len(QNAMES)):        
        
        for i in range(len(fNAMESqs)):
            with open(path_to_save+"QS_"+QNAMES[j]+"_"+fNAMESqs[i]+".dat", 'w') as file:
                file.write(', '.join("{:.8f}".format(item) for item in xList)+'\n')
                
        for i in range(len(fNAMESwgt)):
            with open(path_to_save+"wgt_"+QNAMES[j]+"_"+fNAMESwgt[i]+".dat", 'w') as file:
                file.write(', '.join("{:.8f}".format(item) for item in xList)+'\n')
                
        for i in range(len(fNAMESqs)):
            for ix in range(len(xBNAMES)):        
                with open(path_to_saveTMD+"f1T_"+QNAMES[j]+"_"+xBNAMES[ix]+"_"+fNAMESqs[i]+".dat", 'w') as file:
                    file.write(', '.join("{:.8f}".format(item) for item in bList)+'\n')           
                
#%%
path_to_save=path_to_saveTMD

for k in range(109):
    print(k,"/",109)
    setNP(k)
    
    
    for j in range(len(QNAMES)):        
                
        for i in range(len(fNAMESqs)):    
            
            if fNUMqs[i]>0:                
                res=[harpy.get_PDF_tw3(-x, 0., QNUM[j], int(numpy.abs(fNUMqs[i]))) for x in xList]
            elif fNUMqs[i]<0:
                res=[harpy.get_PDF_tw3(+x, 0., QNUM[j], int(numpy.abs(fNUMqs[i]))) for x in xList]
            else:
                res=[harpy.get_PDF_tw3(x, 0., QNUM[j], 0) for x in xList]
                
            with open(path_to_save+"QS_"+QNAMES[j]+"_"+fNAMESqs[i]+".dat", 'a') as file:
                file.write(', '.join("{:.8f}".format(item) for item in res)+'\n')
                
        for i in range(len(fNAMESwgt)):              
            
            res=[harpy.get_WGT(x, QNUM[j])[5+fNUMwgt[i]] for x in xList]
                
            with open(path_to_save+"wgt_"+QNAMES[j]+"_"+fNAMESwgt[i]+".dat", 'a') as file:
                file.write(', '.join("{:.8f}".format(item) for item in res)+'\n')
        
        for i in range(len(fNAMESqs)):
            for ix in range(len(xBNAMES)):  
                res=[harpy.get_SiversTMDPDF(xBList[ix],b,1,mu=QNUM[j])[5+fNUMqs[i]] for b in bList]
                with open(path_to_save+"f1T_"+QNAMES[j]+"_"+xBNAMES[ix]+"_"+fNAMESqs[i]+".dat", 'a') as file:
                    file.write(', '.join("{:.8f}".format(item) for item in res)+'\n')
        #sys.exit()