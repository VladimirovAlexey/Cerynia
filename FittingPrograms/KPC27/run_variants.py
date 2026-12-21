#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Weekend queue of DY_only_fit.py variants (KPC27 fNP model), run one after another.

For each variant a copy of DY_only_fit.py is made; DY_only_fit.py itself is not modified,
so later edits of it do not affect the queued runs. In each copy:
  - harpy.initialize(...) uses the variant's INI,
  - logFile is Logs/DY_only_calls_<stamp>_<tag>.csv,
  - block PARAMS is inserted before the active "scale=" line: start values, fixed/free,
    limits, data-set changes, PDF replica,
  - block TIES is inserted before "u0 = x0_full...": to_full is wrapped so that tied
    parameters (fixed in paramToMin) follow their partner at every call,
  - block APPEND is added at the end (only the iMinuit check).
All copies are made and checked (anchors found, copy parses) BEFORE anything runs.
A failed run does not stop the queue; a hanging run is killed after its time limit.

Start (survives closing the terminal / logging out):
  cd /data/arTeMiDe_Repository/Cerynia/FittingPrograms/KPC27 && nohup python3 -u run_variants.py > Logs/run_variants.out 2>&1 &
Only make and check the copies (nothing runs, copies are deleted afterwards):
  python3 run_variants.py --check
Progress:
  cat Logs/run_variants.out

Full parameter vector (16):
  x0 B_NP, x1 c0, x2 c1, x3 D_inf | x4 l1 (u,ubar small-x), x5 l2 (u mid), x6 l3 (d,dbar small-x),
  x7 l4 (d mid), x8 l5 (ubar mid), x9 l6 (dbar mid), x10 l7 (sea small-x), x11 l8 (sea mid),
  x12 l9 (common large-x), x13 p (cosh^-p shape), x14 l11, x15 l12 (unused for the proton)
"""
import os, sys, ast, time, subprocess, shutil

HERE = os.path.dirname(os.path.abspath(__file__))
MAIN = "DY_only_fit.py"

### ---------------------------------------------------------------------------
### START POINT: the t22 minimum (KPC27 fNP, p = 1). FILL IN before starting.
### The queue refuses to run while this is None.
START_T22 = [1.5, 0.0564226, 0.0244435, 0.238069, 0.790568, 0.0001, 0.664768, 8.55229, 44.4651, 1.35011, 0.0322029, 5.57384, 1.01559, 1, 0, 0.04]
### scales from the t22 scale check (14:54:41); they replace the scale line of DY_only_fit.py in every copy
SCALE_T22 = [1, 0.01881, 0.009304, 0.1677, 0.3422, 1.425, 0.3363, 10, 10, 1.658, 0.06034, 10, 1.562, 1, 1, 1]
### ---------------------------------------------------------------------------

### start matched to t17 (small-kernel valley), same matching as for t22
START_T17 = [1.5, 0.064298, 0.037347, 0.05678,
             0.7304, 1.4682, 0.6101, 10.599, 54.0023, 2.2232, 1.0542, 0.5347, 0.5273, 1.0, 0.0, 0.04]

INI_KPC = "ART25_DY_KPC.atmde"
INI_LP  = "ART25_main.atmde"
DIRS    = '["DataLib/DY/","DataLib/DY_W/","DataLib/DY_angular/"]'

MAIN_LIST = ['CDF1', 'CDF2', 'D01', 'D02', 'D02m',
             'A8-46Q66', 'A8-116Q150', 'A8_full_dy',
             'CMS7', 'CMS8',
             'CMS13-00y04', 'CMS13-04y08', 'CMS13-08y12', 'CMS13-12y16', 'CMS13-16y24',
             'CMS13_dQ_106to170', 'CMS13_dQ_170to350', 'CMS13_dQ_350to1000',
             'LHCb7', 'LHCb8', 'LHCb13_dy', 'LHCb5',
             'PHE200', 'STAR510',
             'E288-200', 'E288-300', 'E288-400',
             'E772', 'E605', 'E537-dQ',
             'A7_W-combined', 'CMS8_W-electron', 'CMS8_W-muon']
LOWQ = ['PHE200', 'E288-200', 'E288-300', 'E288-400', 'E772', 'E605', 'E537-dQ']
CAND_LIST = ["A7-00y10", "A7-10y20", "A7-20y24",
             'A8-00y04', 'A8-04y08', 'A8-08y12', 'A8-12y16', 'A8-16y20', 'A8-20y24',
             'A7_W-electron', 'A7_W-muon', 'A13-norm', 'E537-dxF']

### ---------------------------------------------------------------------------
### helpers that produce the inserted code
### ---------------------------------------------------------------------------
def free(*idx):        # make parameters free
    return "".join(f"paramToMin[{i}]=True\n" for i in idx)

def fix(**vals):       # fix parameters at values: fix(x3=0.06)
    out = ""
    for k, v in vals.items():
        i = int(k[1:])
        out += f"paramToMin[{i}]=False\ninitialValues[{i}]={v}\n"
    return out

def limits(**lims):    # limits(x13=(0.25,30.))
    out = "searchLimits=list(searchLimits)\n"
    for k, v in lims.items():
        out += f"searchLimits[{int(k[1:])}]={v}\n"
    return out

def ties(*pairs):      # ties((6,4),(10,4)): x6=x4, x10=x4 ; the tied ones are fixed
    fixs = "".join(f"paramToMin[{a}]=False\n" for a, b in pairs)
    body = "".join(f"    x[{a}]=x[{b}]\n" for a, b in pairs)
    wrap = ("_to_full_untied=to_full\n"
            "def to_full(u):\n"
            "    x=_to_full_untied(u)\n" + body + "    return x\n")
    return fixs, wrap

def data(fit_list, cand_list):
    return (f"setDY=loadData({fit_list!r},{DIRS}).cut(cutFuncDY)\nsetDY.prepare()\n"
            f"setDY_candidates=loadData({cand_list!r},{DIRS}).cut(cutFuncDY)\nsetDY_candidates.prepare()\n"
            "print(setDY)\nprint(setDY_candidates)\n")

def cut(dmax, errclause):
    """the cutFuncDY of DY_only_fit.py (resonance exclusions unchanged) with delta < dmax;
    errclause=False: pure delta < dmax (no qT<10 / par/err*delta^2 conditions)"""
    keep = (f"((delta<{dmax} and p['qT_avg']<10.) or (delta<{dmax} and par/err*delta**2<1))"
            if errclause else f"(delta<{dmax})")
    return f'''def cutFuncDY_variant(p):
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
    return {keep} , p
setDY=theData.cut(cutFuncDY_variant)
setDY.prepare()
setDY_candidates=theData_candidates.cut(cutFuncDY_variant)
setDY_candidates.prepare()
print(setDY)
print(setDY_candidates)
'''

def replica(n):
    return f"harpy.setPDFreplica({n}, h=1)\nprint('MSHT20_REP replica', {n})\n"

IMINUIT_APPEND = '''
#%%
#######################################
# iMinuit check (run_variants.py): MIGRAD + HESSE from the DFO-LS minimum,
# same residuals, scaling and limits (chi2 = sum r^2, errordef = 1)
#######################################
from iminuit import Minuit
start_run()
startTm=time.time()
def chi2_u(u):
    r=resid_DY(numpy.asarray(u))
    return float(numpy.sum(r**2))
m = Minuit(chi2_u, numpy.array(soln.x, dtype=float))
m.errordef=1
m.limits=list(zip(lo, hi))
m.errors=[0.1]*len(soln.x)
m.tol=0.1*totN
m.strategy=1
m.migrad()
print(m)
m.hesse()
print(m)
print("iMinuit: valid =", m.valid, "  chi2 =", m.fval, "  calls =", nCalls, "  time =", time.time()-startTm)
x_m = to_full(numpy.array(m.values))
err_full = numpy.zeros(len(x_m)); err_full[paramToMin] = numpy.array(m.errors)*scale
print("DFO-LS chi2 =", soln.obj, "   iMinuit chi2 =", m.fval, "   difference =", m.fval-soln.obj)
for i in range(len(x_m)):
    if paramToMin[i]:
        print(f"   x{i:<3d} DFO-LS {x_best[i]:12.6g}   iMinuit {x_m[i]:12.6g} +- {err_full[i]:.4g}   shift/err = {(x_m[i]-x_best[i])/err_full[i] if err_full[i]>0 else float('nan'):+.2f}")
print("iMinuit values = [" + ", ".join(f"{v:.6g}" for v in x_m) + "]")
with open(logFile, "a") as f:
    f.write(f"# --- iMinuit end {time.strftime('%Y-%m-%d %H:%M:%S')}: valid={m.valid}, chi2={m.fval}, calls={nCalls} ---\\n")
    f.write("#   values = [" + ", ".join(f"{v:.6g}" for v in x_m) + "]\\n")
    f.write("#   errors = [" + ", ".join(f"{v:.4g}" for v in err_full) + "]\\n")
harpy.setNPparameters_TMDR(list(x_m[0:4]))
harpy.setNPparameters_uTMDPDF(list(x_m[4:16]))
Cerynia.harpyInterface.print_chi2_table(setFIT,sys_shift=True)
'''

### ---------------------------------------------------------------------------
### the variants: (tNN, tag, INI, start, PARAMS code, TIES code, APPEND code, time limit h)
### ---------------------------------------------------------------------------
TF = (6, 4), (10, 4)                                     # l3=l1, l7=l1
FB = (6, 4), (10, 4), (7, 5), (8, 5), (9, 5), (11, 5)    # flavour-blind

def V(t, tag, ini=INI_KPC, start="T22", params="", tie=None, append="", hours=3):
    tfix, twrap = ties(*tie) if tie else ("", "")
    return dict(t=t, tag=tag, ini=ini, start=start, params=params + tfix, ties=twrap, append=append, hours=hours)

P_LIM = limits(x13=(0.25, 30.))
VARIANTS = [
    ### A. b-shape and B_NP
    V(23, "pfree",        params=free(13) + P_LIM),
    V(24, "bnpfree",      params=free(0)),
    V(25, "LP",           ini=INI_LP),
    V(26, "pbnp",         params=free(0, 13) + P_LIM),
    ### B. flavour ties
    V(27, "ud_mid",       tie=[(7, 5)]),
    V(28, "ubdb_mid",     tie=[(9, 8)]),
    V(29, "qqbar_mid",    tie=[(8, 5), (9, 7)]),
    V(30, "ud_small",     tie=[(6, 4)]),
    V(31, "univ_small",   tie=list(TF)),
    V(32, "flavourblind", tie=list(FB)),
    V(33, "nolargex",     params=fix(x12=0.0001)),
    ### C. kernel and valleys
    V(34, "c1zero",       params=fix(x2=0.0)),
    V(35, "dinf006",      params=fix(x3=0.06)),
    V(36, "dinf012",      params=fix(x3=0.12)),
    V(37, "start_t17",    start="T17"),
    ### D. data sets
    V(38, "collider",     params=data([n for n in MAIN_LIST if n not in LOWQ], CAND_LIST + LOWQ)),
    V(39, "plusA13",      params=data(MAIN_LIST + ['A13-norm'], CAND_LIST)),
    V(40, "pluscand",     params=data(MAIN_LIST + [n for n in CAND_LIST if n != 'E537-dxF'], CAND_LIST)),
    V(63, "cut_pure025",  params=cut(0.25, errclause=False)),   # AV: pure delta<0.25
    V(64, "cut_d020",     params=cut(0.2,  errclause=True)),    # AV: delta<0.2 (rest of the rule kept)
    ### E. PDFs (INIs of the 2026-12-17 PDF scan)
    V(41, "nolargexres",  ini="ART25_DY_KPC_1.atmde"),
    V(42, "pdf_qed",      ini="ART25_DY_KPC_2.atmde"),
    V(43, "pdf_nnpdf",    ini="ART25_DY_KPC_3.atmde"),
    V(44, "pdf_msht_nnpdf", ini="ART25_DY_KPC_4.atmde"),
    V(45, "pdf_ct18",     ini="ART25_DY_KPC_5.atmde"),
    V(46, "pdf_hera",     ini="ART25_DY_KPC_6.atmde"),
    ### F. b-shape profile and LP
    V(47, "p05",          params=fix(x13=0.5)),
    V(48, "p3",           params=fix(x13=3.0)),
    V(49, "p10",          params=fix(x13=10.0)),
    V(50, "LP_pfree",     ini=INI_LP, params=free(13) + P_LIM),
    V(51, "LP_flavourblind", ini=INI_LP, tie=list(FB)),
] + [
    ### G. MSHT20_REP replicas 1-10 (main setup)
    V(51 + n, f"rep{n:02d}", params=replica(n)) for n in range(1, 11)
] + [
    ### H. final minimizer check: DFO-LS (from t22) then iMinuit MIGRAD + HESSE
    V(62, "iminuit", append=IMINUIT_APPEND, hours=6),
]

### ---------------------------------------------------------------------------
ANCHOR_PARAMS = "\nscale=numpy.array("
ANCHOR_TIES   = "\nu0 = x0_full[paramToMin] / scale"
ANCHOR_INIT   = "\nharpy.initialize(path_to_constants)"
ANCHOR_LOG    = '\nlogFile=THIS_DIR+"/Logs/DY_only_calls.csv"'

def make_copy(src, v, stamp, start):
    name = f"t{v['t']}_{v['tag']}"
    for a in (ANCHOR_PARAMS, ANCHOR_TIES, ANCHOR_INIT, ANCHOR_LOG):
        if src.count(a) != 1:
            raise RuntimeError(f"{name}: anchor {a.strip()!r} found {src.count(a)} times in {MAIN}")
    s = src.replace(ANCHOR_LOG, f'\nlogFile=THIS_DIR+"/Logs/DY_only_calls_{stamp}_{name}.csv"')
    s = s.replace(ANCHOR_INIT, f'\nharpy.initialize(THIS_DIR+"/INI/{v["ini"]}")')
    head = (f"\n#### run_variants.py: {name}\n"
            f"initialValues={start!r}\n"
            "paramToMin=numpy.array(paramToMin).copy()\n" + v["params"] +
            "searchLimits=tuple(searchLimits)\n"
            "print('run_variants: initialValues =', initialValues)\n"
            "print('run_variants: free =', [i for i in range(len(paramToMin)) if paramToMin[i]])\n")
    s = s.replace(ANCHOR_PARAMS, head + ANCHOR_PARAMS)
    k = s.index(ANCHOR_PARAMS) + 1
    e = s.index("\n", k)                                    # end of the active scale= line
    s = s[:e] + f"\nscale=numpy.array({SCALE_T22!r})[paramToMin]   # run_variants.py: t22 scale check" + s[e:]
    if v["ties"]:
        s = s.replace(ANCHOR_TIES, "\n#### run_variants.py: ties\n" + v["ties"] + ANCHOR_TIES)
    s = s + v["append"]
    ast.parse(s)
    return name, s

def main():
    check = "--check" in sys.argv
    os.chdir(HERE)
    if START_T22 is None and not check:
        sys.exit("START_T22 is not filled in: put the t22 minimum into run_variants.py first.")
    t22 = START_T22 if START_T22 is not None else [0.0]*16
    if len(t22) != 16 or len(START_T17) != 16 or len(SCALE_T22) != 16:
        sys.exit("start vectors must have 16 entries")
    for v in VARIANTS:
        if not os.path.isfile("INI/" + v["ini"]):
            sys.exit(f"missing INI/{v['ini']}")
    src = open(MAIN).read()
    stamp = time.strftime("%Y%m%d_%H%M")

    ### 1) make all copies first (and check them) before running anything
    runs = []
    for v in VARIANTS:
        start = list(t22) if v["start"] == "T22" else list(START_T17)
        name, s = make_copy(src, v, stamp, start)
        fn = f"_run_{stamp}_{name}.py"
        open(fn, "w").write(s)
        runs.append((v, name, fn))
    print(f"=== {len(runs)} copies made and parsed:", ", ".join(n for _, n, _ in runs), flush=True)
    if check:
        for _, _, fn in runs:
            os.remove(fn)
        print("=== --check: copies removed, nothing was run")
        return

    ### 2) run them one by one
    for v, name, fn in runs:
        out = f"Logs/DY_only_out_{stamp}_{name}.txt"
        print(f"=== {time.strftime('%F %T')} start {name} (INI {v['ini']}) -> {out}", flush=True)
        with open(out, "w") as fo:
            try:
                rc = subprocess.run(["python3", "-u", os.path.join(HERE, fn)], stdout=fo,
                                    stderr=subprocess.STDOUT, timeout=v["hours"]*3600).returncode
            except subprocess.TimeoutExpired:
                rc = "timeout"
                print(f"    time limit {v['hours']} h reached, run killed", flush=True)
        print(f"=== {time.strftime('%F %T')} end   {name} (exit code {rc})", flush=True)
        shutil.move(fn, os.path.join("Logs", fn))          # keep the exact script that was run
    print(f"=== all done {time.strftime('%F %T')}", flush=True)

if __name__ == "__main__":
    main()
