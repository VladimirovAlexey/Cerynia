#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Overnight queue 2026-12-20 (ART25r widths + mixProfile b-shape), run one after another.
Successor of run_variants.py (weekend queue t23-t64), which is kept unchanged.

Model (artemide uTMDPDF_model.f90, rebuilt 2026-12-20 15:10):
  u l1/l2, d l3/l4, ubar l1/l5, dbar l3/l6, sea l7/l8 (w = ls(1-x) + lL x), l9 unused,
  F = (1-a2) cosh(w b/sqrt(p))^-p + a2 exp(-(w b)^2/2), p = l10, a2 = l11, l12 unused.
Full parameter vector (16):
  x0 B_NP, x1 c0, x2 c1, x3 D_inf | x4 l1, x5 l2, x6 l3, x7 l4, x8 l5, x9 l6, x10 l7, x11 l8,
  x12 l9 (unused), x13 p, x14 a2, x15 l12 (unused)

For each variant a copy of DY_only_fit.py is made (DY_only_fit.py itself is not modified):
  - logFile is Logs/DY_only_calls_<stamp>_<name>.csv,
  - block PARAMS before the active "scale=" line: the cut factory, the start (read at run
    time from the result file of the parent run, see CHAINING), free/fixed, data/cut changes;
    after the active scale line the scale is replaced by the chained one,
  - block RESULT at the end: chi2 of the minimum on the standard set (delta<0.25, par=0.5,
    full main list) and on the core set (delta<0.15), and the result file
    Logs/result_<stamp>_<name>.json (minimum, scale_full of its scale check, free mask, chi2's).
CHAINING: a run starts from the minimum and scale-check scales of the first existing result
  file in its parent list (e.g. t71 <- t70, else t65). Parameters free in the run but fixed in
  the parent get DEFAULT_SCALE. With no parent (t65) the start and scales of DY_only_fit.py are used.
Before anything runs: all copies, the t18 check and the C0 diagnostic are made and parsed.
Step 0 (t18 check): one chi2 evaluation at the t18 point; the queue stops if it is not 669.91 +- 0.5.
A failed fit does not stop the queue; a hanging run is killed after its time limit.

Start (survives closing the terminal / logging out):
  cd /data/arTeMiDe_Repository/Cerynia/FittingPrograms/KPC27 && nohup python3 -u run_night.py > Logs/run_night.out 2>&1 &
Only make and check the copies (nothing runs, copies are deleted afterwards):
  python3 run_night.py --check
Progress:
  cat Logs/run_night.out
"""
import os, sys, ast, time, json, subprocess, shutil

HERE = os.path.dirname(os.path.abspath(__file__))
MAIN = "DY_only_fit.py"

### t18 point in the new slot order (B_NP = 1.5, p = 1, a2 = 0); chi2 = 669.91 on the main list
T18_POINT = [1.5, 0.06311, 0.023511, 0.215817,
             0.655425, 0.309129, 0.601681, 5.596, 44.6743, 0.795884, 0.035469, 6.855, 0.0, 1.0, 0.0, 0.04]
T18_CHI2, T18_TOL = 669.91, 0.5

### scales for parameters that are free in a run but were fixed in its parent
### (= the scale line of DY_only_fit.py; x0 from the t24 scale check, p and a2 set here)
DEFAULT_SCALE = [0.15, 0.02, 0.01, 0.16, 0.38, 1.26, 0.32, 8.5, 10, 1.35, 0.07, 10, 1, 0.5, 0.3, 1]

DIRS = '["DataLib/DY/","DataLib/DY_W/","DataLib/DY_angular/"]'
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
CAND_LIST = ["A7-00y10", "A7-10y20", "A7-20y24",
             'A8-00y04', 'A8-04y08', 'A8-08y12', 'A8-12y16', 'A8-16y20', 'A8-20y24',
             'A7_W-electron', 'A7_W-muon', 'A13-norm', 'E537-dxF']
### fixed target for the split cut (AV 2026-12-20: PHE200 included); point ids start with the set name
FT_PREFIX = ('E288', 'E605', 'E772', 'E537', 'PHE200')

### ---------------------------------------------------------------------------
### code inserted into every copy
### ---------------------------------------------------------------------------
### the cutFuncDY of DY_only_fit.py with delta_max split into fixed target / collider and par free;
### _cut_factory(0.25, 0.25, 0.5) is the standard cut
CUTLIB = '''
#### run_night.py: cut factory (standard cut = _cut_factory(0.25, 0.25, 0.5))
FT_PREFIX = %r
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
''' % (FT_PREFIX,)

def CHAIN(stamp, parents):
    return f'''
#### run_night.py: start from the parent result (first existing of {parents})
import json as _json
_par = None
for _n in {parents!r}:
    _fn = THIS_DIR + "/Logs/result_{stamp}_" + _n + ".json"
    if os.path.isfile(_fn):
        _par = _json.load(open(_fn))
        print("run_night: start from", _n, " chi2 =", _par["chi2"])
        break
_DEFAULT_SCALE = numpy.array({DEFAULT_SCALE!r}, dtype=float)
if _par is not None:
    initialValues = list(_par["x_min"])
    _sc = numpy.array(_par["scale_full"], dtype=float)
    _parfree = numpy.array(_par["free"], dtype=bool)
else:
    if {bool(parents)!r}:
        print("run_night: WARNING no parent result found, start from DY_only_fit.py values")
    initialValues = list(initialValues)
    _sc = _DEFAULT_SCALE.copy()
    _parfree = numpy.zeros(16, dtype=bool)
paramToMin = numpy.array(paramToMin).copy()
'''

def free(*idx):
    return "".join(f"paramToMin[{i}]=True\n" for i in idx)

def cutv(dFT, dColl, par=0.5):
    return (f"_cutv=_cut_factory({dFT}, {dColl}, {par})\n"
            "setDY=theData.cut(_cutv)\nsetDY.prepare()\n"
            "setDY_candidates=theData_candidates.cut(_cutv)\nsetDY_candidates.prepare()\n"
            f"print('run_night: cut dFT={dFT} dColl={dColl} par={par}')\n"
            "print(setDY)\nprint(setDY_candidates)\n")

def data(fit_list, cand_list):
    return (f"setDY=loadData({fit_list!r},{DIRS}).cut(cutFuncDY)\nsetDY.prepare()\n"
            f"setDY_candidates=loadData({cand_list!r},{DIRS}).cut(cutFuncDY)\nsetDY_candidates.prepare()\n"
            "print(setDY)\nprint(setDY_candidates)\n")

PARAMS_TAIL = '''
for _i in range(16):                      # free here but fixed in the parent: default scale
    if paramToMin[_i] and not _parfree[_i]:
        _sc[_i] = _DEFAULT_SCALE[_i]
searchLimits=tuple(searchLimits)
print('run_night: initialValues =', initialValues)
print('run_night: free =', [i for i in range(len(paramToMin)) if paramToMin[i]])
'''

def RESULT(stamp, name):
    return f'''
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
    print(f"run_night: {{_label}}: chi2 = {{_c:.3f}}   N = {{_n}}   chi2/N = {{_c/_n:.4f}}")
    return _c, _n
_std=theData.cut(_cut_factory(0.25, 0.25, 0.5)); _std.prepare()
print("run_night: standard set (main list, delta<0.25, par=0.5) at this minimum")
Cerynia.harpyInterface.print_chi2_table(_std,sys_shift=True)
_c_std, _n_std = _eval(_std, "standard set")
_core=theData.cut(_cut_factory(0.15, 0.15, 0.5)); _core.prepare()
_c_core, _n_core = _eval(_core, "core set (delta<0.15)")
_res=dict(name="{name}", chi2=float(soln.obj), N=int(totN), flag=int(soln.flag), calls=int(soln.nf),
          x_min=[float(v) for v in x_min], scale_full=[float(v) for v in scale_full_new],
          free=[bool(v) for v in paramToMin], chi2_std=float(_c_std), N_std=int(_n_std),
          chi2_core=float(_c_core), N_core=int(_n_core))
_json.dump(_res, open(THIS_DIR+"/Logs/result_{stamp}_{name}.json","w"), indent=1)
print("run_night: result written", _res)
'''

### ---------------------------------------------------------------------------
### step scripts: t18 check and C0 band diagnostic (they reuse the data part of DY_only_fit.py)
### ---------------------------------------------------------------------------
HEAD_END = "print(setDY_excluded)"

def head_of(src):
    if src.count(HEAD_END) != 1:
        raise RuntimeError(f"{HEAD_END!r} found {src.count(HEAD_END)} times in {MAIN}")
    return src[:src.index(HEAD_END)]

def CHECK_SCRIPT(head):
    return head + f'''
#### run_night.py: t18 check (one chi2 evaluation)
_x={T18_POINT!r}
harpy.setNPparameters_TMDR(_x[0:4]); harpy.setNPparameters_uTMDPDF(_x[4:16])
Cerynia.harpyInterface.print_chi2_table(setDY,sys_shift=True)
_c,_=setDY.chi2(Cerynia.harpyInterface.xsec(setDY))
print("run_night CHECK: chi2 at the t18 point =", _c, " expected {T18_CHI2} +- {T18_TOL}")
sys.exit(0 if abs(_c-{T18_CHI2})<{T18_TOL} else 3)
'''

def C0_SCRIPT(head, stamp):
    return head + CUTLIB + f'''
#### run_night.py: C0 band diagnostic at the t65 minimum (no fit)
import json as _json
_fn=THIS_DIR+"/Logs/result_{stamp}_t65_A1_B12.json"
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
bands={{g:[[0,0.] for _ in range(len(EDGES)-1)] for g in ("FT","coll")}}
penal={{"FT":0.,"coll":0.}}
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
    print(f"   {{EDGES[j]:.3f}}-{{EDGES[j+1]:.3f}}  | {{a[0]:5d}} {{a[1]:9.2f}} {{(a[1]/a[0] if a[0] else 0):7.3f}} | {{c[0]:5d}} {{c[1]:9.2f}} {{(c[1]/c[0] if c[0] else 0):7.3f}}")
print(f"   nuisance penalties: FT {{penal['FT']:.2f}}, coll {{penal['coll']:.2f}}")
worst.sort(reverse=True)
print("C0: largest pull^2 at delta >= 0.15 (pull2, id, delta, qT, Q, uncorr rel. err)")
for w in worst[:30]:
    print("   %8.2f  %-28s  %.3f  %6.2f  %7.2f  %.4f" % w)
'''

### ---------------------------------------------------------------------------
### the queue: (t, tag, parents, PARAMS code, hours); "C0" is the diagnostic step
### ---------------------------------------------------------------------------
def V(t, tag, parents=(), params="", hours=3):
    return dict(t=t, tag=tag, parents=list(parents), params=params, hours=hours)

NO_A8 = [n for n in MAIN_LIST if n != 'A8_full_dy']
QUEUE = [
    ### A. B_NP (A1 = DY_only_fit.py as it is: B_NP = 1.2 fixed, start t18 widths/kernel)
    V(65, "A1_B12"),
    V(66, "A2_bnpfree",  ["t65_A1_B12"], free(0)),
    ### B. large-b shape, B_NP = 1.2
    V(67, "B1_pfree",    ["t65_A1_B12"], free(13)),
    V(68, "B2_a2free",   ["t65_A1_B12"], free(14)),
    V(69, "B3_p_a2",     ["t65_A1_B12"], free(13, 14)),
    "C0",
    ### C. cut study: fixed-target delta scan (collider at 0.25), chained outward from t65
    V(70, "cFT0225",     ["t65_A1_B12"], cutv(0.225, 0.25)),
    V(71, "cFT0200",     ["t70_cFT0225", "t65_A1_B12"], cutv(0.2, 0.25)),
    V(72, "cFT0175",     ["t71_cFT0200", "t70_cFT0225", "t65_A1_B12"], cutv(0.175, 0.25)),
    V(73, "cFT0150",     ["t72_cFT0175", "t71_cFT0200", "t70_cFT0225", "t65_A1_B12"], cutv(0.15, 0.25)),
    V(74, "cFT0275",     ["t65_A1_B12"], cutv(0.275, 0.25)),
    ###    collider delta scan (fixed target at 0.25)
    V(75, "cColl0200",   ["t65_A1_B12"], cutv(0.25, 0.2)),
    V(76, "cColl0150",   ["t75_cColl0200", "t65_A1_B12"], cutv(0.25, 0.15)),
    ###    without A8_full_dy; precision condition par
    V(77, "noA8",        ["t65_A1_B12"], data(NO_A8, CAND_LIST)),
    V(78, "par025",      ["t65_A1_B12"], cutv(0.25, 0.25, 0.25)),
    V(79, "par100",      ["t65_A1_B12"], cutv(0.25, 0.25, 1.0)),
]

### ---------------------------------------------------------------------------
ANCHOR_PARAMS = "\nscale=numpy.array("
ANCHOR_LOG    = '\nlogFile=THIS_DIR+"/Logs/DY_only_calls.csv"'
ANCHOR_END    = 'print("\\n".join(lines))'          # last line of the scale check

def make_copy(src, v, stamp):
    name = f"t{v['t']}_{v['tag']}"
    for a in (ANCHOR_PARAMS, ANCHOR_LOG, ANCHOR_END):
        if src.count(a) != 1:
            raise RuntimeError(f"{name}: anchor {a.strip()!r} found {src.count(a)} times in {MAIN}")
    s = src.replace(ANCHOR_LOG, f'\nlogFile=THIS_DIR+"/Logs/DY_only_calls_{stamp}_{name}.csv"')
    head = (f"\n#### run_night.py: {name}\n" + CUTLIB + CHAIN(stamp, v["parents"])
            + v["params"] + PARAMS_TAIL)
    s = s.replace(ANCHOR_PARAMS, head + ANCHOR_PARAMS)
    k = s.index(ANCHOR_PARAMS) + 1
    e = s.index("\n", k)                                     # end of the active scale= line
    s = s[:e] + "\nscale=_sc[paramToMin]   # run_night.py: chained scales" + s[e:]
    s = s + "\n" + RESULT(stamp, name)
    ast.parse(s)
    return name, s

def run(fn, out, hours):
    with open(out, "w") as fo:
        try:
            return subprocess.run(["python3", "-u", os.path.join(HERE, fn)], stdout=fo,
                                  stderr=subprocess.STDOUT, timeout=hours*3600).returncode
        except subprocess.TimeoutExpired:
            print(f"    time limit {hours} h reached, run killed", flush=True)
            return "timeout"

def summary(stamp):
    print("=== summary (result files)", flush=True)
    print(f"   {'run':16s} {'chi2':>8s} {'N':>4s} {'chi2/N':>7s} {'std':>8s} {'core':>8s} {'Ncore':>5s}"
          f" {'B_NP':>6s} {'c0':>7s} {'c1':>7s} {'Dinf':>6s} {'p':>5s} {'a2':>5s} flag")
    for v in QUEUE:
        if v == "C0":
            continue
        name = f"t{v['t']}_{v['tag']}"
        fn = f"Logs/result_{stamp}_{name}.json"
        if not os.path.isfile(fn):
            print(f"   {name:16s} -- no result --")
            continue
        r = json.load(open(fn)); x = r["x_min"]
        print(f"   {name:16s} {r['chi2']:8.2f} {r['N']:4d} {r['chi2']/r['N']:7.4f} {r['chi2_std']:8.2f}"
              f" {r['chi2_core']:8.2f} {r['N_core']:5d} {x[0]:6.3f} {x[1]:7.4f} {x[2]:7.4f} {x[3]:6.3f}"
              f" {x[13]:5.2f} {x[14]:5.2f} {r['flag']}")

def main():
    check = "--check" in sys.argv
    os.chdir(HERE)
    if len(T18_POINT) != 16 or len(DEFAULT_SCALE) != 16:
        sys.exit("vectors must have 16 entries")
    src = open(MAIN).read()
    stamp = time.strftime("%Y%m%d_%H%M")
    head = head_of(src)

    ### 1) make all scripts first (and check them) before running anything
    steps = []
    s = CHECK_SCRIPT(head); ast.parse(s)
    fn = f"_run_{stamp}_t18check.py"; open(fn, "w").write(s); steps.append(("check", "t18check", fn, 0.5))
    for v in QUEUE:
        if v == "C0":
            s = C0_SCRIPT(head, stamp); ast.parse(s)
            fn = f"_run_{stamp}_C0_bands.py"; open(fn, "w").write(s); steps.append(("C0", "C0_bands", fn, 0.5))
            continue
        name, s = make_copy(src, v, stamp)
        fn = f"_run_{stamp}_{name}.py"; open(fn, "w").write(s); steps.append(("fit", name, fn, v["hours"]))
    print(f"=== {len(steps)} scripts made and parsed:", ", ".join(n for _, n, _, _ in steps), flush=True)
    if check:
        for _, _, fn, _ in steps:
            os.remove(fn)
        print("=== --check: scripts removed, nothing was run")
        return

    ### 2) run them one by one
    for kind, name, fn, hours in steps:
        out = f"Logs/DY_only_out_{stamp}_{name}.txt"
        print(f"=== {time.strftime('%F %T')} start {name} -> {out}", flush=True)
        rc = run(fn, out, hours)
        print(f"=== {time.strftime('%F %T')} end   {name} (exit code {rc})", flush=True)
        shutil.move(fn, os.path.join("Logs", fn))             # keep the exact script that was run
        if kind == "check" and rc != 0:
            for _, _, f2, _ in steps[1:]:
                shutil.move(f2, os.path.join("Logs", f2))
            sys.exit(f"=== t18 check FAILED (exit {rc}): queue stopped, see {out}")
    summary(stamp)
    print(f"=== all done {time.strftime('%F %T')}", flush=True)

if __name__ == "__main__":
    main()
