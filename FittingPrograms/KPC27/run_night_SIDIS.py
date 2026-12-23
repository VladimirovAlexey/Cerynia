#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Overnight queue 2026-12-21: first SIDIS fits (Stage 3), run one after another.
Same mechanics as run_night.py (DY queue), which is kept unchanged.

Fit: DY+SIDIS_fit.py with DATA_CONFIGURATION="SIDIS", PDF and CS kernel fixed at t89.
FF model FF-ART25 (artemide uTMDFF_model.f90): F = sech(l_main b/z), F_i = (1 + l_i b^2/z^2) F
Full parameter vector (28):
  x0-x3 TMDR | x4-x15 uTMDPDF (t89, fixed) |
  x16 l1 pi width, x17 l2 pi+ u, x18 l3 pi+ dbar, x19 l4 pi sea,
  x20 l5 K width,  x21 l6 K+ u,  x22 l7 K+ sbar,  x23 l8 K sea,
  x24 l9 pi+ ubar, x25 l10 K+ ubar, x26-x27 l11, l12 (unused)

Queue (AV, 2026-12-21):
  t92 C-widths   COMPASS            l1, l5           from t91
  t93 CH-widths  COMPASS + HERMES   l1, l5           from t91
  t94 H-poly     HERMES             l1-l10 (x16-25)  from t91
  t95 C-poly     COMPASS            l1-l10           from t92 (else t91)
  t96 CH-poly    COMPASS + HERMES   l1-l10           from t93 (else t91)
(t91 = HERMES, l1/l5 only, done by hand: chi2 783.06/192; its point is written as the
 first result file, so all runs chain the same way.)

For each run a copy of DY+SIDIS_fit.py is made (DY+SIDIS_fit.py itself is not modified):
  - logFile is Logs/DY+SIDIS_calls_<stamp>_<name>.csv,
  - the test cells (chi2 tables at the input point) are removed,
  - block PARAMS before the DFO-LS cell: DATA_CONFIGURATION="SIDIS", the SIDIS data of the run
    (setSIDIS), start and scales from the parent result (see CHAINING), free parameters,
  - block MAINLOG after the end-of-fit tables (only if the run does not fit all of HERMES vmsub):
    the HERMES vmsub sets missing from the run's data, F_UU,T (2001) at the best point, printed
    and written into the run's log. (Fixed 2026-12-22: the night of 2026-12-21 redefined setSIDIS
    for the COMPASS-only runs t92/t95, so their logs had no HERMES vmsub 2001 table.)
  - block RESULT at the end: Logs/result_SIDIS_<stamp>_<name>.json (minimum, scale_full of
    its scale check, free mask, chi2, N).
  The end-of-fit tables of DY+SIDIS_fit.py (DY, A, SIDIS, candidates, SIDIS with F_UU,L) are
  written into each run's log as usual.
CHAINING: a run starts from the minimum and scale-check scales of the first existing result
  file in its parent list. Parameters free in the run but fixed in the parent get DEFAULT_SCALE.
Step 0 (t91 check): one chi2 evaluation of HERMES at the t91 point; the queue stops if it is
  not 783.06 +- 0.5.
A failed fit does not stop the queue; a hanging run is killed after its time limit.

Start (survives closing the terminal / logging out):
  cd /data/arTeMiDe_Repository/Cerynia/FittingPrograms/KPC27 && nohup python3 -u run_night_SIDIS.py > Logs/run_night_SIDIS.out 2>&1 &
Only make and check the copies (nothing runs, copies are deleted afterwards):
  python3 run_night_SIDIS.py --check
Progress:
  cat Logs/run_night_SIDIS.out
"""
import os, sys, ast, time, json, subprocess, shutil

HERE = os.path.dirname(os.path.abspath(__file__))
MAIN = "DY+SIDIS_fit.py"
NPAR = 28

### t91 (HERMES, l1/l5 free; DFO-LS 19 calls, flag 0, chi2 783.0558 on 192 points)
T91 = dict(name="t91_H-widths", chi2=783.0558392673639, N=192, flag=0, calls=19,
           x_min=[1.2, 0.0774868, 0.0282233, 0.236881, 0.655258, 0.330587, 0.614791, 5.53932, 44.5678,
                  0.83603, 0.0383789, 7.37422, 0, 1, 0, 0.04,
                  0.104116, 0, 0, 0, 0.129601, 0, 0, 0, 0, 0, 0, 0],
           scale_full=[1]*16 + [0.07177, 1, 1, 1, 0.1784, 1, 1, 1, 1, 1, 1, 1],
           free=[False]*16 + [True, False, False, False, True] + [False]*7)
T91_CHI2, T91_TOL = 783.06, 0.5

### scales for parameters that are free in a run but were fixed in its parent
### (x0-x15 as in DY+SIDIS_fit.py; FF widths 0.5, b^2/z^2 coefficients 0.1)
DEFAULT_SCALE = [1, 0.02062, 0.01133, 0.1566,
                 0.3076, 0.8814, 0.3085, 8.594, 10, 1.288, 0.07402, 10, 1, 1, 1, 1,
                 0.5, 0.1, 0.1, 0.1, 0.5, 0.1, 0.1, 0.1, 0.1, 0.1, 1, 1]

HERMES  = ['hermes3D.p.pi+', 'hermes3D.p.pi-', 'hermes3D.p.k+', 'hermes3D.p.k-',
           'hermes3D.d.pi+', 'hermes3D.d.pi-', 'hermes3D.d.k+', 'hermes3D.d.k-']
COMPASS = ['compass.d.h+', 'compass.d.h-']

WIDTHS = [16, 20]
POLY   = list(range(16, 26))          # l1-l10

def V(t, tag, data, free, parents, hours):
    return dict(t=t, tag=tag, data=data, free=free, parents=parents, hours=hours)

QUEUE = [
    V(92, "C-widths",  COMPASS,          WIDTHS, ["t91_H-widths"], 1.5),
    V(93, "CH-widths", HERMES + COMPASS, WIDTHS, ["t91_H-widths"], 2),
    V(94, "H-poly",    HERMES,           POLY,   ["t91_H-widths"], 3),
    V(95, "C-poly",    COMPASS,          POLY,   ["t92_C-widths", "t91_H-widths"], 4),
    V(96, "CH-poly",   HERMES + COMPASS, POLY,   ["t93_CH-widths", "t91_H-widths"], 5),
]

### ---------------------------------------------------------------------------
ANCHOR_LOG    = 'logFile=THIS_DIR+"/Logs/DY+SIDIS_calls.csv"'
ANCHOR_TESTS  = "#%%\nharpy.setNPparameters_TMDR(inARRAY_TMDR)"     # first test cell
ANCHOR_PARCEL = "#%%\ninARRAY_TMDR="                                # parameter cell
ANCHOR_DFOLS  = "#%%\n#######################################\n# DFO-LS: free parameters and scaling"
ANCHOR_SCALE  = "#%%\n#######################################\n# After a fit: scales at the minimum"  # scale-check cell
ANCHOR_END    = 'print("\\n".join(lines))'                          # last line of the scale check

def check_anchors(src):
    for a in (ANCHOR_LOG, ANCHOR_TESTS, ANCHOR_PARCEL, ANCHOR_DFOLS, ANCHOR_SCALE, ANCHOR_END):
        if src.count(a) != 1:
            raise RuntimeError(f"anchor {a.splitlines()[-1]!r} found {src.count(a)} times in {MAIN}")
    if not (src.index(ANCHOR_TESTS) < src.index(ANCHOR_PARCEL) < src.index(ANCHOR_DFOLS)
            < src.index(ANCHOR_SCALE) < src.index(ANCHOR_END)):
        raise RuntimeError(f"anchors out of order in {MAIN}")

def PARAMS(stamp, v):
    return f'''
#%%
#### run_night_SIDIS.py: t{v['t']}_{v['tag']}
import json as _json
DATA_CONFIGURATION="SIDIS"
setSIDIS=loadData({v['data']!r},["DataLib/unpolSIDIS/"]).cut(cutFuncSIDIS)
setSIDIS.prepare()
print("run_night_SIDIS: SIDIS data of this run")
print(setSIDIS)
_par = None
for _n in {v['parents']!r}:
    _fn = THIS_DIR + "/Logs/result_SIDIS_{stamp}_" + _n + ".json"
    if os.path.isfile(_fn):
        _par = _json.load(open(_fn))
        print("run_night_SIDIS: start from", _n, " chi2 =", _par["chi2"])
        break
if _par is None:
    raise RuntimeError("run_night_SIDIS: no parent result found in {v['parents']!r}")
_DEFAULT_SCALE = numpy.array({DEFAULT_SCALE!r}, dtype=float)
initialValues = list(_par["x_min"])
_sc = numpy.array(_par["scale_full"], dtype=float)
_parfree = numpy.array(_par["free"], dtype=bool)
paramToMin = numpy.zeros({NPAR}, dtype=bool)
paramToMin[{v['free']!r}] = True
for _i in range({NPAR}):                  # free here but fixed in the parent: default scale
    if paramToMin[_i] and not _parfree[_i]:
        _sc[_i] = _DEFAULT_SCALE[_i]
scale = _sc[paramToMin]
print('run_night_SIDIS: initialValues =', initialValues)
print('run_night_SIDIS: free =', [i for i in range({NPAR}) if paramToMin[i]], ' scale =', list(scale))

'''

def MAINLOG(missing):
    ### HERMES vmsub (the main SIDIS list of DY+SIDIS_fit.py) that is not fitted in this run:
    ### F_UU,T table at the best point, so every run's log has it (in the fit table or here)
    return f'''
#%%
#### run_night_SIDIS.py: main-list SIDIS data not fitted in this run, F_UU,T (2001) at the best point
harpy.setNPparameters_TMDR(list(x_best[0:4]))
harpy.setNPparameters_uTMDPDF(list(x_best[4:16]))
harpy.setNPparameters_uTMDFF(list(x_best[16:28]))
setSIDIS_main=loadData({missing!r},["DataLib/unpolSIDIS/"]).cut(cutFuncSIDIS)
setSIDIS_main.prepare()
buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    print("### HERMES vmsub (proc_id 2001 = F_UU,T), not in the fit of this run:")
    Cerynia.harpyInterface.print_chi2_table(setSIDIS_main,sys_shift=True)
print(buf.getvalue(), end="")
with open(logFile, "a") as f:
    f.write(f"# --- run_night_SIDIS: HERMES vmsub not in this fit, at the best point {{time.strftime('%Y-%m-%d %H:%M:%S')}} ---\\n")
    f.write("".join("#   "+l+"\\n" for l in buf.getvalue().splitlines()))

'''

def RESULT(stamp, name):
    return f'''
#%%
#### run_night_SIDIS.py: result file for chained runs
_res=dict(name="{name}", chi2=float(soln.obj), N=int(totNfit), flag=int(soln.flag), calls=int(soln.nf),
          x_min=[float(v) for v in x_min], scale_full=[float(v) for v in scale_full_new],
          free=[bool(v) for v in paramToMin])
_json.dump(_res, open(THIS_DIR+"/Logs/result_SIDIS_{stamp}_{name}.json","w"), indent=1)
print("run_night_SIDIS: result written", _res)
'''

def make_copy(src, v, stamp):
    name = f"t{v['t']}_{v['tag']}"
    s = src.replace(ANCHOR_LOG, f'logFile=THIS_DIR+"/Logs/DY+SIDIS_calls_{stamp}_{name}.csv"')
    s = s[:s.index(ANCHOR_TESTS)] + s[s.index(ANCHOR_PARCEL):]      # drop the test cells
    s = s.replace(ANCHOR_DFOLS, PARAMS(stamp, v) + ANCHOR_DFOLS)
    missing = [n for n in HERMES if n not in v['data']]
    if missing:                                                   # right after the end-of-fit tables
        s = s.replace(ANCHOR_SCALE, MAINLOG(missing) + ANCHOR_SCALE)
    s = s + "\n" + RESULT(stamp, name)
    ast.parse(s)
    return name, s

def CHECK_SCRIPT(src):
    head = src[:src.index(ANCHOR_TESTS)]
    return head + f'''
#### run_night_SIDIS.py: t91 check (one chi2 evaluation of HERMES at the t91 point)
_x={T91["x_min"]!r}
harpy.setNPparameters_TMDR(_x[0:4]); harpy.setNPparameters_uTMDPDF(_x[4:16]); harpy.setNPparameters_uTMDFF(_x[16:28])
_c,_=setSIDIS.chi2(Cerynia.harpyInterface.xsec(setSIDIS))
print("run_night_SIDIS CHECK: chi2 at the t91 point =", _c, " expected {T91_CHI2} +- {T91_TOL}")
sys.exit(0 if abs(_c-{T91_CHI2})<{T91_TOL} else 3)
'''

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
    print(f"   {'run':14s} {'chi2':>8s} {'N':>4s} {'chi2/N':>7s} {'calls':>5s} flag  "
          + " ".join(f"{'l'+str(i):>6s}" for i in range(1, 11)))
    for v in [dict(t=91, tag="H-widths")] + QUEUE:
        name = f"t{v['t']}_{v['tag']}"
        fn = f"Logs/result_SIDIS_{stamp}_{name}.json"
        if not os.path.isfile(fn):
            print(f"   {name:14s} -- no result --")
            continue
        r = json.load(open(fn)); x = r["x_min"]
        print(f"   {name:14s} {r['chi2']:8.2f} {r['N']:4d} {r['chi2']/r['N']:7.4f} {r['calls']:5d} {r['flag']:4d}  "
              + " ".join(f"{x[i]:6.3f}" for i in range(16, 26)))

def main():
    check = "--check" in sys.argv
    os.chdir(HERE)
    if len(T91["x_min"]) != NPAR or len(DEFAULT_SCALE) != NPAR:
        sys.exit(f"vectors must have {NPAR} entries")
    src = open(MAIN).read()
    check_anchors(src)
    stamp = time.strftime("%Y%m%d_%H%M")

    ### 1) make all scripts first (and check them) before running anything
    steps = []
    s = CHECK_SCRIPT(src); ast.parse(s)
    fn = f"_run_{stamp}_t91check.py"; open(fn, "w").write(s); steps.append(("check", "t91check", fn, 0.5))
    for v in QUEUE:
        name, s = make_copy(src, v, stamp)
        fn = f"_run_{stamp}_{name}.py"; open(fn, "w").write(s); steps.append(("fit", name, fn, v["hours"]))
    print(f"=== {len(steps)} scripts made and parsed:", ", ".join(n for _, n, _, _ in steps), flush=True)
    if check:
        for _, _, fn, _ in steps:
            os.remove(fn)
        print("=== --check: scripts removed, nothing was run")
        return

    ### t91 as the first result file (start point of every chain)
    json.dump(T91, open(f"Logs/result_SIDIS_{stamp}_t91_H-widths.json", "w"), indent=1)

    ### 2) run them one by one
    for kind, name, fn, hours in steps:
        out = f"Logs/SIDIS_out_{stamp}_{name}.txt"
        print(f"=== {time.strftime('%F %T')} start {name} -> {out}", flush=True)
        rc = run(fn, out, hours)
        print(f"=== {time.strftime('%F %T')} end   {name} (exit code {rc})", flush=True)
        shutil.move(fn, os.path.join("Logs", fn))             # keep the exact script that was run
        if kind == "check" and rc != 0:
            for _, _, f2, _ in steps[1:]:
                shutil.move(f2, os.path.join("Logs", f2))
            sys.exit(f"=== t91 check FAILED (exit {rc}): queue stopped, see {out}")
    summary(stamp)
    print(f"=== all done {time.strftime('%F %T')}", flush=True)

if __name__ == "__main__":
    main()
