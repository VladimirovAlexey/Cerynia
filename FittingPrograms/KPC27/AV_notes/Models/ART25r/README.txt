ART25r -- KPC27 BASELINE model (AV, 2026-12-21), baseline fit t65.
CS kernel "sech switch" (as ART25-csSech) + uTMDPDF with the ART25 x-form widths with exponents fixed to 1 ("ART25r")
and cosh^-p b-shape. The Gaussian admixture a2 (lambdaNP(11)) used in t65-t79 was removed by AV on 2026-12-21
(t65 had a2 = 0, so the model is the same at the baseline point).

Files copied 2026-12-21 from artemide/src/Model/ (artemide HEAD 1da97a8 + AV's uncommitted changes in both files):
  TMDR_model.f90     (byte-identical to ART25-csSech-Bern/TMDR_model.f90, modified 2026-12-18 10:58)
                     s = sech(kappa b), kappa = sqrt(2 c0/D_inf)
                     DNP = D_inf (1-s) + c1 b^2 Log(b^2/(B_NP^2+b^2)) s
                     NPparam(1)=B_NP (also in b*), (2)=c0, (3)=c1, (4)=D_inf
  uTMDPDF_model.f90  (modified 2026-12-21 08:57)
                     w_f = l_s (1-x) + l_L x
                     u: l1/l2, d: l3/l4, ubar: l1/l5, dbar: l3/l6, sea: l7/l8; l9, l11, l12 unused for the proton
                     FNP_f = cosh(w_f b/sqrt(p))^(-p), p = lambdaNP(10)  (function mixProfile(w,bT,p))
                     penalty exp(-10 b^2) for all quarks if any w_f < 0; gluon exp(-0.25 b^2)
                     b*_PDF with exp(-0.04 b^2), muOPE = C0/b + 5 GeV (unchanged from ART25)
Build note (checked 2026-12-21 09:00): the uTMDPDF file of 08:57 was NOT yet compiled; the harpy .so in use
is from 2026-12-20 15:10 (version with a2). Identical results at a2 = 0.
Used for: t65-t79 (overnight queue, stamp 20261220_1534; with a2 in the code), baseline t65.
Notebook: notes block "NP model (ART25r)" (#np-model-art25r); run section #run-night1220.
