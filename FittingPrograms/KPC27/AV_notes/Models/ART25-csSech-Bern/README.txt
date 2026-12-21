ART25-csSech-Bern -- TEST model (not a final KPC27 model): CS kernel "sech switch" (as ART25-csSech) + uTMDPDF with Bernstein x-form widths and cosh^-p b-shape (labelled "KPC27" in the artemide code comment). Written by AV in artemide 2026-12-18 (built 14:07).

Files copied 2026-12-20 from artemide/src/Model/ (artemide HEAD 1da97a8 + AV's uncommitted changes in both files):
  TMDR_model.f90     s = sech(kappa b), kappa = sqrt(2 c0/D_inf)
                     DNP = D_inf (1-s) + c1 b^2 Log(b^2/(B_NP^2+b^2)) s
                     NPparam(1)=B_NP (also in b*), (2)=c0, (3)=c1, (4)=D_inf
  uTMDPDF_model.f90  w_f = l_s (1-x)^2 + l_m x(1-x) + l9 x^2
                     u: l1/l2, d: l3/l4, ubar: l1/l5, dbar: l3/l6, sea: l7/l8, common large-x l9
                     FNP_f = cosh(w_f b/sqrt(p))^(-p), p = lambdaNP(10); l11, l12 unused for the proton
                     b*_PDF with exp(-0.04 b^2), muOPE = C0/b + 5 GeV (unchanged from ART25)
Used for: t22 and the weekend queue t23-t64 (stamp 20261218_1458).
Notebook: notes block "NP model (test: sech kernel + Bernstein x-form)" (#np-model-bern); run sections #run-fnpKPC27, #run-weekend.
