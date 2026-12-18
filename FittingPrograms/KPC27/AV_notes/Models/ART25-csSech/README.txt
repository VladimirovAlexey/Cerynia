ART25-csSech -- ART25 TMDPDF + CS kernel "sech switch" (constant at large b, exponential approach). Written by AV in artemide 2026-12-18.

Files copied 2026-12-18 from artemide/src/Model/ (artemide commit 26af912 + AV's uncommitted change in TMDR_model.f90):
  TMDR_model.f90     s = sech(kappa b), kappa = sqrt(2 c0/D_inf)
                     DNP = D_inf (1-s) + c1 b^2 Log(b^2/(B_NP^2+b^2)) s
                     NPparam(1)=B_NP (also in b*), (2)=c0, (3)=c1, (4)=D_inf; same slots as model C (ART25-csC); bSTAR unchanged
  uTMDPDF_model.f90  unchanged, byte-identical to Models/ART25/
Notebook: run section "Run: CS kernel sech switch" (#run-csSech).
