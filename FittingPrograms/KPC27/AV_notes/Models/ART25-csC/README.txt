ART25-csC -- ART25 TMDPDF + CS kernel "model C" (constant at large b). Written by AV in artemide 2026-12-18.

Files copied 2026-12-18 from artemide/src/Model/ (artemide commit 26af912 + AV's uncommitted change in TMDR_model.f90):
  TMDR_model.f90     DNP = b^2 (c0 + c1 Log(b^2/(B_NP^2+b^2))) / (1 + b^2 c0/D_inf)
                     NPparam(1)=B_NP (also in b*), (2)=c0, (3)=c1, (4)=D_inf; bSS truncation removed; bSTAR unchanged
  uTMDPDF_model.f90  unchanged, byte-identical to Models/ART25/
Notebook: run section "Run: CS kernel model C" (#run-csC).
