ART25 -- the model compiled in harpy for all KPC27 runs up to t14 (2026-12-18).

Files copied 2026-12-18 from artemide/src/Model/ (byte-identical to the source):
  TMDR_model.f90     CS kernel: D_NP = c0*bSS*b* + c1*bSS*b*Log(b*/B_NP), bSS truncation at 20 GeV^-1
  uTMDPDF_model.f90  unpolarized TMDPDF NP part (flavour widths lambda1..lambda10)
Source state: artemide commit 26af912 (2026-06-26), no local changes in src/Model.
Formulas and parameter table: notebook section "NP model (ART25)" (#np-model).
