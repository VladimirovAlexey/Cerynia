FF-M2 (AV, 2026-12-22 13:32, kaon typo FNP3=FNP3= fixed by 13:33): copy of artemide src/Model/uTMDFF_model.f90 (artemide uncommitted).
Flavour blind, DY-like mixProfile:
  f_NP = sech(w(z) b / sqrt(p))^p,  w(z) = lambda (1-z)^beta / z
  pion (h=1):  lambda1 = lambda, lambda2 = beta, lambda3 = p   (x16, x17, x18)
  kaon (h=2):  lambda6 = lambda, lambda7 = beta, lambda8 = p   (x21, x22, x23)
  gluon: exp(-10 b)
p = 1 gives sech; p -> infinity gives the Gaussian exp(-w^2 b^2 / 2).
At beta = 1, p = 1 the pion equals FF-M0 with lambda_a = 0 (the t101 pion point).
First used in t103.
