(*
=====================================================================
Resummed Gravitational Compton Scattering off Schwarzschild Black Holes
=====================================================================
Authors: Giacomo Brunello, Leonardo Juliano, Mario Meo
=====================================================================

This ancillary file provides the helicity-preserving N-matrix element
at 5PM, phaseN[5,1], the exact term of order eps^5 of

N_{++} = Sum_n phaseN[n,1] .

The helicity-reversing element is given in npm_PM/npm_5PM.m.

The following variables appear:

- G        : Newton's constant
- m        : mass of the black hole
- \[Omega] : frequency of the wave
- \[Theta] : scattering angle

- eps = 2 G m \[Omega]
- x   = Sin[\[Theta]/2] ,  0 < x < 1
- tau = I EllipticK[x^2]/EllipticK[1-x^2]
- q   = Exp[I Pi tau]
- thj = EllipticTheta[j,0,q]

The result is written in terms of the iterated integrals

- GI[i1,...,ik,x] = Integrate[f[i1][z] GI[i2,...,ik][z], {z, I Infinity, tau}]
- GI[x] = 1
- Integrate[1, {z, I Infinity, tau}] = tau

of the seven differential 1-forms f[i] dtau, i = 0,...,6,

- f[0] dtau = dtau                = (I Pi/2) dx/(x (1-x^2) K^2)
- f[1] dtau = th2^4 dtau          = (2 I/Pi) dx/x
- f[2] dtau = th4^4 dtau          = (2 I/Pi) x dx/(1-x^2)
- f[3] dtau = th3^2 th4^2 dtau    = (2 I/Pi) dx/(1-x^2)
- f[4] dtau = th2^4 th3^2 dtau    = (4 I/Pi^2) K dx/x
- f[5] dtau = th2^4 th4^2 dtau    = (4 I/Pi^2) K dx
- f[6] dtau = th2^4 th4^4 dtau    = (8 I/Pi^3) K^2 x dx

with

- K = EllipticK[1-x^2] : complete elliptic integral of the first kind

A GI built from the 1-forms 1, 2, 3 only is a multiple polylogarithm of x.
A GI containing the 1-form 0, 4, 5 or 6 is elliptic and enters as

- K GI[0,...,x]
- (EllipticE[1-x^2] - x^2 K) GI[0,...,x]
- GI[...,x]/K

For questions regarding the paper or this file, please contact the authors.
*)

phaseN[5,1] = (2*Pi/\[Omega])*(1 - x^2)^2*eps^5*(
  (
    (7 + 11*x^2)/(x^2 - 1)^3*(-Pi^2*Log[2] - 3/2*Zeta[3] - 1/2*I*Pi^3*GI[2,x] + 1/2*I*Pi^3*GI[3,x] - I*Pi^3*GI[2,2,1,x] + I*Pi^3*GI[3,3,1,x])
    + Pi^2*(1416022 + 859852*x + 4142576*x^2 + 1367061*x^3 + 898971*x^4 + 119079*x^5 + 1575*x^6)/(92160*(x^2 - 1)^3*(x + 1))
    + Pi^4*(112 - 677*x - 1428*x^2 - 677*x^3 + 112*x^4)/(28800*x^2*(x + 1)^4)
    + (3894464 + 13964681*x^2 + 2521343*x^4)/(103680*(x^2 - 1)^3)
    + I*Pi*(4205883 + 8476650*x^2 + 904459*x^4)*x^2/(69120*(x^2 - 1)^4)*GI[1,x]
    + Pi*(1 + 6*x^2 + 2*x^4)/(x^2 - 1)^4*(-3*I*Zeta[3]*GI[1,x] - 2*I*Pi^2*Log[2]*GI[1,x] - 2/3*Pi^3*GI[1,1,x] + Pi^3*GI[1,2,x] - Pi^3*GI[1,3,x] - 4*Pi^3*GI[1,1,2,1,x] + 2*Pi^3*GI[1,2,2,1,x] - 2*Pi^3*GI[1,3,3,1,x])
    - I*Pi^3*(1815 + 714*x^2 - 2409*x^4 - 176*x^6)/(720*(x^2 - 1)^4)*(GI[1,x] + 6*GI[1,2,1,x])
    - Pi^2*(1401601 + 1948086*x^2 - 1162935*x^4 - 130176*x^6)/(23040*(x^2 - 1)^4)*GI[2,1,x]
    + Pi^4*(1 + 6*x^2 - 9*x^4 + 6*x^6 + x^8)/(30*x^2*(x^2 - 1)^4)*(GI[2,1,x] + 6*GI[2,1,2,1,x])
    + Pi^2*(556170 + 2775515*x^2 + 779892*x^4 + 1575*x^6)*x/(46080*(x^2 - 1)^4)*GI[3,1,x]
    - Pi^4*(15 - 7*x^2 - 7*x^4 + 15*x^6)/(96*x*(x^2 - 1)^4)*(GI[3,1,x] + 6*GI[3,1,2,1,x])
    + (-(29976 + 120355*x^2 + 25485*x^4)/(12288*(x^2 - 1)^3)*EllipticK[1 - x^2] - (44273 + 113738*x^2 + 17805*x^4)/(6144*(x^2 - 1)^4)*(EllipticE[1 - x^2] - x^2*EllipticK[1 - x^2]))*(64*DirichletBeta[4]/Pi + 8/3*Pi*Catalan + 2/3*Pi^3*GI[0,4,x] + Pi^3*GI[0,5,x] + 4*Pi^3*GI[0,4,2,1,x] + 2*Pi^3*GI[0,5,3,1,x]) - (44273 + 113738*x^2 + 17805*x^4)/(6144*(x^2 - 1)^4)*(-1/3*I*Pi^4*GI[4,x] - 1/2*I*Pi^4*GI[5,x] - 2*I*Pi^4*GI[4,2,1,x] - I*Pi^4*GI[5,3,1,x])/EllipticK[1 - x^2]
  )
);
