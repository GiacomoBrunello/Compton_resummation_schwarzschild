(*
=====================================================================
Resummed Gravitational Compton Scattering off Schwarzschild Black Holes
=====================================================================
Authors: Giacomo Brunello, Leonardo Juliano, Mario Meo
=====================================================================

This ancillary file provides the helicity-preserving N-matrix element
at 6PM, phaseN[6,1], the exact term of order eps^6 of

N_{++} = Sum_n phaseN[n,1] .

The helicity-reversing element is given in npm_PM/npm_6PM.m.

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

The partial waves l = 2,...,2 enter through

- (2l+1) JacobiP[l-2,0,4,1-2x^2]

times numbers containing Log[2 eps] + EulerGamma.

For questions regarding the paper or this file, please contact the authors.
*)

phaseN[6,1] = (2*Pi/\[Omega])*(1 - x^2)^2*eps^6*(
  Pi*(
    (1147 + 2101*x^2 + 22*x^4)/(12*(x^2 - 1)^3)*(2*Log[2] + I*Pi*GI[2,x] - I*Pi*GI[3,x])
    + 2*(59 + 31*x^2)/(x^2 - 1)^3*(3/2*Zeta[3] + 2*Pi^2*Log[2]*GI[2,1,x] + I*Pi^3*GI[2,1,2,x] - I*Pi^3*GI[2,1,3,x])
    + (11622587367424 - 1233395095571*x + 32212756686829*x^2 - 2339862539856*x^3 + 4046825460144*x^4 - 44585895825*x^5 + 1862744175*x^6 - 1190700*x^7 - 1190700*x^8)/(7431782400*(x^2 - 1)^3*(x + 1))
    + Pi*(6 - 292*x^2 - 259*x^4)/(2*(x^2 - 1)^4)*(-2*I*Log[2]*GI[1,x] + Pi*GI[1,2,x] - Pi*GI[1,3,x])
    + 4*Pi*(11 + 30*x^2 + 4*x^4)/(x^2 - 1)^4*(3/2*I*Zeta[3]*GI[1,x] + 2*I*Pi^2*Log[2]*GI[1,2,1,x] - Pi^3*GI[1,2,1,2,x] + Pi^3*GI[1,2,1,3,x])
    + (-(561873027 + 1221595295*x^2 + 68505750*x^4)/(6291456*(x^2 - 1)^3)*EllipticK[1 - x^2] - (768229411 + 1040379286*x^2 + 43365375*x^4)/(3145728*(x^2 - 1)^4)*(EllipticE[1 - x^2] - x^2*EllipticK[1 - x^2]))*(32*DirichletBeta[4]/Pi + 8*Pi*Catalan*GI[0,6,x] + Pi^3*GI[0,6,0,5,x]) - (768229411 + 1040379286*x^2 + 43365375*x^4)/(3145728*(x^2 - 1)^4)*(-4*I*Pi^2*Catalan*GI[6,x] - 1/2*I*Pi^4*GI[6,0,5,x])/EllipticK[1 - x^2]
    - (212336640 + 8049147377*x^2 + 2767893441*x^4 - 953190*x^6)/(35389440*(x^2 - 1)^3)*(8*Catalan/Pi + Pi*GI[0,5,x])*EllipticK[1 - x^2]
    - (108907365659 + 283169513786*x^2 + 29509660419*x^4 - 3812760*x^6)/(141557760*(x^2 - 1)^4)*((EllipticE[1 - x^2] - x^2*EllipticK[1 - x^2])*(8*Catalan/Pi + Pi*GI[0,5,x]) - 1/2*I*Pi^2*GI[5,x]/EllipticK[1 - x^2])
  )
  (* partial waves l = 2,...,2: (2l+1) JacobiP[l-2,0,4,1-2x^2] times numbers, see the header *)
  (* l = 2 *)
  + 5*(2/225*I)
);
