(*
=====================================================================
Resummed Gravitational Compton Scattering off Schwarzschild Black Holes
=====================================================================
Authors: Giacomo Brunello, Leonardo Juliano, Mario Meo
=====================================================================

This ancillary file provides the helicity-preserving N-matrix element
at 3PM, phaseN[3,1], the exact term of order eps^3 of

N_{++} = Sum_n phaseN[n,1] .

The helicity-reversing element is given in npm_PM/npm_3PM.m.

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

phaseN[3,1] = (2*Pi/\[Omega])*(1 - x^2)^2*eps^3*(
  (
    -Pi^2*(16 - 71*x - 156*x^2 - 71*x^3 + 16*x^4)/(288*x^2*(x + 1)^4)
    + (91 + 19*x^2 - 134*x^4)/(108*(x^2 - 1)^3)
    + I*Pi*(81 - 90*x^2 + 81*x^4 - 88*x^6)/(72*(x^2 - 1)^4)*GI[1,x]
    - Pi^2*(1 + 2*x^2 - 3*x^4 + 2*x^6 + x^8)/(3*x^2*(x^2 - 1)^4)*GI[2,1,x]
    + Pi^2*(15 - 7*x^2 - 7*x^4 + 15*x^6)/(16*x*(x^2 - 1)^4)*GI[3,1,x]
  )
);
