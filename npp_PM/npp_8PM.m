(*
=====================================================================
Resummed Gravitational Compton Scattering off Schwarzschild Black Holes
=====================================================================
Authors: Giacomo Brunello, Leonardo Juliano, Mario Meo
=====================================================================

This ancillary file provides the helicity-preserving N-matrix element
at 8PM, phaseN[8,1], the exact term of order eps^8 of

N_{++} = Sum_n phaseN[n,1] .

The helicity-reversing element is given in npm_PM/npm_8PM.m.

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

The partial waves l = 2,...,3 enter through

- (2l+1) JacobiP[l-2,0,4,1-2x^2]

times numbers containing Log[2 eps] + EulerGamma.

For questions regarding the paper or this file, please contact the authors.
*)

phaseN[8,1] = (2*Pi/\[Omega])*(1 - x^2)^2*eps^8*(
  Pi*(
    -Log[2]*(40198771 + 27874695*x^2 + 45512*x^4)/(1080*(x^2 - 1)^3)
    + 5*(11861 + 7153*x^2)/(12*(x^2 - 1)^3)*(-3/2*Zeta[3] - 2*Pi^2*Log[2]*GI[2,1,x] - I*Pi^3*GI[2,1,2,x] + I*Pi^3*GI[2,1,3,x])
    + 80*(13 + 5*x^2)/(x^2 - 1)^3*(-15/8*Zeta[5] - 3/2*Pi^2*Zeta[3]*GI[2,1,x] - 2*Pi^4*Log[2]*GI[2,1,2,1,x] - I*Pi^5*GI[2,1,2,1,2,x] + I*Pi^5*GI[2,1,2,1,3,x])
    + (345654603798366126080 + 19732174217618584055*x + 803697170183728067063*x^2 + 33292618358981864748*x^3 + 56359042786741398828*x^4 + 170179596278897553*x^5 + 831405579377553*x^6 - 4831803404820*x^7 - 4831803404820*x^8 + 1571724000*x^9 + 1571724000*x^10)/(2397195730944000*(x^2 - 1)^3*(x + 1))
    + Pi*(5846335 + 21139724*x^2 + 7069260*x^4 + 4170*x^6)/(1080*(x^2 - 1)^4)*(-2*I*Log[2]*GI[1,x] + Pi*GI[1,2,x] - Pi*GI[1,3,x])
    + 5*Pi*(1837 + 6146*x^2 + 1524*x^4)/(6*(x^2 - 1)^4)*(-3/2*I*Zeta[3]*GI[1,x] - 2*I*Pi^2*Log[2]*GI[1,2,1,x] + Pi^3*GI[1,2,1,2,x] - Pi^3*GI[1,2,1,3,x])
    + 80*Pi*(5 + 12*x^2 + x^4)/(x^2 - 1)^4*(-15/8*I*Zeta[5]*GI[1,x] - 3/2*I*Pi^2*Zeta[3]*GI[1,2,1,x] - 2*I*Pi^4*Log[2]*GI[1,2,1,2,1,x] + Pi^5*GI[1,2,1,2,1,2,x] - Pi^5*GI[1,2,1,2,1,3,x])
    + I*Pi*(40198723 + 27874839*x^2 + 45368*x^4 + 48*x^6)/(2160*(x^2 - 1)^3)*(-GI[2,x] + GI[3,x])
    - 5*(40812563532879 + 96953764694011*x^2 + 6064602811086*x^4)/(7247757312*(x^2 - 1)^3)*(4*DirichletBeta[4]/Pi + Pi*Catalan*GI[0,6,x] + 1/8*Pi^3*GI[0,6,0,5,x])*EllipticK[1 - x^2]
    + (-5*(279262995369 + 515339894365*x^2 + 10253081250*x^4)/(1610612736*(x^2 - 1)^3)*EllipticK[1 - x^2] - 5*(375768607367 + 422935666742*x^2 + 6151696875*x^4)/(805306368*(x^2 - 1)^4)*(EllipticE[1 - x^2] - x^2*EllipticK[1 - x^2]))*(128*DirichletBeta[6]/Pi + 32*Pi*DirichletBeta[4]*GI[0,6,x] + 8*Pi^3*Catalan*GI[0,6,0,6,x] + Pi^5*GI[0,6,0,6,0,5,x]) - 5*(375768607367 + 422935666742*x^2 + 6151696875*x^4)/(805306368*(x^2 - 1)^4)*(-16*I*Pi^2*DirichletBeta[4]*GI[6,x] - 4*I*Pi^4*Catalan*GI[6,0,6,x] - 1/2*I*Pi^6*GI[6,0,6,0,5,x])/EllipticK[1 - x^2]
    - (61793691815116800 + 160253022485743685*x^2 + 15960009881451687*x^4 - 1364759464644*x^6 + 350048790*x^8)/(5707608883200*(x^2 - 1)^3)*(8*Catalan/Pi + Pi*GI[0,5,x])*EllipticK[1 - x^2]
    - 5*(97210363421819 + 156773718750710*x^2 + 5746108687143*x^4)/(28991029248*(x^2 - 1)^4)*((EllipticE[1 - x^2] - x^2*EllipticK[1 - x^2])*(32*DirichletBeta[4]/Pi + 8*Pi*Catalan*GI[0,6,x] + Pi^3*GI[0,6,0,5,x]) + (-4*I*Pi^2*Catalan*GI[6,x] - 1/2*I*Pi^4*GI[6,0,5,x])/EllipticK[1 - x^2])
    - (3953795688820173985 + 7606169448967004758*x^2 + 429630594463101657*x^4 - 8966604661632*x^6 + 2800390320*x^8)/(45660871065600*(x^2 - 1)^4)*((EllipticE[1 - x^2] - x^2*EllipticK[1 - x^2])*(8*Catalan/Pi + Pi*GI[0,5,x]) - 1/2*I*Pi^2*GI[5,x]/EllipticK[1 - x^2])
  )
  (* partial waves l = 2,...,3: (2l+1) JacobiP[l-2,0,4,1-2x^2] times numbers, see the header *)
  (* l = 2 *)
  + 5*(-2/225*Pi*Log[2] + 341/10500*Pi + 1284889/19845000*I + 4/675*I*Pi^2 + (Log[2*eps] + EulerGamma)*(-2/225*Pi - 214/23625*I))
  (* l = 3 *)
  + 7*JacobiP[1,0,4,1-2*x^2]*(1/198450*I)
);
