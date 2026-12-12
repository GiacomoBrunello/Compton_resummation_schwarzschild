(*
=====================================================================
Resummed Gravitational Compton Scattering off Schwarzschild Black Holes
=====================================================================
Authors: Giacomo Brunello, Leonardo Juliano, Mario Meo
=====================================================================

This ancillary file provides the helicity-preserving N-matrix element
at 7PM, phaseN[7,1], the exact term of order eps^7 of

N_{++} = Sum_n phaseN[n,1] .

The helicity-reversing element is given in npm_PM/npm_7PM.m.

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

phaseN[7,1] = (2*Pi/\[Omega])*(1 - x^2)^2*eps^7*(
  (
    (1147 + 2101*x^2 + 22*x^4)/(24*(x^2 - 1)^3)*(2*Pi^2*Log[2] + 3*Zeta[3] + I*Pi^3*GI[2,x] - I*Pi^3*GI[3,x] + 2*I*Pi^3*GI[2,2,1,x] - 2*I*Pi^3*GI[3,3,1,x])
    + Pi^2*Zeta[3]*(125 + 73*x^2)/(4*(x^2 - 1)^3)
    - Pi^2*(3746069401096 + 16602051864091*x - 18563640256069*x^2 + 15988978970616*x^3 - 3797076250944*x^4 + 294335105025*x^5 - 1862744175*x^6 + 1190700*x^7 + 1190700*x^8)/(14863564800*(x^2 - 1)^3*(x + 1))
    + 9*Pi^4*(9 + 5*x^2)/(8*(x^2 - 1)^3)*(2*Log[2] + I*Pi*GI[2,x] - I*Pi*GI[3,x] + 4*I*Pi*GI[2,2,1,x] - 4*I*Pi*GI[3,3,1,x] + 24*I*Pi*GI[2,2,1,2,1,x] - 24*I*Pi*GI[3,3,1,2,1,x])
    + Pi^4*(78672373760 - 72986799445*x + 174041088683*x^2 - 45542722387*x^3 + 9572293805*x^4 - 338487808*x^5 - 2419200*x^6)/(1698693120*(x^2 - 1)^3*(x + 1))
    - Pi^6*(496 - 4631*x - 9372*x^2 - 4631*x^3 + 496*x^4)/(1693440*x^2*(x + 1)^4)
    + 15*Zeta[5]*(7 + 11*x^2)/(8*(x^2 - 1)^3)
    - (31371361738615 + 65214914389078*x^2 + 2935243760035*x^4)/(5573836800*(x^2 - 1)^3)
    - I*Pi*(30242118228703 + 35139508663134*x^2 + 966136799375*x^4 - 83766060*x^6)*x^2/(3715891200*(x^2 - 1)^4)*GI[1,x]
    + Pi*(6 - 292*x^2 - 259*x^4)/(4*(x^2 - 1)^4)*(-3*I*Zeta[3]*GI[1,x] - 2*I*Pi^2*Log[2]*GI[1,x] - 2/3*Pi^3*GI[1,1,x] + Pi^3*GI[1,2,x] - Pi^3*GI[1,3,x] - 4*Pi^3*GI[1,1,2,1,x] + 2*Pi^3*GI[1,2,2,1,x] - 2*Pi^3*GI[1,3,3,1,x])
    + 8*Pi*(1 + 6*x^2 + 2*x^4)/(x^2 - 1)^4*(15/32*I*Zeta[5]*GI[1,x] + 7/360*Pi^5*GI[1,1,x] + 1/6*Pi^5*GI[1,1,2,1,x] + Pi^5*GI[1,1,2,1,2,1,x])
    - I*Pi^3*(819338148349 + 2769203361462*x^2 + 805311100221*x^4 + 8439175680*x^6)/(1486356480*(x^2 - 1)^4)*(GI[1,x] + 6*GI[1,2,1,x])
    + I*Pi^3*Zeta[3]*(23 + 66*x^2 + 10*x^4)/(2*(x^2 - 1)^4)*GI[1,x]
    + I*Pi^5*(1631 + 762*x^2 - 2337*x^4 - 88*x^6)/(336*(x^2 - 1)^4)*(7/60*GI[1,x] + GI[1,2,1,x] + 6*GI[1,2,1,2,1,x])
    + 3*Pi^5*(5 + 14*x^2 + 2*x^4)/(x^2 - 1)^4*(1/2*I*Log[2]*GI[1,x] - 1/4*Pi*GI[1,2,x] + 1/4*Pi*GI[1,3,x] - Pi*GI[1,2,2,1,x] + Pi*GI[1,3,3,1,x] - 6*Pi*GI[1,2,2,1,2,1,x] + 6*Pi*GI[1,3,3,1,2,1,x])
    + Pi^2*(59 + 31*x^2)/(x^2 - 1)^3*(3*Zeta[3]*GI[2,1,x] + 2*Pi^2*Log[2]*GI[2,1,x] - 2/3*I*Pi^3*GI[2,1,1,x] + I*Pi^3*GI[2,1,2,x] - I*Pi^3*GI[2,1,3,x] - 4*I*Pi^3*GI[2,1,1,2,1,x] + 2*I*Pi^3*GI[2,1,2,2,1,x] - 2*I*Pi^3*GI[2,1,3,3,1,x])
    + Pi^2*(4310422867267 - 4825596599460*x^2 - 5823098708085*x^4 - 99462033450*x^6)/(928972800*(x^2 - 1)^4)*GI[2,1,x]
    - Pi^4*(85724729 + 279736710*x^2 + 68064705*x^4 + 728320*x^6)/(483840*(x^2 - 1)^4)*(GI[2,1,x] + 6*GI[2,1,2,1,x])
    - Pi^6*(1 + 10*x^2 - 15*x^4 + 10*x^6 + x^8)/(42*x^2*(x^2 - 1)^4)*(7/60*GI[2,1,x] + GI[2,1,2,1,x] + 6*GI[2,1,2,1,2,1,x])
    + Pi^2*(12855982462995 + 34552619226685*x^2 + 4091411355969*x^4 + 1863934875*x^6 - 1190700*x^8)*x/(7431782400*(x^2 - 1)^4)*GI[3,1,x]
    + Pi^4*(16851019245 + 24398201230*x^2 + 1101197957*x^4 - 268800*x^6)*x/(47185920*(x^2 - 1)^4)*(GI[3,1,x] + 6*GI[3,1,2,1,x])
    + Pi^6*(15 - 7*x^2 - 7*x^4 + 15*x^6)/(96*x*(x^2 - 1)^4)*(7/60*GI[3,1,x] + GI[3,1,2,1,x] + 6*GI[3,1,2,1,2,1,x])
    + 2*Pi^3*(11 + 30*x^2 + 4*x^4)/(x^2 - 1)^4*(3*I*Zeta[3]*GI[1,2,1,x] + 2*I*Pi^2*Log[2]*GI[1,2,1,x] + 2/3*Pi^3*GI[1,2,1,1,x] - Pi^3*GI[1,2,1,2,x] + Pi^3*GI[1,2,1,3,x] + 4*Pi^3*GI[1,2,1,1,2,1,x] - 2*Pi^3*GI[1,2,1,2,2,1,x] + 2*Pi^3*GI[1,2,1,3,3,1,x])
    + (-(212336640 + 8049147377*x^2 + 2767893441*x^4 - 953190*x^6)/(70778880*(x^2 - 1)^3)*EllipticK[1 - x^2] - (108907365659 + 283169513786*x^2 + 29509660419*x^4 - 3812760*x^6)/(283115520*(x^2 - 1)^4)*(EllipticE[1 - x^2] - x^2*EllipticK[1 - x^2]))*(64*DirichletBeta[4]/Pi + 8/3*Pi*Catalan + 2/3*Pi^3*GI[0,4,x] + Pi^3*GI[0,5,x] + 4*Pi^3*GI[0,4,2,1,x] + 2*Pi^3*GI[0,5,3,1,x]) - (108907365659 + 283169513786*x^2 + 29509660419*x^4 - 3812760*x^6)/(283115520*(x^2 - 1)^4)*(-1/3*I*Pi^4*GI[4,x] - 1/2*I*Pi^4*GI[5,x] - 2*I*Pi^4*GI[4,2,1,x] - I*Pi^4*GI[5,3,1,x])/EllipticK[1 - x^2]
    + ((29976 + 120355*x^2 + 25485*x^4)/(9216*(x^2 - 1)^3)*EllipticK[1 - x^2] + (44273 + 113738*x^2 + 17805*x^4)/(4608*(x^2 - 1)^4)*(EllipticE[1 - x^2] - x^2*EllipticK[1 - x^2]))*(192*DirichletBeta[6]/Pi + 7/60*Pi^5*GI[0,4,x] + Pi^5*GI[0,4,2,1,x] + 6*Pi^5*GI[0,4,2,1,2,1,x]) + (44273 + 113738*x^2 + 17805*x^4)/(4608*(x^2 - 1)^4)*(-7/120*I*Pi^6*GI[4,x] - 1/2*I*Pi^6*GI[4,2,1,x] - 3*I*Pi^6*GI[4,2,1,2,1,x])/EllipticK[1 - x^2]
    - 5*Pi*DirichletBeta[4]*(343262901 + 757605881*x^2 + 46322778*x^4)/(1179648*(x^2 - 1)^3)*EllipticK[1 - x^2]
    - 7*Pi^3*Catalan*(1232516523 + 2732144615*x^2 + 171030630*x^4)/(141557760*(x^2 - 1)^3)*EllipticK[1 - x^2]
    - 35*Pi^5*(5205003 + 11047367*x^2 + 528166*x^4)/(6291456*(x^2 - 1)^3)*(1/4*GI[0,5,x] + GI[0,5,3,1,x] + 6*GI[0,5,3,1,2,1,x])*EllipticK[1 - x^2]
    + (-Pi*(561873027 + 1221595295*x^2 + 68505750*x^4)/(18874368*(x^2 - 1)^3)*EllipticK[1 - x^2] - Pi*(768229411 + 1040379286*x^2 + 43365375*x^4)/(9437184*(x^2 - 1)^4)*(EllipticE[1 - x^2] - x^2*EllipticK[1 - x^2]))*(96*DirichletBeta[4]*GI[0,6,x] + 4*Pi^2*Catalan*GI[0,6,x] + Pi^4*GI[0,6,0,4,x] + 3/2*Pi^4*GI[0,6,0,5,x] + 6*Pi^4*GI[0,6,0,4,2,1,x] + 3*Pi^4*GI[0,6,0,5,3,1,x]) - Pi*(768229411 + 1040379286*x^2 + 43365375*x^4)/(9437184*(x^2 - 1)^4)*(-48*I*Pi*DirichletBeta[4]*GI[6,x] - 2*I*Pi^3*Catalan*GI[6,x] - 1/2*I*Pi^5*GI[6,0,4,x] - 3/4*I*Pi^5*GI[6,0,5,x] - 3*I*Pi^5*GI[6,0,4,2,1,x] - 3/2*I*Pi^5*GI[6,0,5,3,1,x])/EllipticK[1 - x^2]
    - 5*Pi*DirichletBeta[4]*(470004757 + 647521114*x^2 + 29665689*x^4)/(589824*(x^2 - 1)^4)*((EllipticE[1 - x^2] - x^2*EllipticK[1 - x^2]))
    - 7*Pi^3*Catalan*(1688303179 + 2337532774*x^2 + 109855815*x^4)/(70778880*(x^2 - 1)^4)*((EllipticE[1 - x^2] - x^2*EllipticK[1 - x^2]))
    - 35*Pi^5*(7100587 + 9353766*x^2 + 326183*x^4)/(12582912*(x^2 - 1)^4)*((EllipticE[1 - x^2] - x^2*EllipticK[1 - x^2])*(GI[0,5,x] + 4*GI[0,5,3,1,x] + 24*GI[0,5,3,1,2,1,x]) + (-1/2*I*Pi*GI[5,x] - 2*I*Pi*GI[5,3,1,x] - 12*I*Pi*GI[5,3,1,2,1,x])/EllipticK[1 - x^2])
  )
  (* partial waves l = 2,...,2: (2l+1) JacobiP[l-2,0,4,1-2x^2] times numbers, see the header *)
  (* l = 2 *)
  + 5*(2782447/86016000 + 2/225*I*Pi - 2/225*(Log[2*eps] + EulerGamma))
);
