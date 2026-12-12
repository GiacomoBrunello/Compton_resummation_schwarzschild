(*
=====================================================================
Resummed Gravitational Compton Scattering off Schwarzschild Black Holes
=====================================================================
Authors: Giacomo Brunello, Leonardo Juliano, Mario Meo
=====================================================================

This ancillary file provides the helicity-preserving N-matrix element
at 10PM, phaseN[10,1], the exact term of order eps^10 of

N_{++} = Sum_n phaseN[n,1] .

The helicity-reversing element is given in npm_PM/npm_10PM.m.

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

The partial waves l = 2,...,4 enter through

- (2l+1) JacobiP[l-2,0,4,1-2x^2]

times numbers containing Log[2 eps] + EulerGamma.

For questions regarding the paper or this file, please contact the authors.
*)

phaseN[10,1] = (2*Pi/\[Omega])*(1 - x^2)^2*eps^10*(
  Pi*(
    Log[2]*(226426843583 + 410006827647*x^2 + 264872260*x^4)/(453600*(x^2 - 1)^3)
    + 7*(98386635 + 57474973*x^2 + 2750*x^4)/(2160*(x^2 - 1)^3)*(3/2*Zeta[3] + 2*Pi^2*Log[2]*GI[2,1,x] + I*Pi^3*GI[2,1,2,x] - I*Pi^3*GI[2,1,3,x])
    + 7*(30427 + 14063*x^2)/(3*(x^2 - 1)^3)*(15/8*Zeta[5] + 3/2*Pi^2*Zeta[3]*GI[2,1,x] + 2*Pi^4*Log[2]*GI[2,1,2,1,x] + I*Pi^5*GI[2,1,2,1,2,x] - I*Pi^5*GI[2,1,2,1,3,x])
    + 56*(149 + 49*x^2)/(x^2 - 1)^3*(63/32*Zeta[7] + 15/8*Pi^2*Zeta[5]*GI[2,1,x] + 3/2*Pi^4*Zeta[3]*GI[2,1,2,1,x] + 2*Pi^6*Log[2]*GI[2,1,2,1,2,1,x] + I*Pi^7*GI[2,1,2,1,2,1,2,x] - I*Pi^7*GI[2,1,2,1,2,1,3,x])
    + (807230219103442681962275274752 - 37602098942766074122795629133*x + 1832165231759524058996254033331*x^2 - 61697359855963063470709075344*x^3 + 98267810006710447051565372016*x^4 - 83245326531861480988716531*x^5 - 57705559214675451948531*x^6 - 767340772725881949840*x^7 - 767340772725881949840*x^8 + 749852830054188000*x^9 + 749852830054188000*x^10 - 157329572400000*x^11 - 157329572400000*x^12)/(85056340047062630400000*(x^2 - 1)^3*(x + 1))
    + Pi*(7935761437 - 173597014796*x^2 - 152657850004*x^4 - 30163246*x^6 - 5136*x^8)/(453600*(x^2 - 1)^4)*(-2*I*Log[2]*GI[1,x] + Pi*GI[1,2,x] - Pi*GI[1,3,x])
    + 7*Pi*(15152978 + 49843876*x^2 + 12935325*x^4)/(1080*(x^2 - 1)^4)*(3/2*I*Zeta[3]*GI[1,x] + 2*I*Pi^2*Log[2]*GI[1,2,1,x] - Pi^3*GI[1,2,1,2,x] + Pi^3*GI[1,2,1,3,x])
    + 7*Pi*(5255 + 14638*x^2 + 2352*x^4)/(x^2 - 1)^4*(5/4*I*Zeta[5]*GI[1,x] + I*Pi^2*Zeta[3]*GI[1,2,1,x] + 4/3*I*Pi^4*Log[2]*GI[1,2,1,2,1,x] - 2/3*Pi^5*GI[1,2,1,2,1,2,x] + 2/3*Pi^5*GI[1,2,1,2,1,3,x])
    + 112*Pi*(29 + 66*x^2 + 4*x^4)/(x^2 - 1)^4*(63/32*I*Zeta[7]*GI[1,x] + 15/8*I*Pi^2*Zeta[5]*GI[1,2,1,x] + 3/2*I*Pi^4*Zeta[3]*GI[1,2,1,2,1,x] + 2*I*Pi^6*Log[2]*GI[1,2,1,2,1,2,1,x] - Pi^7*GI[1,2,1,2,1,2,1,2,x] + Pi^7*GI[1,2,1,2,1,2,1,3,x])
    + I*Pi*(226426903139 + 410006648883*x^2 + 265051216*x^4 - 59844*x^6 + 96*x^8)/(907200*(x^2 - 1)^3)*(GI[2,x] - GI[3,x])
    - 7*(838251054021507811965 + 1906157270738120617441*x^2 + 94156308243033092970*x^4 - 65280689311104*x^6)/(3339766569369600*(x^2 - 1)^3)*(4*DirichletBeta[4]/Pi + Pi*Catalan*GI[0,6,x] + 1/8*Pi^3*GI[0,6,0,5,x])*EllipticK[1 - x^2]
    + (-7*(119544997266624015 + 237926699162343947*x^2 + 5679857656698750*x^4)/(1855425871872*(x^2 - 1)^3)*EllipticK[1 - x^2] - 7*(226921884405438247 + 307103016676280638*x^2 + 4633762953661875*x^4)/(927712935936*(x^2 - 1)^4)*(EllipticE[1 - x^2] - x^2*EllipticK[1 - x^2]))*(16*DirichletBeta[6]/Pi + 4*Pi*DirichletBeta[4]*GI[0,6,x] + Pi^3*Catalan*GI[0,6,0,6,x] + 1/8*Pi^5*GI[0,6,0,6,0,5,x]) - 7*(226921884405438247 + 307103016676280638*x^2 + 4633762953661875*x^4)/(927712935936*(x^2 - 1)^4)*(-2*I*Pi^2*DirichletBeta[4]*GI[6,x] - 1/2*I*Pi^4*Catalan*GI[6,0,6,x] - 1/16*I*Pi^6*GI[6,0,6,0,5,x])/EllipticK[1 - x^2]
    + (-7*(443461319400297 + 769578385719245*x^2 + 5759669531250*x^4)/(51539607552*(x^2 - 1)^3)*EllipticK[1 - x^2] - 7*(593392726778521 + 622065492794146*x^2 + 3341155078125*x^4)/(25769803776*(x^2 - 1)^4)*(EllipticE[1 - x^2] - x^2*EllipticK[1 - x^2]))*(64*DirichletBeta[8]/Pi + 16*Pi*DirichletBeta[6]*GI[0,6,x] + 4*Pi^3*DirichletBeta[4]*GI[0,6,0,6,x] + Pi^5*Catalan*GI[0,6,0,6,0,6,x] + 1/8*Pi^7*GI[0,6,0,6,0,6,0,5,x]) - 7*(593392726778521 + 622065492794146*x^2 + 3341155078125*x^4)/(25769803776*(x^2 - 1)^4)*(-8*I*Pi^2*DirichletBeta[6]*GI[6,x] - 2*I*Pi^4*DirichletBeta[4]*GI[6,0,6,x] - 1/2*I*Pi^6*Catalan*GI[6,0,6,0,6,x] - 1/16*I*Pi^8*GI[6,0,6,0,6,0,5,x])/EllipticK[1 - x^2]
    - (1288368994781218052505600 + 20718188535920411300862401*x^2 + 4333007447248806058982430*x^4 - 19523283103290293109*x^6 + 30161563098019290*x^8 - 6306355440000*x^10)/(36820926427299840000*(x^2 - 1)^3)*(8*Catalan/Pi + Pi*GI[0,5,x])*EllipticK[1 - x^2]
    - 7*(2487148597329057242369 + 4115163244559044248194*x^2 + 114595139528956848261*x^4 - 32640344655552*x^6)/(13359066277478400*(x^2 - 1)^4)*((EllipticE[1 - x^2] - x^2*EllipticK[1 - x^2])*(32*DirichletBeta[4]/Pi + 8*Pi*Catalan*GI[0,6,x] + Pi^3*GI[0,6,0,5,x]) + (-4*I*Pi^2*Catalan*GI[6,x] - 1/2*I*Pi^4*GI[6,0,5,x])/EllipticK[1 - x^2])
    - (694696198180913814725373167 + 1519690022452850622952509842*x^2 + 69839350429158671952797823*x^4 - 32210689016481285096*x^6 + 113743357215523560*x^8 - 25225421760000*x^10)/(147283705709199360000*(x^2 - 1)^4)*((EllipticE[1 - x^2] - x^2*EllipticK[1 - x^2])*(8*Catalan/Pi + Pi*GI[0,5,x]) - 1/2*I*Pi^2*GI[5,x]/EllipticK[1 - x^2])
  )
  (* partial waves l = 2,...,4: (2l+1) JacobiP[l-2,0,4,1-2x^2] times numbers, see the header *)
  (* l = 2 *)
  + 5*(-2977/113400*Pi*Log[2] - 2/75*Pi*Zeta[3] + 390022987/1852200000*Pi - 1177/283500*Pi^3 - 214/7875*I*Zeta[3] + 5788749737/20837250000*I + 306911/7441875*I*Pi^2 + 2/3375*I*Pi^4 + (Log[2*eps] + EulerGamma)*(-137677/2205000*Pi - 28852811/416745000*I - 428/70875*I*Pi^2) + (Log[2*eps] + EulerGamma)^2*(107/23625*Pi + 11449/2480625*I))
  (* l = 3 *)
  + 7*JacobiP[1,0,4,1-2*x^2]*(-1/198450*Pi*Log[2] + 649/33339600*Pi + 1183001/35006580000*I + 1/297675*I*Pi^2 + (Log[2*eps] + EulerGamma)*(-1/198450*Pi - 13/4167450*I))
  (* l = 4 *)
  + 9*JacobiP[2,0,4,1-2*x^2]*(1/350065800*I)
);
