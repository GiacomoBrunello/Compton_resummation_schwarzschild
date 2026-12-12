(*
=====================================================================
Resummed Gravitational Compton Scattering off Schwarzschild Black Holes
=====================================================================
Authors: Giacomo Brunello, Leonardo Juliano, Mario Meo
=====================================================================

This ancillary file provides the helicity-reversing N-matrix element
at 9PM, phaseN[9,-1], the exact term of order eps^9 of

N_{+-} = Sum_n phaseN[n,-1] .

The helicity-preserving element is given in npp_PM/npp_9PM.m.

The following variables appear:

- G        : Newton's constant
- m        : mass of the black hole
- \[Omega] : frequency of the wave
- \[Theta] : scattering angle

- eps = 2 G m \[Omega]
- x   = Sin[\[Theta]/2] ,  0 < x < 1

The result is written in terms of the multiple polylogarithms

- G[a1,...,an,z] = Integrate[G[a2,...,an,t]/(t-a1), {t,0,z}]
- G[z] = 1

with

- z = 1-x^2
- ak = 0, 1

For questions regarding the paper or this file, please contact the authors.
*)

phaseN[9,-1] = (2*Pi/\[Omega])*x^4*eps^9*(
    ((232282280945/104976)*x^2 + (-596759324425/419904)*x^4 + (105154939087/7558272)*x^6)/x^8
  + (-232282280945/104976 + (62045603345/23328)*x^2 + (-1335429931/1944)*x^4 + (1063925561/419904)*x^6)/x^8*(G[0,1,1-x^2] + 1/6*Pi^2)
  + (-1332311365/1458 + (99074107/108)*x^2 + (-55051745/324)*x^4 + (3091355/11664)*x^6)/x^8*(G[0,1,0,1,1-x^2] + 1/6*Pi^2*G[0,1,1-x^2] + 7/360*Pi^4)
  + (-15971285/81 + (3140485/18)*x^2 + (-204004/9)*x^4 + (4019/324)*x^6)/x^8*(G[0,1,0,1,0,1,1-x^2] + 1/6*Pi^2*G[0,1,0,1,1-x^2] + 7/360*Pi^4*G[0,1,1-x^2] + 31/15120*Pi^6)
  + (-177200/9 + (45928/3)*x^2 + (-3280/3)*x^4 + (1/9)*x^6)/x^8*(G[0,1,0,1,0,1,0,1,1-x^2] + 1/6*Pi^2*G[0,1,0,1,0,1,1-x^2] + 7/360*Pi^4*G[0,1,0,1,1-x^2] + 31/15120*Pi^6*G[0,1,1-x^2] + 127/604800*Pi^8)
  + (-232282280945/104976 + (7193804090/6561)*x^2 + (-7957051289/1259712)*x^4)/x^6*G[1,1-x^2]
  + (-1332311365/1458 + (527603197/1458)*x^2 + (-15519433/17496)*x^4)/x^6*(G[1,0,1,1-x^2] + 1/6*Pi^2*G[1,1-x^2])
  + (-15971285/81 + (5349140/81)*x^2 + (-63341/972)*x^4)/x^6*(G[1,0,1,0,1,1-x^2] + 1/6*Pi^2*G[1,0,1,1-x^2] + 7/360*Pi^4*G[1,1-x^2])
  + (-177200/9 + (49184/9)*x^2 + (-44/27)*x^4)/x^6*(G[1,0,1,0,1,0,1,1-x^2] + 1/6*Pi^2*G[1,0,1,0,1,1-x^2] + 7/360*Pi^4*G[1,0,1,1-x^2] + 31/15120*Pi^6*G[1,1-x^2])
);
