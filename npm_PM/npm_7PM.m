(*
=====================================================================
Resummed Gravitational Compton Scattering off Schwarzschild Black Holes
=====================================================================
Authors: Giacomo Brunello, Leonardo Juliano, Mario Meo
=====================================================================

This ancillary file provides the helicity-reversing N-matrix element
at 7PM, phaseN[7,-1], the exact term of order eps^7 of

N_{+-} = Sum_n phaseN[n,-1] .

The helicity-preserving element is given in npp_PM/npp_7PM.m.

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

phaseN[7,-1] = (2*Pi/\[Omega])*x^4*eps^7*(
    ((-1765621/54)*x^2 + (4800017/216)*x^4 + (-2304269/3888)*x^6)/x^8
  + (1765621/54 + (-1429433/36)*x^2 + (1333825/126)*x^4 + (-18631/168)*x^6)/x^8*(G[0,1,1-x^2] + 1/6*Pi^2)
  + (37240/3 + (-256892/21)*x^2 + (45551/21)*x^4 + (-569/63)*x^6)/x^8*(G[0,1,0,1,1-x^2] + 1/6*Pi^2*G[0,1,1-x^2] + 7/360*Pi^4)
  + (13164/7 + (-10938/7)*x^2 + (156)*x^4 + (-1/7)*x^6)/x^8*(G[0,1,0,1,0,1,1-x^2] + 1/6*Pi^2*G[0,1,0,1,1-x^2] + 7/360*Pi^4*G[0,1,1-x^2] + 31/15120*Pi^6)
  + (1765621/54 + (-926179/54)*x^2 + (1268857/4536)*x^4)/x^6*G[1,1-x^2]
  + (37240/3 + (-5086)*x^2 + (2266/63)*x^4)/x^6*(G[1,0,1,1-x^2] + 1/6*Pi^2*G[1,1-x^2])
  + (13164/7 + (-4356/7)*x^2 + (11/7)*x^4)/x^6*(G[1,0,1,0,1,1-x^2] + 1/6*Pi^2*G[1,0,1,1-x^2] + 7/360*Pi^4*G[1,1-x^2])
);
