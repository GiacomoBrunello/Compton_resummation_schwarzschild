(*
=====================================================================
Resummed Gravitational Compton Scattering off Schwarzschild Black Holes
=====================================================================
Authors: Giacomo Brunello, Leonardo Juliano, Mario Meo
=====================================================================

This ancillary file provides the helicity-reversing N-matrix element
at 3PM, phaseN[3,-1], the exact term of order eps^3 of

N_{+-} = Sum_n phaseN[n,-1] .

The helicity-preserving element is given in npp_PM/npp_3PM.m.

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

phaseN[3,-1] = (2*Pi/\[Omega])*x^4*eps^3*(
    ((-20/3)*x^2 + (25/3)*x^4 + (-121/54)*x^6)/x^8
  + (20/3 + (-10)*x^2 + (4)*x^4 + (-1/3)*x^6)/x^8*(G[0,1,1-x^2] + 1/6*Pi^2)
  + (20/3 + (-20/3)*x^2 + (11/9)*x^4)/x^6*G[1,1-x^2]
);
