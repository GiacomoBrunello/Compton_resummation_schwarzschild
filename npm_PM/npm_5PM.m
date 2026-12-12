(*
=====================================================================
Resummed Gravitational Compton Scattering off Schwarzschild Black Holes
=====================================================================
Authors: Giacomo Brunello, Leonardo Juliano, Mario Meo
=====================================================================

This ancillary file provides the helicity-reversing N-matrix element
at 5PM, phaseN[5,-1], the exact term of order eps^5 of

N_{+-} = Sum_n phaseN[n,-1] .

The helicity-preserving element is given in npp_PM/npp_5PM.m.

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

phaseN[5,-1] = (2*Pi/\[Omega])*x^4*eps^5*(
    ((4501/9)*x^2 + (-14213/36)*x^4 + (96979/3240)*x^6)/x^8
  + (-4501/9 + (3803/6)*x^2 + (-2816/15)*x^4 + (113/20)*x^6)/x^8*(G[0,1,1-x^2] + 1/6*Pi^2)
  + (-152 + (732/5)*x^2 + (-24)*x^4 + (1/5)*x^6)/x^8*(G[0,1,0,1,1-x^2] + 1/6*Pi^2*G[0,1,1-x^2] + 7/360*Pi^4)
  + (-4501/9 + (2770/9)*x^2 + (-8093/540)*x^4)/x^6*G[1,1-x^2]
  + (-152 + (352/5)*x^2 + (-22/15)*x^4)/x^6*(G[1,0,1,1-x^2] + 1/6*Pi^2*G[1,1-x^2])
);
