(*
=====================================================================
Resummed Gravitational Compton Scattering off Schwarzschild Black Holes
=====================================================================
Authors: Giacomo Brunello, Leonardo Juliano, Mario Meo
=====================================================================

This ancillary file provides the helicity-reversing N-matrix element
at 1PM, phaseN[1,-1], the exact term of order eps^1 of

N_{+-} = Sum_n phaseN[n,-1] .

The helicity-preserving element is given in npp_PM/npp_1PM.m.

The following variables appear:

- G        : Newton's constant
- m        : mass of the black hole
- \[Omega] : frequency of the wave
- \[Theta] : scattering angle

- eps = 2 G m \[Omega]
- x   = Sin[\[Theta]/2] ,  0 < x < 1

For questions regarding the paper or this file, please contact the authors.
*)

phaseN[1,-1] = (2*Pi/\[Omega])*x^4*eps^1*(
    ((1)*x^6)/x^8
);
