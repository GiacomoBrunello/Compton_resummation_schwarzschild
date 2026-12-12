(*
=====================================================================
Resummed Gravitational Compton Scattering off Schwarzschild Black Holes
=====================================================================
Authors: Giacomo Brunello, Leonardo Juliano, Mario Meo
=====================================================================

This ancillary file provides the helicity-preserving N-matrix element
at 2PM, phaseN[2,1], the exact term of order eps^2 of

N_{++} = Sum_n phaseN[n,1] .

The helicity-reversing element is given in npm_PM/npm_2PM.m.

The following variables appear:

- G        : Newton's constant
- m        : mass of the black hole
- \[Omega] : frequency of the wave
- \[Theta] : scattering angle

- eps = 2 G m \[Omega]
- x   = Sin[\[Theta]/2] ,  0 < x < 1

For questions regarding the paper or this file, please contact the authors.
*)

phaseN[2,1] = (2*Pi/\[Omega])*(1 - x^2)^2*eps^2*(
  Pi*(
    (15 + 28*x + 15*x^2)/(16*x*(x + 1)^4)
  )
);
