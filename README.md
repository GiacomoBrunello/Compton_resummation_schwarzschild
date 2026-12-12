# Resummed Gravitational Compton Scattering off Schwarzschild Black Holes: ancillary files

Giacomo Brunello, Leonardo Juliano, Mario Meo

arXiv: [2612.17204](https://arxiv.org/abs/2612.17204) [gr-qc]

N-matrix elements of gravitational Compton scattering off a Schwarzschild black hole, order by order in the
post-Minkowskian expansion. Each file is a Mathematica file whose header defines its content.

| Folder | Files | Content |
|---|---|---|
| `npp_PM/` | `npp_<n>PM.m`, n = 1…60; `npp_<n>PM.m.gz`, n = 61…68; `npp_<n>PM.m.xz`, n = 69, 70 | helicity-preserving element `phaseN[n,1]` |
| `npm_PM/` | `npm_<n>PM.m`, n = 1…100 | helicity-reversing element `phaseN[n,-1]` (zero at even n) |

The files `npp_<n>PM.m.gz` and `npp_<n>PM.m.xz` are compressed (over 100 MB unzipped): run `gunzip npp_PM/*.gz` and
`unxz npp_PM/*.xz` before loading.

## Variables

- `eps = 2 G m ω`
- `x = Sin[θ/2]`, 0 < x < 1
- `N_{±} = Sum_n phaseN[n,±1]`

## Functions

`npm_PM`: multiple polylogarithms

- `G[a1,...,an,z] = Integrate[G[a2,...,an,t]/(t-a1), {t,0,z}]`
- `z = 1-x^2`
- `ak = 0, 1`

`npp_PM`: iterated integrals

- `GI[i1,...,ik,x] = Integrate[f[i1][z] GI[i2,...,ik][z], {z, I Infinity, tau}]`
- `tau = I EllipticK[x^2]/EllipticK[1-x^2]`
- `K = EllipticK[1-x^2]`

of the seven differential 1-forms f[i] dτ:

| i | f[i] dτ | in x |
|---|---|---|
| 0 | dτ | (iπ/2) dx / (x (1−x²) K²) |
| 1 | θ₂⁴ dτ | (2i/π) dx/x |
| 2 | θ₄⁴ dτ | (2i/π) x dx/(1−x²) |
| 3 | θ₃² θ₄² dτ | (2i/π) dx/(1−x²) |
| 4 | θ₂⁴ θ₃² dτ | (4i/π²) K dx/x |
| 5 | θ₂⁴ θ₄² dτ | (4i/π²) K dx |
| 6 | θ₂⁴ θ₄⁴ dτ | (8i/π³) K² x dx |

In the files with odd n > 50, the values at x = 1 of the depth-two and of the elliptic iterated integrals are
written as symbols `cC[j,k]` and `cQ[j,m]`. Each of these files defines them, in terms of `Pi`, `Log[2]`,
`Zeta[k]`, `Catalan` and `DirichletBeta[k]`, by the rules `boundaryConstants[n]` given before the result:

- `phaseN[n,1] /. boundaryConstants[n]`
