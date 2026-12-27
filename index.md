# dMod2

dMod2 is a framework for dynamic modeling of reaction networks by
ordinary differential equations. Models are compiled to C/C++ with exact
derivatives, and the parameters are estimated from experimental data.

``` r

remotes::install_github("dModverse/dMod2")
```

## Documentation

- [Guide](https://dmodverse.github.io/dMod2/articles/guide-model.md):
  model definition, parameter estimation, profile likelihood and
  prediction uncertainty for the NFκB model of Oppelt et al. (2018),
  followed by mixed effects, sparse deviations, alignment, PEtab and
  remote computing.
- [Installation and
  troubleshooting](https://dmodverse.github.io/dMod2/articles/installation.md):
  compilers, Python, SBML, symident.
- [Migrating from
  dMod](https://dmodverse.github.io/dMod2/articles/migrating.md):
  changes with respect to dMod.
- [Methods](https://dmodverse.github.io/dMod2/articles/index.md):
  mathematical derivations and method comparisons.
- Example projects on GitHub, each with data, scripts, saved fits and a
  README: [NFκB signaling (Oppelt
  2018)](https://github.com/dModverse/dMod2/tree/master/examples/oppeltNPJSystBiolAppl2018),
  [JAK2-STAT5 signaling (Bachmann
  2011)](https://github.com/dModverse/dMod2/tree/master/examples/bachmannMSB2011),
  [STAT5 dimerization (Boehm
  2014)](https://github.com/dModverse/dMod2/tree/master/examples/boehmJProteomeRes2014),
  [IFN-α sensitization (Kok
  2020)](https://github.com/dModverse/dMod2/tree/master/examples/kokMSB2020),
  [Bile acid
  transport](https://github.com/dModverse/dMod2/tree/master/examples/bileAcidTransport),
  [Theophylline, warfarin and
  mavoglurant](https://github.com/dModverse/dMod2/tree/master/examples/pharmacometrics),
  [Target-mediated drug
  disposition](https://github.com/dModverse/dMod2/tree/master/examples/TMDD).
- [Reference](https://dmodverse.github.io/dMod2/reference/index.md):
  documentation of all exported functions.

The ODE backend is [cppDE](https://dmodverse.github.io/cppDE/), the
structural identifiability analysis is performed by the Python package
[symident](https://dmodverse.github.io/symident/).
