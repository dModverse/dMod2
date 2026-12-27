# Detect states that are structurally zero in steady state

Iterated three-layer test on the stoichiometric matrix of an `eqnlist`,
identical to the test in the steady-state solver of
[`steadyStates()`](https://dmodverse.github.io/dMod2/reference/steadyStates.md):

1.  *Neg-only column*: only outflux, the state is zero at steady state.

2.  *Pos-only column with single-state feeder*: each feeding flux
    vanishes at steady state; if the rate of a feeder involves exactly
    one state, that state is zero.

3.  *Sink cluster (LP)*: subsets whose combined mass decreases
    monotonically (mass-balance LP via
    [`lpSolve::lp`](https://rdrr.io/pkg/lpSolve/man/lp.html)).

For each zero-state the column is dropped, the state symbol is
substituted by `"0"` in the remaining rates and structurally zero
reactions are removed. The detection is repeated, since removals can
yield new zero-states. A state whose reactions have all been removed and
that is not part of a conserved moiety is a resting state; the steady
state does not determine the value.

## Usage

``` r
.zeroStatesFromSmatrix(eqnlist_obj)
```

## Arguments

- eqnlist_obj:

  An [eqnlist](https://dmodverse.github.io/dMod2/reference/eqnlist.md).

## Value

`list(zero_states, resting, eqnlist)` with the reduced system.
