# Add Two Objective Lists

Add Two Objective Lists

## Usage

``` r
# S3 method for class 'objlist'
e1 + e2
```

## Arguments

- e1, e2:

  [objlist](https://dmodverse.github.io/dMod2/reference/objlist.md)s, or
  `NULL`, in which case the other operand is returned.

## Value

An [objlist](https://dmodverse.github.io/dMod2/reference/objlist.md).

## Details

Gradients and Hessians are matched by parameter name; entries of a
parameter missing in one operand are zero there, and a `NULL` Hessian is
omitted. Numeric attributes are added, with zero for an absent one. The
`chi2` contributions are summed per `attrName` of their objective: one
`attrName` yields one attribute `chi2`, several yield one
`chi2_<attrName>` each.

## Examples

``` r
## Two priors on overlapping parameters
obj1 <- constraintL2(mu = c(a = 0, b = 0), sigma = 1)
obj2 <- constraintL2(mu = c(b = 1, c = 1), sigma = 1)

## Gradients and Hessians are matched by parameter name
total <- obj1(c(a = 1, b = 2)) + obj2(c(b = 2, c = 3))
total$value
#> [1] 10
total$gradient
#> a b c 
#> 2 6 4 
```
