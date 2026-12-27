# Colorblind-Safe Seed Colors

Okabe-Ito palette, extended to twenty colorblind-safe colors. The first
eight are the Okabe-Ito colors.

## Usage

``` r
dMod2_colors_cb
```

## Format

A character vector of 20 hex color codes.

## See also

[dMod2_colors](https://dmodverse.github.io/dMod2/reference/dMod2_colors.md),
[`dMod2_palette()`](https://dmodverse.github.io/dMod2/reference/dMod2_palette.md)

## Examples

``` r
barplot(rep(1, length(dMod2_colors_cb)), col = dMod2_colors_cb, border = NA, axes = FALSE)
```
