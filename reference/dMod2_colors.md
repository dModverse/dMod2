# Seed Colors of the dMod2 Palette

The ten qualitative dMod2 colors. They are not colorblind-safe, see
[`dMod2_palettes()`](https://dmodverse.github.io/dMod2/reference/dMod2_palettes.md)
for alternatives.

## Usage

``` r
dMod2_colors
```

## Format

A character vector of hex color codes.

## See also

[dMod2_colors_cb](https://dmodverse.github.io/dMod2/reference/dMod2_colors_cb.md),
[`dMod2_palette()`](https://dmodverse.github.io/dMod2/reference/dMod2_palette.md)

## Examples

``` r
barplot(rep(1, length(dMod2_colors)), col = dMod2_colors, border = NA, axes = FALSE)
```
