# Plot methylation against expression

Scatter plot of beta value against expression for one gene from
[`methylation_expression()`](https://islam-ds.github.io/GeneCpGFinder/reference/methylation_expression.md),
using the probe with the most negative correlation unless `probe` is
given. Tumours are red, normals blue.

## Usage

``` r
plot_methylation_expression(x, gene, probe = NULL)
```

## Arguments

- x:

  Result of
  [`methylation_expression()`](https://islam-ds.github.io/GeneCpGFinder/reference/methylation_expression.md).

- gene:

  Gene to plot.

- probe:

  Optional probe ID.

## Value

`x`, invisibly.

## Examples

``` r
if (interactive()) {
me <- methylation_expression("GSTP1", "PRAD")
plot_methylation_expression(me, "GSTP1")
}
```
