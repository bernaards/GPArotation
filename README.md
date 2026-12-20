# GPArotation

Gradient projection algorithms for orthogonal and oblique rotation of
factor loadings in factor analysis, with many rotation criteria
(quartimax, varimax, oblimin, geomin, bifactor, target rotation and more)
and support for multiple random starts.

## Installation

The released version from CRAN:

```r
install.packages("GPArotation")
```

This repository holds the development version. It may be incomplete or
not working; please report any problems as an issue.

```r
# install.packages("remotes")
remotes::install_github("bernaards/GPArotation")
```

## Example

```r
library(GPArotation)
res <- oblimin(Harman8)
summary(res)
```

## Citation

If you use GPArotation, please cite:

Bernaards, C. A., & Jennrich, R. I. (2005). Gradient projection
algorithms and software for arbitrary rotation criteria in factor
analysis. *Educational and Psychological Measurement, 65*(5), 676–696.
https://doi.org/10.1177/0013164404272507

`citation("GPArotation")` gives the same reference in BibTeX format.
