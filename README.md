# sigalt-mesh3d-r

*[Leer en español](README.es.md)* · Python version: [sigalt-mesh3d-py](https://github.com/lutjanus/sigalt-mesh3d-py)

**Morphometrics from 3D meshes: size, surface area, volume and measurement error**

Batch metrics for OBJ/PLY/STL meshes of shells, corals, bones or artefacts: repair of fragments split at texture seams, oriented and axis-aligned bounding boxes, surface area, open boundaries and volume (exact for closed meshes, flagged when an opening is capped), and technical error of measurement from repeated scans.

## Installation

```r
# install.packages("remotes")
remotes::install_github("lutjanus/sigalt-mesh3d-r")
library(sigaltMesh3d)
```

Dependencies: geometry.

## Usage

```r
library(sigaltMesh3d)
mesh_metrics("scans/arg_01.obj")                                   # one mesh
mesh_batch("scans/", out = "shells.csv", specimens = "specimens.csv")   # folder + repeatability (TEM)
```

From the terminal:

```bash
Rscript "$(Rscript -e 'cat(system.file("scripts", "mesh_metrics.R", package = "sigaltMesh3d"))')" ...
```

Each function is documented in its source file under `R/`.

## Notes

- Same calculations as the Python version, written in R. On identical inputs both give the same numbers (checked to ~1e-7 or better for every deterministic function).
- Steps that draw random numbers (background points, folds, bootstraps, Monte Carlo) use each language's own generator, so they match in distribution, not draw by draw.
- Random Forest and BRT use the R packages randomForest and gbm (scikit-learn in Python): same settings and balancing, different implementations.
- Mesh readers (OBJ, STL ASCII/binary, PLY ASCII/binary) are written in this package; no external mesh library is needed.

## Tests

```r
testthat::test_local()   # synthetic data only
```

## Related repositories

[computer vision](https://github.com/lutjanus/sigalt-vision-py), [species distribution](https://github.com/lutjanus/sigalt-sdm-py) · [R](https://github.com/lutjanus/sigalt-sdm-r), [niche](https://github.com/lutjanus/sigalt-niche-py) · [R](https://github.com/lutjanus/sigalt-niche-r), [habitats](https://github.com/lutjanus/sigalt-habitats-py) · [R](https://github.com/lutjanus/sigalt-habitats-r), [statistics](https://github.com/lutjanus/sigalt-stats-py) · [R](https://github.com/lutjanus/sigalt-stats-r), [Monte Carlo economics](https://github.com/lutjanus/sigalt-econ-py) · [R](https://github.com/lutjanus/sigalt-econ-r)

## Citation and licence

MIT licence. Cite this software as in [CITATION.cff](CITATION.cff) (add the Zenodo DOI after the first release), together with the methods you used: Perini et al. (2005) for the technical error of measurement.
