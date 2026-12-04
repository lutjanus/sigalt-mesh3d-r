# sigalt-mesh3d-r

*[Read in English](README.md)* · Versión en Python: [sigalt-mesh3d-py](https://github.com/lutjanus/sigalt-mesh3d-py)

**Morfometría de mallas 3D: tamaño, área superficial, volumen y error de medición**

Métricas en lote para mallas OBJ/PLY/STL de conchas, corales, huesos o artefactos: reparación de fragmentos separados en las costuras de textura, cajas envolventes orientadas y alineadas a los ejes, área superficial, aberturas y volumen (exacto en mallas cerradas y marcado cuando se tapa una abertura), y error técnico de medición con escaneos repetidos.

## Instalación

```r
# install.packages("remotes")
remotes::install_github("lutjanus/sigalt-mesh3d-r")
library(sigaltMesh3d)
```

Dependencias: geometry.

## Uso

```r
library(sigaltMesh3d)
mesh_metrics("scans/arg_01.obj")                                   # one mesh
mesh_batch("scans/", out = "shells.csv", specimens = "specimens.csv")   # folder + repeatability (TEM)
```

Desde la terminal:

```bash
Rscript "$(Rscript -e 'cat(system.file("scripts", "mesh_metrics.R", package = "sigaltMesh3d"))')" ...
```

Cada función está documentada en su archivo dentro de `R/`.

## Notas

- Hace los mismos cálculos que la versión en Python, escritos en R. Con los mismos datos de entrada ambas dan las mismas cifras (comprobado hasta ~1e-7 o mejor en cada función determinista).
- Los pasos con números aleatorios (puntos de fondo, particiones, bootstrap, Monte Carlo) usan el generador de cada lenguaje, así que coinciden en distribución, no valor por valor.
- Random Forest y BRT usan los paquetes randomForest y gbm de R (scikit-learn en Python): misma configuración y balanceo, distinta implementación.
- Los lectores de mallas (OBJ, STL ASCII/binario, PLY ASCII/binario) están escritos en este paquete; no requiere otra librería de mallas.

## Pruebas

```r
testthat::test_local()   # solo datos sintéticos
```

## Repositorios relacionados

[visión](https://github.com/lutjanus/sigalt-vision-py), [distribución de especies](https://github.com/lutjanus/sigalt-sdm-py) · [R](https://github.com/lutjanus/sigalt-sdm-r), [nicho](https://github.com/lutjanus/sigalt-niche-py) · [R](https://github.com/lutjanus/sigalt-niche-r), [hábitats](https://github.com/lutjanus/sigalt-habitats-py) · [R](https://github.com/lutjanus/sigalt-habitats-r), [estadística](https://github.com/lutjanus/sigalt-stats-py) · [R](https://github.com/lutjanus/sigalt-stats-r), [Monte Carlo económico](https://github.com/lutjanus/sigalt-econ-py) · [R](https://github.com/lutjanus/sigalt-econ-r)

## Cita y licencia

Licencia MIT. Cita este software como indica [CITATION.cff](CITATION.cff) (agrega el DOI de Zenodo después de la primera versión), junto con los métodos que usaste: Perini et al. (2005) for the technical error of measurement.
