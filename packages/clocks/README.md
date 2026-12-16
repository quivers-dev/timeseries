# Clocks

A clock domain identifies a time base, and a run identifies one use of that
base. To compare a stimulus onset with a recording time, first give each
reading its domain and run. A clock map then converts those readings within
the run.

| Module | Operations |
|---|---|
| [clocks](clocks.qvr.md) | Define metric and ordinal clocks, check units, and compare runs |
| [clocks.maps](clocks/maps.qvr.md) | Evaluate, invert, and compose positive affine and piecewise affine calibrations |
| [clocks.grids](clocks/grids.qvr.md) | Define rational-rate grids and place ordinal ticks on a metric clock |
| [clocks.sync](clocks/sync.qvr.md) | Fit matched readings, recover a map from offsets and drift, and report residuals |

Each literate module contains QVR examples and tests. From a QVR project,
install the package using its publisher-qualified name. [QVR package guide](https://quivers.dev/reference/qvr/packages/)

```sh
qvr add @quivers.dev/clocks@0.1.0
```
