# Clocks

A recording and the events that it responds to are usually timed by different devices, and analyses of the recording depend on knowing how the two are related. `clocks` represents such time bases in [QVR](https://quivers.dev/reference/qvr/) programs. Each clock has a type and a run, so that a time read from one clock cannot be used as a time on another until a checked map has converted it.

Each module is a [literate program](https://quivers.dev/reference/qvr/literate-modules/) whose examples `qvr test` checks.

## Add to a QVR project

Install Quivers with the `layers` extra using Python 3.14 or later, and run `qvr add` from the directory containing your project's `qvr.toml`.

```sh
python -m pip install 'quivers[layers]>=0.90'
qvr add clocks
```

## What the package provides

| Module | Provides | Mathematical content |
|---|---|---|
| [`clocks`](clocks.qvr.md) | `Clock`, `Tick`, `Run`, `metric`, `same_run` | metric clocks with a unit in seconds; ordinal clocks |
| [`clocks.maps`](clocks/maps.qvr.md) | `ClockMap`, `affine`, `piecewise`, `piecewise_prefix`, `at`, `invert` | increasing affine and piecewise affine maps with knots held in columns, closed under inversion |
| [`clocks.composition`](clocks/composition.qvr.md) | `compose`, `agree` | composition of maps, with the composite's knots $\{x_i\} \cup \{f^{-1}(x'_j)\}$; agreement at given readings |
| [`clocks.grids`](clocks/grids.qvr.md) | `grid`, `times`, `nearest`, `subgrid`, `placement`, `cumulative` | rational-rate grids $t_i = t_0 + iq/p$; order-preserving placements of ordinal ticks held as columns of ticks and times |
| [`clocks.sync`](clocks/sync.qvr.md) | `least_squares`, `repeated_median`, `from_offsets`, `from_drift`, `segmentwise` | linear and repeated-median fits to matched readings |

## Related packages

[`timecourse`](https://github.com/quivers-dev/timeseries/tree/main/packages/timecourse) places events, intervals, and samples on these clocks.

[MIT license](LICENSE) · [References](REFERENCES.md) · [Changelog](CHANGELOG.md)
