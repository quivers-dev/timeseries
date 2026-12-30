# Clocks

A recording and the events that it responds to are usually timed by different devices, and an analysis of the recording depends on knowing how the two time bases are related. `clocks` represents such time bases in [QVR](https://quivers.dev/reference/qvr/) programs. Each clock has a type and a run, so that a time read on one clock cannot be used as a time on another until a checked map has converted it.

Each module is a [literate program](https://quivers.dev/reference/qvr/literate-modules/) whose tests `qvr test` runs.

## Getting started

Use Quivers >=0.99 with its `layers` extra and Python 3.14 or later. In a checkout, set the `clocks` dependency of a local project to the path of this package before running `qvr lock`, and then import `clocks` in a QVR module. The [first worked example](src/clocks/examples/finite_coordinates.qvr.md) is a short module with a runnable test, which shows the import and one call.

For a project that resolves the package from the registry, install Quivers and run `qvr add` from the directory containing the project's `qvr.toml`. No version of `clocks` has been published, so this route applies only once a release exists.

```sh
python -m pip install 'quivers[layers]>=0.99'
qvr add clocks
```

## Interface

The package has four principal abstractions. A `Clock` is a metric or an ordinal time base tied to one run. A `ClockMap` is a strictly increasing affine or piecewise affine map between two metric clocks in one run. A `Grid` and a `Placement` assign times on a metric clock to sample indices and to ordinal ticks, respectively, and a `Timeline` is a type of times ordered as a total preorder, of which the times of one clock in one run are an instance.

Every exported function has the empty effect row. The one exported program, `jitter` in `clocks.sync`, has the type `Pair -> Real 1` and scores its observations, and `jitter_log_likelihood` checks a fit, handles that effect, and returns the log weight as the value of a `Result`. Every checked operation returns a `Result` whose error is a constructor of `Problem`, which the [root module](src/clocks.qvr.md) tabulates.

The type checker guarantees that a reading or a map of one clock domain is not used for another. Whether two clocks belong to the same run, and whether the numbers in a map, grid, or table are valid, is checked when the program runs. The constructors of clocks and maps are exported for pattern matching, and a value built with them directly bypasses those checks until it is validated.

The client chooses the clock domains, the tolerance on drift that a map must meet, the tolerance on alignment between grids, and the estimator for a fit. The table lists each public module with its main exports and the mathematics that it implements.

| Module | Provides | Mathematical content |
|---|---|---|
| [`clocks`](src/clocks.qvr.md) | `Clock`, `Tick`, `Run`, `Problem`, `metric`, `finite`, `same_run`, `same_metric` | metric clocks with a unit in seconds; ordinal clocks |
| [`clocks.maps`](src/clocks/maps.qvr.md) | `ClockMap`, `affine`, `piecewise`, `piecewise_prefix`, `validate`, `at`, `invert`, `shift` | increasing affine and piecewise affine maps with knots held in columns, closed under inversion |
| [`clocks.composition`](src/clocks/composition.qvr.md) | `compose`, `agree` | composition of maps, with the composite's knots $\{x_i\} \cup \{f^{-1}(x'_j)\}$; agreement at given readings |
| [`clocks.sync`](src/clocks/sync.qvr.md) | `Fit`, `least_squares`, `repeated_median`, `fitted`, `ClockFit`, `LeastSquares`, `RepeatedMedian`, `from_pairs`, `jitter`, `jitter_log_likelihood`, `from_offsets`, `from_drift`, `segmentwise` | least-squares and repeated-median fits to matched readings, as two instances of one estimator signature; the Gaussian jitter model whose maximum-likelihood fit is least squares; maps from recorded offsets and drift |
| [`clocks.grids`](src/clocks/grids.qvr.md) | `Rate`, `Grid`, `Times`, `Placement`, `grid`, `times`, `channel_times`, `nearest`, `ratio`, `subgrid`, `placement`, `placed`, `cumulative` | rational-rate grids $t_i = t_0 + iq/p$; order-preserving placements of ordinal ticks held as columns of ticks and times |
| [`clocks.timelines`](src/clocks/timelines.qvr.md) | `Timeline`, `Order`, `ExtendedTimeline`, `Top`, `MetricRun`, `MetricTimeline`, `MetricTimes`, `ExtendedMetricTimeline`, `ExtendedMetricTimes`, `OrdinalRun`, `OrdinalTimeline`, `OrdinalTicks` | types of times ordered as a total preorder, with or without a top, and the counts of the failures of those laws; the times of one metric clock, with or without the reading $+\infty$, and the ticks of one ordinal clock in one run as instances |

[`timecourse`](../timecourse/README.md) places events, intervals, and samples on these clocks.

## Examples

- [Checking clock coordinates](src/clocks/examples/finite_coordinates.qvr.md) checks which numbers a clock can read. The expected observation is that `finite` holds of zero and fails of negative infinity.

## Checks

Run `qvr ci source --member clocks` at the workspace root to stage dependencies and check this package. With a lockfile in this package directory, `qvr test --no-cache src` runs the tests of every literate module.

The tests check each operation on a few hand-computed inputs, and each kind of refusal on at least one input. They cover drift bounds on fitted slopes, the evaluation of a piecewise map inside and beyond its knots, the origin tolerance and the end of a fine grid in the subgrid search, and degenerate units. Comparisons of floating-point results use an absolute tolerance of $10^{-12}$ or exact equality, and two tests of the repeated median run under exact arithmetic.

Properties over listed values check that `invert` undoes a map, that a composite applies its maps in turn and that composition is associative, that rate quotients are reduced and multiply along a chain of rates, and that both fits move with a line added to the targets. They also check that the times of one metric clock, with and without the time `never()`, and the ticks of one ordinal clock form a total preorder. The associativity comparison allows $10^{-9}$ relative to the time, the rate property runs under exact arithmetic, the order properties compare counts of failures with zero, and the others allow $10^{-12}$ relative to the values compared.

A further test checks, on five pairs, that the jitter log likelihood at the least-squares fit equals its profile value and that raising the scale or the offset lowers it. Another checks that `jitter_log_likelihood` refuses a perfect fit, a spread that is not finite, and a coefficient that is not finite.

The type checker's refusals cannot be tests of a module, since a module that contains one does not check. The host check `checks/test_refusals.py` requires that a time of one clock is refused where a time of another is expected and that a time cannot be built from a bare reading. Run `python -m pytest -q checks` in this package directory, which needs pytest beside Quivers.

There is no independent numerical reference. The expected values are constants written in each test, and the prose beside the test derives them from the formulas of the module.

## Versions

The manifest gives version 0.1.0 and requires Quivers 0.99 or later. No version of the package has been published. See the [changelog](CHANGELOG.md) for changes and migration notes.

## License

The package is distributed under the MIT License. The [license file](LICENSE) names Aaron Steven White as the copyright holder.
