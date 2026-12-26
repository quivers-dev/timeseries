# Clocks

A recording and the events that it responds to are usually timed by different devices, and an analysis of the recording depends on knowing how the two time bases are related. `clocks` represents such time bases in [QVR](https://quivers.dev/reference/qvr/) programs. Each clock has a type and a run, so that a time read from one clock cannot be used as a time on another until a checked map has converted it.

Each module is a [literate program](https://quivers.dev/reference/qvr/literate-modules/) whose tests `qvr test` runs.

## Getting started

Use Quivers >=0.98 with its `layers` extra and Python 3.14 or later. In a checkout, set the `clocks` dependency of a local project to the path of this package before running `qvr lock`, and then import `clocks` in a QVR module. The [first worked example](src/clocks/examples/finite_coordinates.qvr.md) is a short module with a runnable test, which shows the import and one call.

For a project that resolves the package from the registry, install Quivers and run `qvr add` from the directory containing the project's `qvr.toml`. No version of `clocks` has been published, so this route applies only once a release exists.

```sh
python -m pip install 'quivers[layers]>=0.98'
qvr add clocks
```

## Interface

The package has three principal abstractions. A `Clock` is a metric or an ordinal time base tied to one run. A `ClockMap` is a strictly increasing affine or piecewise affine map between two metric clocks in one run. A `Grid` and a `Placement` assign times on a metric clock to sample indices and to ordinal ticks, respectively.

No function has an effect. The one exported program, `jitter`, scores its observations, and `jitter_log_likelihood` handles that score and returns the log weight as a number. Every checked operation returns a `Result` whose error is a constructor of `Problem`, which the [root module](src/clocks.qvr.md) tabulates. The type checker guarantees that a reading or a map of one clock domain is not used for another. Whether two clocks belong to the same run, and whether the numbers in a map, grid, or table are valid, is checked when the program runs. The constructors of clocks and maps are exported for pattern matching, and a value built with them directly bypasses those checks until it is validated.

The client chooses the clock domains, the tolerance on drift that a map must meet, the tolerance on alignment between grids, and the estimator for a fit. The table lists each public module with its main exports and the mathematics that it implements.

| Module | Provides | Mathematical content |
|---|---|---|
| [`clocks`](src/clocks.qvr.md) | `Clock`, `Tick`, `Run`, `Problem`, `metric`, `finite`, `same_run`, `same_metric` | metric clocks with a unit in seconds; ordinal clocks |
| [`clocks.maps`](src/clocks/maps.qvr.md) | `ClockMap`, `affine`, `piecewise`, `piecewise_prefix`, `validate`, `at`, `invert`, `shift` | increasing affine and piecewise affine maps with knots held in columns, closed under inversion |
| [`clocks.composition`](src/clocks/composition.qvr.md) | `compose`, `agree` | composition of maps, with the composite's knots $\{x_i\} \cup \{f^{-1}(x'_j)\}$; agreement at given readings |
| [`clocks.sync`](src/clocks/sync.qvr.md) | `Fit`, `least_squares`, `repeated_median`, `fitted`, `ClockFit`, `LeastSquares`, `RepeatedMedian`, `from_pairs`, `jitter`, `jitter_log_likelihood`, `from_offsets`, `from_drift`, `segmentwise` | least-squares and repeated-median fits to matched readings, as two instances of one estimator signature; the Gaussian jitter model that least squares maximizes; maps from recorded offsets and drift |
| [`clocks.grids`](src/clocks/grids.qvr.md) | `Rate`, `Grid`, `Times`, `Placement`, `grid`, `times`, `channel_times`, `nearest`, `ratio`, `subgrid`, `placement`, `placed`, `cumulative` | rational-rate grids $t_i = t_0 + iq/p$; order-preserving placements of ordinal ticks held as columns of ticks and times |
| [`clocks.timelines`](src/clocks/timelines.qvr.md) | `Timeline`, `Order`, `MetricRun`, `MetricTimeline`, `MetricTimes`, `OrdinalRun`, `OrdinalTimeline`, `OrdinalTicks` | types of times ordered as a total preorder, with the count of failures of that law; the times of one metric clock and the ticks of one ordinal clock in one run as instances |

[`timecourse`](../timecourse/README.md) places events, intervals, and samples on these clocks.

## Examples

- [Checking clock coordinates](src/clocks/examples/finite_coordinates.qvr.md) checks which numbers a clock can read. The expected observation is that `finite` holds of zero and fails of negative infinity.

## Checks

Run `qvr ci source --member clocks` at the workspace root to stage dependencies and check this package. With a lockfile in this package directory, `qvr test --no-cache src` runs the tests of every literate module.

The tests check each operation on a few hand-computed inputs, and each kind of refusal on at least one input. They cover drift bounds on fitted slopes, the evaluation of a piecewise map inside and beyond its knots, the origin tolerance and the end of a fine grid in the subgrid search, and degenerate units. Comparisons of floating-point results use an absolute tolerance of $10^{-12}$ or exact equality, and one test of the repeated median runs under exact arithmetic.

Properties over listed values check that `invert` undoes a map, that a composite applies its maps in turn and that composition is associative, that rate quotients are reduced and multiply along a chain of rates, and that both fits move with a line added to the targets. The associativity comparison allows $10^{-9}$ relative to the time, the rate property runs under exact arithmetic, and the others allow $10^{-12}$ relative to the values compared. A further test checks that the least-squares fit attains the maximum of the jitter log likelihood.

There is no independent numerical reference. The expected values are constants written in each test, and the prose beside the test derives them from the formulas of the module.

## Versions

The manifest gives version 0.1.0 and requires Quivers 0.98 or later. No version of the package has been published. See the [changelog](CHANGELOG.md) for changes and migration notes.

## License

The package is distributed under the MIT License. The [license file](LICENSE) names Aaron Steven White as the copyright holder.
