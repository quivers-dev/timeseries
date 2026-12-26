# Changelog

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.1.0] - Unreleased

### Added

- [`clocks`](src/clocks.qvr.md) defines `Clock`, a metric or ordinal time base with a nominal domain and a `Run`, the ordinal reading `Tick`, and the `Problem` type that every checked operation of the package returns. `metric` builds a metric clock from a finite positive unit in seconds, `finite` checks a real number, and `same_run` and `same_metric` compare clocks.
- [`clocks.maps`](src/clocks/maps.qvr.md) defines `ClockMap`, a strictly increasing affine or piecewise affine map between two metric clocks of one run. `affine`, `piecewise`, and `piecewise_prefix` check the run, the units, the knots, and an optional bound on drift, `validate` repeats the checks on an existing map, `at` evaluates a map, `invert` returns its inverse, and `shift` adds a constant to a clock.
- [`clocks.composition`](src/clocks/composition.qvr.md) provides `compose`, which composes two maps through a shared intermediate clock and checks that clock's run and unit, and `agree`, which compares two maps at given readings within a tolerance.
- [`clocks.sync`](src/clocks/sync.qvr.md) estimates a map from matched readings. `least_squares` and `repeated_median` return a `Fit`, the signature `ClockFit` has them as its instances `LeastSquares` and `RepeatedMedian`, and `fitted` and `from_pairs` turn a fit into a checked map. `from_offsets` and `from_drift` build a map from recorded offsets and from an offset with a drift, `segmentwise` fits each segment of a run separately, and the program `jitter` with `jitter_log_likelihood` gives the Gaussian log likelihood of a fit.
- [`clocks.grids`](src/clocks/grids.qvr.md) defines `Grid`, a constant-rate sampling grid with a rational `Rate`, and `Placement`, a table of ordinal ticks and their metric times. `grid`, `times`, `channel_times`, and `nearest` build and read a grid, `ratio` and `subgrid` decide whether one grid is a subgrid of another, and `placement`, `placed`, and `cumulative` build and read a placement.
- [`clocks.timelines`](src/clocks/timelines.qvr.md) defines `Timeline`, a type of times whose `before` must be a total preorder, and `Order`, which counts the failures of that law at three times. `MetricTimes` and `OrdinalTicks` give the times of one metric clock and the ticks of one ordinal clock, in one run, as sealed timelines whose times are made only by their `at`.

## Lineage

- Pending, unreleased. Package derivation of `@quivers.dev/clocks` 0.1.0 from `@aaronstevenwhite.io/timecourse` 0.1.0. `clocks` holds the clock record, the affine calibration and the finiteness check of that release: `timecourse.Clock` is `clocks.Clock`, `timecourse.Affine` is a `clocks.maps.ClockMap` built by `clocks.maps.affine`, and `timecourse.finite` is `clocks.finite`. `timecourse` continues at 0.2.0 without them, and its [changelog](https://github.com/quivers-dev/timeseries/blob/v0.1.0/packages/timecourse/CHANGELOG.md#lineage) has the corresponding entry. The claim is declared with the first release of the workspace, and no record exists yet. The [workspace changelog](https://github.com/quivers-dev/timeseries/blob/v0.1.0/CHANGELOG.md#lineage) lists the related claims.
