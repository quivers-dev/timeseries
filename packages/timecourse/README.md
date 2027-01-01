# Time courses

A model of language comprehension assigns values to words, and a recording assigns values to moments. Relating the two requires deciding when each value applies and knowing whether it could have been computed by then. `timecourse` represents timed events, intervals, and samples in [QVR](https://quivers.dev/reference/qvr/) programs, and it records with each derived value how much of the input the value depends on. An analysis can thus place a predictor on an acquisition clock and check that the predictor does not anticipate its evidence.

Each module is a [literate program](https://quivers.dev/reference/qvr/literate-modules/) whose tests `qvr test` runs.

## Getting started

The package needs Python 3.14 or later and Quivers 0.100 or later with its `layers` extra, which `timecourse.layers` and `timecourse.sessions` use, and it depends on its sibling [`clocks`](../clocks/README.md). In a project that uses a checkout of this repository, set the `timecourse` dependency to the path of this package and run `qvr lock`. A module then imports the root as `import timecourse as T` and a submodule by its dotted name, as in `import timecourse.intervals as I`. The [worked example](src/timecourse/examples/touching_intervals.qvr.md) is a short module with a runnable test, which shows the import and one call.

In a project that resolves its dependencies from the registry, install Quivers with the `layers` extra and run `qvr add` from the directory that contains the project's `qvr.toml`, as in the commands below. The registry holds versions 0.1.0 and 0.2.0 of `timecourse`, and `qvr add timeseries/timecourse` gives 0.2.0, the version described here.

```sh
python -m pip install 'quivers[layers]>=0.100'
qvr add timeseries/timecourse
```

## Interface

The package has four principal abstractions. A `Stream` is a list of timed entries on one metric clock, and its type records whether the entries are point events, held intervals, or samples. A `Mark` is a value with an occurrence identifier and an availability on an ordinal evidence clock. An `Anchor` assigns a share of a mark to one time. A `Series` is a masked array of samples on a grid, with segment restarts and a processing history.

No operation has an effect. An operation that can refuse its input returns a `Result` whose error is a `Problem`, or a problem type of its own module in `timecourse.layers` and `timecourse.sessions`, and it reports the first check that fails in an order that its module states.

The type checker guarantees that streams on different clock domains or with different supports are not mixed and that the arrays of a series agree in shape. Conditions on times, shares, masks, and runs are checked when the program runs. The constructors of streams and series are exported for pattern matching, and a value built with them directly is unchecked until it is validated.

The client chooses the clock domains, the tolerances for admissibility and for placement on a grid, the end time of a hold, the shares of an allocation, and the lead, length, and baseline of an epoch. The table lists each public module with its main exports and the mathematics that it implements.

| Module | Provides | Mathematical content |
|---|---|---|
| [`timecourse`](src/timecourse.qvr.md) | `Stream`, `Timed`, `Extent`, `Mark`, `Problem`, `validate`, `map_payload`, `map_values`, `through`, `admissible` | events as measures, held values, and samples; evidence cuts; admissibility $t \geq \pi(k) - \epsilon$ |
| [`timecourse.alignment`](src/timecourse/alignment.qvr.md) | `Anchor`, `Allocated`, `place`, `amplitudes` | allocation of a value over times with shares that sum to one, conserving its total mass |
| [`timecourse.conversion`](src/timecourse/conversion.qvr.md) | `convert`, `onsets`, `offsets`, `merge` | streams moved along increasing clock maps; onsets, offsets, and unions of extents |
| [`timecourse.epochs`](src/timecourse/epochs.qvr.md) | `Epochs`, `Locked`, `epochs`, `baseline`, `lock` | windows locked to events and baseline subtraction |
| [`timecourse.intervals`](src/timecourse/intervals.qvr.md) | `Relation`, `relate`, `converse`, `configuration`, `classify`, `intersect`, `clip`, `within`, `Verdict`, `composes` | Allen's thirteen interval relations, read from the order of the endpoints; converse as a checked involution; the composition of two relations, derived by a deduction over the order of endpoints |
| [`timecourse.layers`](src/timecourse/layers.qvr.md) | `equally`, `Projection`, `Problem` | equal-share anchors from a [Layers](https://layers.pub) token alignment and a table of acquisition times |
| [`timecourse.reconstruction`](src/timecourse/reconstruction.qvr.md) | `hold`, `held`, `interpolate` | zero-order hold and linear interpolation between samples |
| [`timecourse.series`](src/timecourse/series.qvr.md) | `Series`, `Step`, `series`, `layout`, `to_samples`, `onto`, `decimate`, `restrict` | sampled arrays with missing values and segments |
| [`timecourse.sessions`](src/timecourse/sessions.qvr.md) | `spans`, `stream_map`, `RecordingProblem` | spans and stream clock maps from Layers session records |

[`clocks`](../clocks/README.md) defines the clocks and the maps between them, and [`convolution`](../convolution/README.md) computes the response to a stream.

## Examples

- [Intersecting intervals at a boundary](src/timecourse/examples/touching_intervals.qvr.md) checks that two intervals that share only an endpoint do not overlap. The expected observation is that `intersect` returns nothing for $[0, 1)$ and $[1, 2)$ and returns $[1, 2)$ for $[0, 2)$ and $[1, 3)$.

## Checks

Run `qvr ci source --member timecourse` at the workspace root to stage the sibling dependency `clocks` and check this package. With a lockfile in this package directory, `qvr test --no-cache src` runs the tests of every literate module.

The tests check each operation on a few hand-computed inputs and most kinds of refusal on one input each, and the prose beside each test says what the test checks and which cases it leaves unchecked. Comparisons use exact equality where the arithmetic is exact and an absolute tolerance of $10^{-12}$ for interpolated values and for times read from Layers records, except that the two times read on a clock in milliseconds are compared to within $10^{-9}$. There is no independent numerical reference for these tests, since the expected values are constants written in each test.

Three properties outside `timecourse.intervals` go beyond single cases. One checks in `timecourse` that mapping integer payloads preserves identities and composites on a stream of each support, at 9 assignments under exact arithmetic. One checks in `timecourse.alignment` that an allocation conserves the mass of a measure to within $10^{-9}$ relative to it, at 36 assignments, and one checks in `timecourse.conversion` that conversion respects the composition and the inversion of affine clock maps to within $10^{-12}$, also at 36. A test in `timecourse.conversion` checks the same two laws at two piecewise maps, for a stream of each support with a declared extent.

In `timecourse.intervals`, a property checks at 256 assignments of endpoints that exchanging two intervals gives the converse relation, and a second checks the equations of the models `AllenConverse` and `AllenClassification` at all thirteen relations and all 81 configurations. A test also compares all 169 rows of the derived composition table with the relations that three intervals on eight points realize, which it computes from the endpoint conditions without the deduction.

Run `python -m pytest -q checks` in this package directory for the host check, which needs pytest beside Quivers. `checks/test_theory_models.py` loads `timecourse.intervals` with the Quivers loader, which checks every equation of both models at every assignment of their finite carriers, since `qvr test` does not build the theory layer.

## Versions

The manifest gives version 0.2.0 and requires Quivers 0.100 or later and `clocks` 0.1.0. Version 0.1.0 is republished with the content it had under `@aaronstevenwhite.io/parser_linking/timecourse`, which is the root module, `timecourse.alignment`, and `timecourse.layers` only, and workspace release 0.1.0 publishes version 0.2.0. See the [changelog](CHANGELOG.md) for changes and migration notes.

## License

The package is distributed under the MIT License. The [license file](LICENSE) names Aaron Steven White as the copyright holder.
