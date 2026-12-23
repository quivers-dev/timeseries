# Time courses

A model of language comprehension assigns values to words, and a recording assigns values to moments. Relating the two requires deciding when each value applies and knowing whether it could have been computed by then. `timecourse` represents timed events, intervals and samples in [QVR](https://quivers.dev/reference/qvr/) programs, and it records with each derived value how much of the input the value depends on. An analysis can thus place a predictor on an acquisition clock and check that the predictor does not anticipate its evidence.

Each module is a [literate program](https://quivers.dev/reference/qvr/literate-modules/) whose tests `qvr test` runs.

## Getting started

Use Quivers 0.97 or later with its `layers` extra, which `timecourse.layers` and `timecourse.sessions` need. In a checkout, set the `timecourse` dependency of a local project to the path of this package and run `qvr lock`. A module then imports the root as `import timecourse as T` and a submodule by its dotted name, as in `import timecourse.intervals as I`. The [worked example](src/timecourse/examples/touching_intervals.qvr.md) is a short module with a runnable test, which shows the import and one call.

Install Quivers with the `layers` extra using Python 3.14 or later, and run `qvr add` from the directory that contains the project's `qvr.toml`. Version 0.1.0 of `timecourse` is the published one, and so this route gives the package described here only once version 0.2.0 has been published.

```sh
python -m pip install 'quivers[layers]>=0.97'
qvr add timecourse
```

## Interface

The package has four principal abstractions. A `Stream` is a list of timed entries on one metric clock, and its type records whether the entries are point events, held intervals or samples. A `Mark` is a value with an occurrence identifier and an availability on an ordinal evidence clock. An `Anchor` assigns a share of a mark to one time. A `Series` is a masked array of samples on a grid, with segment restarts and a processing history.

No operation has an effect. An operation that can refuse its input returns a `Result` whose error is a `Problem`, and it reports the first check that fails in an order that its module states. The type checker guarantees that streams on different clock domains or with different supports are not mixed and that the arrays of a series agree in shape. Conditions on times, shares, masks and runs are checked when the program runs. The constructors of streams and series are exported for pattern matching, and a value built with them directly is unchecked until it is validated.

The client chooses the clock domains, the tolerances for admissibility and for placement on a grid, the end time of a hold, the shares of an allocation, and the lead, length and baseline of an epoch. The table lists each public module with its main exports and the mathematics that it implements.

| Module | Provides | Mathematical content |
|---|---|---|
| [`timecourse`](src/timecourse.qvr.md) | `Stream`, `Timed`, `Extent`, `Mark`, `Problem`, `validate`, `map_payload`, `map_values`, `through`, `admissible` | events as measures, held values, and samples; evidence cuts; admissibility $t \geq \pi(k) - \epsilon$ |
| [`timecourse.alignment`](src/timecourse/alignment.qvr.md) | `Anchor`, `Allocated`, `place`, `amplitudes` | allocation of a value over times with shares that sum to one, conserving its total mass |
| [`timecourse.conversion`](src/timecourse/conversion.qvr.md) | `convert`, `onsets`, `offsets`, `merge` | streams moved along increasing clock maps; onsets, offsets and unions of extents |
| [`timecourse.epochs`](src/timecourse/epochs.qvr.md) | `Epochs`, `Locked`, `epochs`, `baseline`, `lock` | windows locked to events and baseline subtraction |
| [`timecourse.intervals`](src/timecourse/intervals.qvr.md) | `Relation`, `relate`, `converse`, `classify`, `intersect`, `clip`, `within`, `Verdict`, `composes` | Allen's thirteen interval relations; converse as a checked involution; the composition table, derived from the order of endpoints |
| [`timecourse.layers`](src/timecourse/layers.qvr.md) | `equally`, `Projection`, `Problem` | equal-share anchors from a [Layers](https://layers.pub) token alignment and a table of acquisition times |
| [`timecourse.reconstruction`](src/timecourse/reconstruction.qvr.md) | `hold`, `held`, `interpolate` | zero-order hold and linear interpolation between samples |
| [`timecourse.series`](src/timecourse/series.qvr.md) | `Series`, `Step`, `series`, `layout`, `to_samples`, `onto`, `decimate`, `restrict` | sampled arrays with missing values and segments |
| [`timecourse.sessions`](src/timecourse/sessions.qvr.md) | `spans`, `stream_map`, `RecordingProblem` | spans and stream clock maps from Layers session records |

[`clocks`](https://github.com/quivers-dev/timeseries/tree/main/packages/clocks) defines the clocks and the maps between them, and [`convolution`](https://github.com/quivers-dev/timeseries/tree/main/packages/convolution) computes the response to a stream.

## Examples

- [Intersecting intervals at a boundary](src/timecourse/examples/touching_intervals.qvr.md) checks that two intervals that share only an endpoint do not overlap. The expected observation is that `intersect` returns nothing for $[0, 1)$ and $[1, 2)$ and returns $[1, 2)$ for $[0, 2)$ and $[1, 3)$.

## Checks

Run `qvr ci source --member timecourse` at the workspace root to stage the sibling dependency `clocks` and check this package. With a lockfile in this package directory, `qvr test --no-cache src` runs the tests of every literate module.

The tests check each operation on a few hand-computed inputs and most kinds of refusal on one input each, and the prose beside each test says what the test checks. Comparisons use exact equality where the arithmetic is exact and an absolute tolerance of $10^{-12}$ for interpolated values and for times read from Layers records. There is no independent numerical reference, since the expected values are constants written in each test.

Three properties outside `timecourse.intervals` go beyond single cases. They check the laws of payload maps in `timecourse` at 9 assignments, the conservation of an allocated value in `timecourse.alignment` at 36, and the composition and inversion of conversions in `timecourse.conversion` at 36.

In `timecourse.intervals`, a property checks at 256 assignments of endpoints that exchanging two intervals gives the converse relation, and a second checks the equations of the models `AllenConverse` and `AllenClassification` at all thirteen relations and all 81 configurations. A test also compares every entry of the derived composition table with the relations that three intervals realize. The host check `checks/test_theory_models.py` loads the module with the Quivers loader, which checks every equation of both models at every assignment of their finite carriers, since `qvr test` does not build the theory layer.

## Versions

The manifest gives version 0.2.0 and requires Quivers 0.97 or later and `clocks` 0.1.0. Version 0.1.0 has been published, and version 0.2.0 has not. See the [changelog](CHANGELOG.md) for changes and migration notes.

## License

The package is distributed under the MIT License. The [license file](LICENSE) names Aaron Steven White as the copyright holder.
