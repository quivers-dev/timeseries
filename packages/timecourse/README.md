# Time courses

A model of language comprehension assigns values to words, and a recording assigns values to moments. Relating the two requires deciding when each value applies and knowing whether it could have been computed by then. `timecourse` represents timed events, intervals and samples in [QVR](https://quivers.dev/reference/qvr/) programs, and it records with each derived value how much of the input the value depends on. An analysis can thus place a predictor on an acquisition clock and check that the predictor does not anticipate its evidence.

Each module is a [literate program](https://quivers.dev/reference/qvr/literate-modules/) whose tests `qvr test` runs.

## Getting started

Use Quivers 0.91 or later with its `layers` extra, which `timecourse.layers` and `timecourse.sessions` need. In a checkout, set the `timecourse` dependency of a local project to the path of this package and run `qvr lock`. A module then imports the root as `import timecourse as T` and a submodule by its dotted name, as in `import timecourse.intervals as I`. The [first worked example](src/timecourse/examples/touching_intervals.qvr.md) is a short module with a runnable test, which shows the import and one call. The commands for a project that resolves the package from a registry are given under [Add to a QVR project](#add-to-a-qvr-project).

## Interface

The package has four principal abstractions. A `Stream` is a list of timed entries on one metric clock, and its type records whether the entries are point events, held intervals or samples. A `Mark` is a value with an occurrence identifier and an availability on an ordinal evidence clock. An `Anchor` assigns a share of a mark to one time. A `Series` is a masked array of samples on a grid, with segment restarts and a processing history.

No operation has an effect. An operation that can refuse its input returns a `Result` whose error is a `Problem`, and it reports the first check that fails in an order that its module states. The type checker guarantees that streams on different clock domains or with different supports are not mixed and that the arrays of a series agree in shape. Conditions on times, shares, masks and runs are checked when the program runs. The constructors of streams and series are exported for pattern matching, and a value built with them directly is unchecked until it is validated.

The client chooses the clock domains, the tolerances for admissibility and for placement on a grid, the end time of a hold, the shares of an allocation, and the lead, length and baseline of an epoch. The table lists each public module with its main exports and the mathematics that it implements.

| Module | Provides | Mathematical content |
|---|---|---|
| [`timecourse`](src/timecourse.qvr.md) | `Stream`, `Mark`, `Problem`, `validate`, `map_payload`, `map_values`, `through`, `admissible` | events as measures, held values, and samples; evidence cuts; admissibility $t \geq \pi(k) - \epsilon$ |
| [`timecourse.conversion`](src/timecourse/conversion.qvr.md) | `convert`, `onsets`, `offsets`, `merge` | streams moved along increasing clock maps; onsets, offsets and unions of extents |
| [`timecourse.alignment`](src/timecourse/alignment.qvr.md) | `Anchor`, `place`, `amplitudes` | allocation of a value over times with shares that sum to one, conserving its total mass |
| [`timecourse.series`](src/timecourse/series.qvr.md) | `Series`, `series`, `layout`, `to_samples`, `onto`, `decimate`, `restrict` | sampled arrays with missing values and segments |
| [`timecourse.reconstruction`](src/timecourse/reconstruction.qvr.md) | `hold`, `held`, `interpolate` | zero-order hold and linear interpolation between samples |
| [`timecourse.intervals`](src/timecourse/intervals.qvr.md) | `relate`, `converse`, `intersect`, `clip`, `within` | Allen's thirteen interval relations; converse as a checked involution |
| [`timecourse.epochs`](src/timecourse/epochs.qvr.md) | `epochs`, `baseline`, `lock` | windows locked to events and baseline subtraction |
| [`timecourse.layers`](src/timecourse/layers.qvr.md) | `equally`, `Projection` | equal-share anchors from a [Layers](https://layers.pub) token alignment and a table of acquisition times |
| [`timecourse.sessions`](src/timecourse/sessions.qvr.md) | `spans`, `stream_map` | spans and stream clock maps from Layers session records |

### Add to a QVR project

Install Quivers with the `layers` extra using Python 3.14 or later, and run `qvr add` from the directory that contains the project's `qvr.toml`.

```sh
python -m pip install 'quivers[layers]>=0.90'
qvr add timecourse
```

### Related packages

[`clocks`](https://github.com/quivers-dev/timeseries/tree/main/packages/clocks) defines the clocks and the maps between them, and [`convolution`](https://github.com/quivers-dev/timeseries/tree/main/packages/convolution) computes the response to a stream.

[MIT license](LICENSE) · [References](src/timecourse.qvr.md#package-references) · [Changelog](CHANGELOG.md)

## Examples

- [Intersecting intervals at a boundary](src/timecourse/examples/touching_intervals.qvr.md) asks whether two intervals that share only an endpoint overlap. The expected observation is that `intersect` returns nothing for $[0, 1)$ and $[1, 2)$ and returns $[1, 2)$ for $[0, 2)$ and $[1, 3)$.

## Checks

Run `qvr ci source --member timecourse` at the workspace root to stage the sibling dependency `clocks` and check this package. With a lockfile in this package directory, `qvr test --no-cache src` runs the tests of every literate module.

The tests check each operation on a few hand-computed inputs and most kinds of refusal on one input each, and the prose beside each test says which cases it leaves unexercised. Comparisons use exact equality where the arithmetic is exact and an absolute tolerance of $10^{-12}$ for interpolated values and for times read from Layers records. There is no independent numerical reference, since the expected values are constants written in each test.

Two checks go beyond single cases, both in `timecourse.intervals`. A finite model checks that `converse` is an involution at each of the thirteen relations, and a property checks at 256 assignments of endpoints that exchanging two intervals gives the converse relation.

## Versions

The manifest gives version 0.2.0 and requires Quivers 0.91 or later. See the [changelog](CHANGELOG.md) for changes and migration notes.

## License

The package is distributed under the MIT License. The [license file](LICENSE) names Julian Grove and Aaron Steven White as the copyright holders.
