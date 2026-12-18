# Time courses

A model of language comprehension assigns values to words, and a recording assigns values to moments. Relating the two requires deciding when each value applies and knowing whether it could have been computed by then. `timecourse` represents timed events, intervals, and samples in [QVR](https://quivers.dev/reference/qvr/) programs, and it records with each derived value how much of the input the value depends on. An analysis can thus place a predictor on an acquisition clock and check that it does not anticipate its evidence.

Each module is a [literate program](https://quivers.dev/reference/qvr/literate-modules/) whose examples `qvr test` checks.

## Add to a QVR project

Install Quivers with the `layers` extra, which `timecourse.layers` and `timecourse.sessions` use, with Python 3.14 or later, and run `qvr add` from the directory containing your project's `qvr.toml`.

```sh
python -m pip install 'quivers[layers]>=0.90'
qvr add timecourse
```

## What the package provides

| Module | Provides | Mathematical content |
|---|---|---|
| [`timecourse`](timecourse.qvr.md) | `Stream`, `Mark`, `validate`, `map_payload`, `through`, `admissible` | events as measures, held values, and samples; evidence cuts; admissibility $t \geq \pi(k) - \epsilon$ |
| [`timecourse.conversion`](timecourse/conversion.qvr.md) | `convert`, `onsets`, `offsets`, `merge` | streams carried along increasing clock maps; onsets, offsets and unions of extents |
| [`timecourse.alignment`](timecourse/alignment.qvr.md) | `Anchor`, `place`, `amplitudes` | allocation of a value over times with shares that sum to one, conserving its total mass |
| [`timecourse.series`](timecourse/series.qvr.md) | `Series`, `layout`, `to_samples`, `onto`, `decimate`, `restrict` | sampled arrays with missing values and segments |
| [`timecourse.reconstruction`](timecourse/reconstruction.qvr.md) | `hold`, `held`, `interpolate` | zero-order hold and linear interpolation between samples |
| [`timecourse.intervals`](timecourse/intervals.qvr.md) | `relate`, `converse`, `intersect`, `clip`, `within` | Allen's thirteen interval relations; converse as a checked involution |
| [`timecourse.epochs`](timecourse/epochs.qvr.md) | `epochs`, `baseline`, `lock` | windows locked to events and baseline subtraction |
| [`timecourse.layers`](timecourse/layers.qvr.md) | `equally`, `Projection` | equal-share anchors from a [Layers](https://layers.pub) token alignment and a table of acquisition times |
| [`timecourse.sessions`](timecourse/sessions.qvr.md) | `spans`, `stream_map` | spans and stream clock maps from Layers session records |

## Related packages

[`clocks`](https://github.com/quivers-dev/timeseries/tree/main/packages/clocks) defines the clocks and the maps between them, and [`convolution`](https://github.com/quivers-dev/timeseries/tree/main/packages/convolution) computes the response to a stream.

[MIT license](LICENSE) · [References](REFERENCES.md) · [Changelog](CHANGELOG.md)
