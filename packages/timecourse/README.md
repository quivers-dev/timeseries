# Time courses

A model of language comprehension assigns values to words, and a recording assigns values to moments. Relating the two requires deciding when each value applies and knowing whether it could have been computed by then. `timecourse` represents timed events, intervals, and samples in [QVR](https://quivers.dev/reference/qvr/) programs, and it records with each derived value how much of the input the value depends on. An analysis can thus place a predictor on an acquisition clock and check that it does not anticipate its evidence.

Each module is a [literate program](https://quivers.dev/reference/qvr/literate-modules/) whose examples `qvr test` checks.

## Add to a QVR project

Install Quivers with the `layers` extra, which `timecourse.layers` uses, with Python 3.14 or later, and run `qvr add` from the directory containing your project's `qvr.toml`.

```sh
python -m pip install 'quivers[layers]>=0.90'
qvr add timecourse
```

## What the package provides

| Module | Provides | Mathematical content |
|---|---|---|
| [`timecourse`](timecourse.qvr.md) | `Stream`, `Mark`, `validate`, `convert`, `merge`, `through`, `admissible` | events as measures, held values, and samples; evidence cuts; admissibility $t \geq \pi(k) - \epsilon$ |
| [`timecourse.alignment`](timecourse/alignment.qvr.md) | `Anchor`, `place`, `amplitudes` | allocation of a value over times with shares that sum to one, conserving its total mass |
| [`timecourse.series`](timecourse/series.qvr.md) | `Series`, `layout`, `onto`, `hold`, `interpolate`, `decimate`, `restrict` | sampled arrays with missing values and segments; zero-order hold and linear interpolation |
| [`timecourse.intervals`](timecourse/intervals.qvr.md) | `relate`, `converse`, `intersect`, `clip`, `within` | Allen's thirteen interval relations |
| [`timecourse.epochs`](timecourse/epochs.qvr.md) | `epochs`, `baseline`, `lock` | windows locked to events and baseline subtraction |
| [`timecourse.layers`](timecourse/layers.qvr.md) | `equally`, `spans`, `stream_map` | anchors, spans, and clock maps from [Layers](https://layers.pub) records |

## Related packages

[`clocks`](https://github.com/quivers-dev/timeseries/tree/main/packages/clocks) defines the clocks and the maps between them, and [`convolution`](https://github.com/quivers-dev/timeseries/tree/main/packages/convolution) computes the response to a stream.

[MIT license](LICENSE) · [References](REFERENCES.md) · [Changelog](CHANGELOG.md) · [Migration from 0.1.0](MIGRATION.md)
