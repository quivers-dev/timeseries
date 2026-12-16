# Time courses

A parser reports a measure at an occurrence, and a recording reports a
signal at a time. A `Stream` records the metric clock, extent, and support of
its entries. When a payload is a `Mark`, it also records the occurrence and
the tick at which that measure became available. These two times let an
analysis place a predictor on an acquisition clock and check whether the
evidence was available when the predictor takes effect.

Use `through` to select marks available by an evidence tick and
`admissible` to check a stream against a placement of evidence ticks on its
metric clock. For instance, a parser's word-consumption ticks can be placed
at word offsets, making any predictor placed before its own offset
detectable.

| Module | Operations |
|---|---|
| [timecourse](timecourse.qvr.md) | Validate, merge, and convert typed streams. Cut or check evidence-bearing streams. |
| [timecourse.alignment](timecourse/alignment.qvr.md) | Allocate a marked value over anchors with shares that sum to one. |
| [timecourse.layers](timecourse/layers.qvr.md) | Derive anchors from token correspondences, read temporal annotations, and recover session-clock maps. |
| [timecourse.series](timecourse/series.qvr.md) | Represent sampled grids, missing observations, segment boundaries, and processing steps. Interpolate or hold samples under explicit rules. |
| [timecourse.intervals](timecourse/intervals.qvr.md) | Classify interval pairs and restrict streams to windows. |
| [timecourse.epochs](timecourse/epochs.qvr.md) | Lock clocks to events, extract windows on the sample grid, and subtract a baseline. |

Install Quivers with the `layers` extra to use `timecourse.layers`. From a
QVR project directory, add the package using its publisher-qualified name.
Quivers resolves `clocks` as a dependency. [QVR package guide](https://quivers.dev/reference/qvr/packages/)

```sh
qvr add @quivers.dev/timecourse@0.2.0
```

[Parser-linking migration](MIGRATION.md) records the 0.1.0 symbol mapping
and explains how to construct the new clock, mark, and stream types.
