# Changelog

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.2.0] - Unreleased

### Added

- [`timecourse.series`](src/timecourse/series.qvr.md) adds sampled series, [`timecourse.intervals`](src/timecourse/intervals.qvr.md) adds interval relations and windows, and [`timecourse.epochs`](src/timecourse/epochs.qvr.md) adds event-locked epochs with a baseline operation.
- [`timecourse.sessions`](src/timecourse/sessions.qvr.md) reads Layers temporal annotations and the calibrations of session streams. `timecourse.layers` derives equal-share anchors from token matches and a table of acquisition times held as two columns.
- [`timecourse.reconstruction`](src/timecourse/reconstruction.qvr.md) holds samples or interpolates between them.
- `timecourse.intervals` checks with a finite model that the Allen converse is an involution, and checks with a property that exchanging two intervals gives the converse relation.

### Changed

- Streams are parameterized by the domain of their metric clock, and marks by the domain of their evidence clock. A stream records its extent, and `admissible` checks the availability of each mark against a clock placement.
- Clock definitions and calibrations are in `clocks`. [`timecourse.conversion`](src/timecourse/conversion.qvr.md) converts the entries and the extent of a stream through a checked clock map from that package, derives onsets and offsets, and merges streams.
- Validation, allocation, holding and interpolation are folds that return the first problem in list order. The checks of epochs, the baselines and the segment starts of a decimated series are tensor reductions.

## [0.1.0] - 2026-12-14

### Added

- [`timecourse`](src/timecourse.qvr.md) represents streams of point events, intervals, and samples on a named clock, in which each value has an occurrence and an availability. It validates times, restricts a stream to an evidence cut, converts a stream by an affine calibration that must name the stream's clock, and holds samples over a declared extent.
- [`timecourse.alignment`](src/timecourse/alignment.qvr.md) allocates a mark to one or more anchors by shares that sum to one, and it names the occurrence whose anchors are missing or incomplete.
- [`timecourse.layers`](src/timecourse/layers.qvr.md) derives anchors with equal shares from a checked Layers token alignment and a table of acquisition times.
