# Changelog

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.2.0] - Unreleased

### Added

- [`timecourse.series`](src/timecourse/series.qvr.md) adds sampled series, [`timecourse.intervals`](src/timecourse/intervals.qvr.md) adds interval relations and windows, and [`timecourse.epochs`](src/timecourse/epochs.qvr.md) adds event-locked epochs with a baseline operation.
- [`timecourse.sessions`](src/timecourse/sessions.qvr.md) reads Layers temporal annotations and the calibrations of session streams.
- [`timecourse.reconstruction`](src/timecourse/reconstruction.qvr.md) holds samples or interpolates between them.
- `timecourse.intervals` checks with a finite model that the Allen converse is an involution, and checks with a property that exchanging two intervals gives the converse relation.

### Changed

- **Breaking.** A stream is typed by the domain of its metric clock and a mark by the domain of its evidence clock. `Stream[A, s]` is now `Stream[P, C0, s]`, `Mark[A]` is now `Mark[A, V]`, and the availability of a mark is a `clocks.Tick[V]` where it was an `Int`. A stream also records its extent, and `admissible` checks the availability of each mark against a clock placement. A client adds the clock domains to its stream and mark types and builds each availability as a tick.
- **Breaking.** Clock definitions and calibrations are in `clocks`. The records `timecourse.Clock` and `timecourse.Affine` and the functions `same_clock` and `finite` are no longer exported. A client builds a clock with `clocks.metric` and an affine calibration with `clocks.maps.affine`, and it imports `finite` from `clocks`. See [Lineage](#lineage).
- **Breaking.** `timecourse.convert` is now [`timecourse.conversion.convert`](src/timecourse/conversion.qvr.md), which takes a checked `clocks.maps.ClockMap` in place of an `Affine` record and converts the extent of a stream with its entries. The module also derives onsets and offsets and merges streams. `timecourse.hold` is now [`timecourse.reconstruction.hold`](src/timecourse/reconstruction.qvr.md). A client changes both imports and passes a clock map.
- **Breaking.** `timecourse.layers.equally` takes the table of acquisition times as two columns of one static length, `target_positions : Int[Fin r]` and `target_times : Real[Fin r]`, where it took a list of pairs `D.List[Int * Real]`. A client passes the two columns separately.
- Validation, allocation, holding and interpolation return the first problem in list order.

## [0.1.0] - 2026-12-14

### Added

- [`timecourse`](src/timecourse.qvr.md) represents streams of point events, intervals, and samples on a named clock, in which each value has an occurrence and an availability. It validates times, restricts a stream to an evidence cut, converts a stream by an affine calibration that must name the stream's clock, and holds samples over a declared extent.
- [`timecourse.alignment`](src/timecourse/alignment.qvr.md) allocates a mark to one or more anchors by shares that sum to one, and it names the occurrence whose anchors are missing or incomplete.
- [`timecourse.layers`](src/timecourse/layers.qvr.md) derives anchors with equal shares from a checked Layers token alignment and a table of acquisition times.

## Lineage

- The clock record, the affine calibration and the finiteness check of `timecourse` 0.1.0 moved to the [`clocks`](https://github.com/quivers-dev/timeseries/tree/main/packages/clocks) package of this workspace in 0.2.0: `timecourse.Clock` became `clocks.Clock`, `timecourse.Affine` became a `clocks.maps.ClockMap` built by `clocks.maps.affine`, and `timecourse.finite` became `clocks.finite`. A project that used them adds `clocks` as a dependency.
