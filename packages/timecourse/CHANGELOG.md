# Changelog

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.2.0] - 2026-12-30

### Added

- [`timecourse`](src/timecourse.qvr.md) adds the extent of a stream, as `Extent` with the constructors `Declared` and `Undeclared`, and the problems `OutsideExtent` and `UndeclaredExtent`. It adds the readers `clock_of`, `extent_of`, `entries_of`, `start_of`, and `payload_of`, exports `first_issue`, and adds `map_payload`, which maps the payloads of a stream of any support. `admissible` checks the availability of each mark against a clock placement and a tolerance, and it refuses a stream with `Anticipates`.
- [`timecourse.conversion`](src/timecourse/conversion.qvr.md) adds `onsets` and `offsets`, which derive point streams from an interval stream, and `merge`, which joins two streams on one clock.
- [`timecourse.epochs`](src/timecourse/epochs.qvr.md) adds event-locked epochs with `epochs`, a baseline operation with `baseline`, and the clock map of one event with `lock`.
- [`timecourse.intervals`](src/timecourse/intervals.qvr.md) adds Allen's interval relations with `relate` and `converse`, the intersection of two intervals with `intersect`, and the windows `clip` and `within`. `relate` reads the relation from the order of the endpoints through the exported `configuration` and `classify`. `composes` reads an entry of the composition table from a deduction over the order of endpoints and returns a `Verdict`, which is `Holds`, `Fails`, or `Undecided`. The models `AllenConverse` and `AllenClassification` state that the converse is an involution and that classifying an exchanged configuration gives the converse reading, and a property checks that exchanging two intervals gives the converse relation.
- [`timecourse.reconstruction`](src/timecourse/reconstruction.qvr.md) adds `held`, which holds samples to the closing bound of a declared extent, and `interpolate`, which interpolates linearly between samples.
- [`timecourse.series`](src/timecourse/series.qvr.md) adds sampled series with `Series` and `series`, the predecessors of `layout`, conversion to and from sampled streams with `to_samples` and `onto`, and `decimate` and `restrict`.
- [`timecourse.sessions`](src/timecourse/sessions.qvr.md) adds `spans`, which reads Layers temporal annotations, and `stream_map`, which reads the calibration of a session stream.

### Changed

- **Breaking.** A stream is typed by the domain of its metric clock and a mark by the domain of its evidence clock. `Stream[A, s]`, whose entries each held a `Mark[A]`, is `Stream[Mark[A, V], C0, s]`, an instance of `Stream[P, C0, s]`, whose entries hold a payload of any type `P`. `Mark[A]` is `Mark[A, V]`, the availability of a mark is a `clocks.Tick[V]` where it was an `Int`, and `through` takes its cut as a tick. A stream is built with the constructor `Stream(clock, extent, entries)` where it was a record with the fields `clock` and `entries`. A client adds the clock domains to its stream and mark types, builds each availability as a tick, and builds and matches streams with the constructor.
- **Breaking.** Clock definitions and calibrations are in `clocks`. The records `timecourse.Clock` and `timecourse.Affine` and the functions `same_clock` and `finite` are not exported, and the problems `WrongClock` and `InvalidClockMap` are replaced by `TimeProblem`, which wraps a `clocks.Problem`. A client builds a clock with `clocks.metric` and an affine calibration with `clocks.maps.affine`, imports `finite` from `clocks`, and matches `TimeProblem` where it matched either problem. See [Lineage](#lineage).
- **Breaking.** `timecourse.convert` is [`timecourse.conversion.convert`](src/timecourse/conversion.qvr.md), which takes a checked `clocks.maps.ClockMap` in place of an `Affine` record and converts the extent of a stream with its entries. `timecourse.hold` is [`timecourse.reconstruction.hold`](src/timecourse/reconstruction.qvr.md). A client changes both imports and passes a clock map. See [Lineage](#lineage).
- **Breaking.** `hold` returns `InvalidInterval` for an end that does not exceed the last sample time, where it returned `NonIncreasingSamples`. It returns `InvalidTime` for a sample time that is not finite wherever that sample stands in the stream, where it returned whichever of `InvalidTime` and `NonIncreasingSamples` the samples met first in order. A client that matches the problems of `hold` changes its cases for these two inputs.
- **Breaking.** `timecourse.layers.equally` takes the table of acquisition times as two columns of one static length, `target_positions : Int[Fin r]` and `target_times : Real[Fin r]`, where it took a list of pairs `D.List[Int * Real]`. A client passes the two columns separately.

## [0.1.0] - 2026-12-14

### Added

- [`timecourse`](src/timecourse.qvr.md) represents streams of point events, intervals, and samples on a named clock, in which each value has an occurrence and an availability. It validates times, restricts a stream to an evidence cut, converts a stream by an affine calibration that must name the stream's clock, and holds samples over a declared extent.
- [`timecourse.alignment`](src/timecourse/alignment.qvr.md) allocates a mark to one or more anchors by shares that sum to one, and it reports the occurrence whose anchors are missing or incomplete.
- [`timecourse.layers`](src/timecourse/layers.qvr.md) derives anchors with equal shares from a checked Layers token alignment and a table of acquisition times.

## Lineage

- Pending, unreleased. Package derivation of `@quivers.dev/clocks` 0.1.0 from `timecourse` 0.1.0. The clock record, the affine calibration, and the finiteness check of `timecourse` 0.1.0 moved to the [`clocks`](../clocks/README.md) package of this workspace in 0.2.0: `timecourse.Clock` became `clocks.Clock`, `timecourse.Affine` became a `clocks.maps.ClockMap` built by `clocks.maps.affine`, and `timecourse.finite` became `clocks.finite`. A project that used them adds `clocks` as a dependency. The claim is declared with the first release of the workspace, and no record exists yet.
- 2026-12-17. Succession, established. The package moved from `@aaronstevenwhite.io/timecourse` to `@quivers.dev/timecourse` under the same name. The last release under the first account is 0.1.0, which `quivers.dev` republished with identical content, and 0.2.0 is published under `quivers.dev` alone. The record is `at://did:plc:f5ikyd5ukm7tugfwrqb5mbpq/dev.quivers.package.succession/3n4tbz7jlllyu`, with CID `bafyreigaeqqjwkuydcsauszxg7wymggcpkalz6ily2rj24lu7qffrjvp64`. The [workspace changelog](https://github.com/quivers-dev/timeseries/blob/v0.1.0/CHANGELOG.md#lineage) lists the related claims.
