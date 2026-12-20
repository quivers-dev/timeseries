# Changelog

## 0.2.0

- Parameterize streams by metric domain and marks by evidence domain. Record
  each stream's extent and check evidence availability against a clock
  placement.
- Move clock definitions and calibrations to `clocks`. Convert stream
  extents and entries through checked maps from that package.
- Add sampled series, interval relations and windows, and event-locked
  epochs with a baseline operation.
- Read Layers temporal annotations and session stream calibrations in
  `timecourse.sessions`. Derive equal-share anchors in `timecourse.layers`
  from token matches and a table of acquisition times held as two columns.
- Convert, derive and merge streams in `timecourse.conversion`, and hold or
  interpolate samples in `timecourse.reconstruction`.
- Check that the Allen converse is an involution with a finite model, and
  that exchanging two intervals gives the converse relation with a property.
- Validate streams, allocate marks, hold and interpolate samples with folds
  that keep the first problem, and compute epoch checks, baselines and
  decimated segment starts with tensor reductions.

## 0.1.0

- [`timecourse`](src/timecourse.qvr.md) represents streams of point events, intervals, and samples on a named clock, with each value carrying its occurrence and availability. It validates times, restricts a stream to an evidence cut, converts a stream by an affine calibration that must name the stream's clock, and holds samples over a declared extent.
- [`timecourse.alignment`](src/timecourse/alignment.qvr.md) allocates a mark to one or more anchors by shares that sum to one, and it names the occurrence whose anchors are missing or incomplete.
- [`timecourse.layers`](src/timecourse/layers.qvr.md) derives anchors with equal shares from a checked Layers token alignment and a table of acquisition times.
