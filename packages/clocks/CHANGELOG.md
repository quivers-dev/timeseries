# Changelog

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.1.0] - Unreleased

### Added

- Define nominal clock domains, run identifiers, and ordinal ticks in
  `clocks`.
- Check positive affine and piecewise affine maps in `clocks.maps`, including
  the run and, when maps are composed in `clocks.composition`, the unit of the
  intermediate clock. Piecewise knots and placement tables are held in tensor
  columns, every adjacent pair is checked in one pass, and maps are composed
  by sorting and deduplicating their knots.
- Construct finite rational-rate grids in `clocks.grids`, test whether one
  grid is a subgrid of another, and place ordinal ticks using cumulative
  durations or a table of times.
- Estimate affine and segmentwise calibrations from matched readings in
  `clocks.sync`, and build an affine map from a recorded offset and drift.
- Fit segmentwise calibrations with segment sums over the start mask.
- Fit a repeated median with bounded slope selection. Duplicate source
  readings are excluded from each row, and the middle two slopes are averaged
  in rows with an even number of them.
