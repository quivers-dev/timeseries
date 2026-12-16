# Changelog

## 0.1.0

- Define nominal clock domains, run identifiers, and ordinal ticks.
- Check positive affine and piecewise affine maps, including the run and
  intermediate clock units when composing maps.
- Construct finite rational-rate grids, compare grid alignment, and place
  ordinal ticks using cumulative durations or a table of times.
- Estimate affine and segmentwise calibrations from matched readings. Recover
  an affine map from a recorded offset and drift.
- Fit a repeated median with bounded slope selection. Exclude duplicate
  source readings from each row and average the middle two slopes in
  even-length rows.
