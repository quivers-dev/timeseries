# Changelog

## 0.1.0

- Define nominal clock domains, run identifiers, and ordinal ticks.
- Check positive affine and piecewise affine maps, including the run and
  intermediate clock units when composing maps. Hold piecewise knots and
  placement tables in tensor columns, check every adjacent pair at once, and
  compose maps by sorting and deduplicating their knots.
- Construct finite rational-rate grids, compare grid alignment, and place
  ordinal ticks using cumulative durations or a table of times.
- Estimate affine and segmentwise calibrations from matched readings. Recover
  an affine map from a recorded offset and drift.
- Fit segmentwise calibrations with segment sums over the start mask.
- Fit a repeated median with bounded slope selection and the `median` builtin. Exclude duplicate
  source readings from each row and average the middle two slopes in
  even-length rows.
