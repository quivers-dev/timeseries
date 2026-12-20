# Changelog

## 0.1.0

- Score whole-response mixtures from vectors of log weights and log likelihoods, with derivatives shared equally between tied alternatives.
- Score Gaussian AR(1) and independent series from response, mean and mask vectors.
- Define the `SeriesNoise` interface with observed-sample masks and stationary segment starts. Use `ConditionalSeriesNoise` for exact conditional prediction under independent Gaussian, AR, and ARMA noise.
- Add exact Gaussian companion-state scoring for AR and ARMA(1,1) in `observation.series.arma`, and Student innovation scoring under the base model's observation mask.
