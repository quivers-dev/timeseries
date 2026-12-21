# Changelog

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.1.0] - Unreleased

### Added

- `convolution` represents a lag basis by its kernel values, their integrals, and its bounds, and it provides triangular, box, tent, finite impulse response, and Erlang bases with operations that scale, delay, and stack them.
- `convolution.fourier`, `convolution.splines`, and `convolution.linear` provide Fourier bases, Hann-tapered Fourier bases with analytic integrals, tabulated and B-spline bases, and the impulse responses of linear systems. The spline constructors check the order of knots and lags by comparing adjacent entries.
- `convolution.encode` computes the responses to events and to held values at prediction times on a metric clock, for one input or for a design array of several.
- `convolution.tables` computes the same predictors from event tables with one ordered window reduction.
- `convolution.history` evaluates causal event kernels that depend on the current mark and on the events strictly before it, and `convolution.adaptation` computes history-dependent recovery.
- `convolution.filters` applies recorded filters separately within each segment.
- `convolution.transfer` propagates drive cross-spectra through linear continuous and discrete state dynamics.
