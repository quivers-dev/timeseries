# Changelog

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.1.0] - Unreleased

### Added

- `fmri.acquisition` gives the times of volumes, slices, and microtime bins in an acquisition, and the acquisition that remains after volumes are discarded.
- `fmri.response` evaluates double-gamma responses, their onset and dispersion differences, and responses linearized from a vascular model, each with a closed-form integral.
- `fmri.glm` computes linear, separable, and multi-echo means. `Series` gives masked likelihoods, and `ConditionalSeries` scores held-out volumes under a noise model that has a conditional density.
- `fmri.design` constructs design columns, from normalized and modulated regressors to single-trial and psychophysiological interaction columns, and computes the efficiency of a design for a contrast.
- `fmri.nuisance` constructs discrete cosine drift, head motion, spike, and cardiac phase regressors.
- `fmri.noise` scores autoregressive noise with independent measurement error as an ARMA(1,1) process, including conditional scores, and returns the whitening transformation for a series with known covariance.
- `fmri.connectivity` computes structural equation covariances, beta-series correlations, and regional cross-spectra after vascular gain.
- `fmri.resting` measures the amplitude of low-frequency fluctuations in a band and its fraction of the total.
- `fmri.vascular` composes vascular models from a flow-inducing coupling, the balloon model, and classic, revised, or perfusion readouts, and linearizes them at rest.
- The examples state the SPM12 response and build a classic vascular model.
