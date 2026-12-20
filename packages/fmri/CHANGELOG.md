# Changelog

## 0.1.0

- Give the times of volumes, slices, and microtime bins in an acquisition, and the acquisition that remains after discarding volumes.
- Evaluate double-gamma responses, their onset and dispersion differences, and responses linearized from a vascular model, each with a closed-form integral.
- Compose linear, separable, and multi-echo means. Use `Series` for masked likelihoods and `ConditionalSeries` to score held-out volumes under a noise model with a conditional density.
- Construct design columns, from normalized and modulated regressors to single-trial and psychophysiological interaction columns, and compute the efficiency of a design for a contrast.
- Construct discrete cosine drift, head motion, spike, and cardiac phase regressors.
- Score autoregressive noise with independent measurement error as an ARMA(1,1) process. The model supports conditional scores and a series with known covariance can be whitened.
- Compute structural equation covariances, beta-series correlations, and regional cross-spectra after vascular gain.
- Measure the amplitude of low-frequency fluctuations in a band and its fraction of the total.
- Compose vascular models from a flow-inducing coupling, the balloon model, and classic, revised, or perfusion readouts, and linearize them at rest.
- Include examples that state the SPM12 response and build a classic vascular model.
