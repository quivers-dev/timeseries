# Changelog

## 0.1.0

- Compute event and held-value responses and history-dependent recovery.
- Represent lag bases by their values, integrals, and support, and add finite-impulse-response bases, splines, and continuous-time kernels.
- Evaluate design arrays on a metric clock and apply recorded filters separately within each segment.
- Evaluate causal event kernels that depend on the current mark and the event's strictly earlier history.
- Compute predictors from event tables with one ordered window reduction, and keep stream, table, and history encodings in separate modules.
- Give Fourier, spline, and linear-system bases modules of their own, and check knot and lag order by comparing adjacent entries.
- Add Hann-tapered Fourier bases with analytic integrals.
- Propagate drive cross-spectra through linear continuous and discrete state dynamics.
