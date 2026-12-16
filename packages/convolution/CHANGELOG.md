# Changelog

## 0.1.0

- Factor event and held-value responses and history-dependent recovery out of `response_models` 0.1.0.
- Represent lag bases by their values, integrals, and support, and add finite-impulse-response bases, splines, and continuous-time kernels.
- Evaluate design arrays on a metric clock and apply recorded filters separately within each segment.
- Evaluate causal event kernels that depend on the current mark and the event's strictly earlier history.
- Add Hann-tapered Fourier bases with analytic integrals.
