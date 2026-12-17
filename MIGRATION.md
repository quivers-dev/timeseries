# Moving from `timecourse` and `response_models` 0.1

The Time Series workspace groups the clock, event, and observation packages that replace `timecourse` and `response_models` from [Parser Linking 0.1.0](https://github.com/aaronstevenwhite/parser-linking/tree/v0.1.0/packages). This guide gives the module that replaces each group of calls, and it describes the edits that require a decision about clocks, evidence, or the observation model.

## Event times and acquisition times

In the earlier `timecourse`, records named the run and the clock. In [`clocks`](packages/clocks/README.md), `clocks.Clock[C](Metric)` represents a metric clock with a domain `C` and a scale in seconds. `clocks.Run` identifies the session and run, and `clocks.maps.affine` checks the mapping between two domains. Choose the domain before placing events, since it determines which acquisitions can be used with them. The [`timecourse` migration guide](packages/timecourse/MIGRATION.md) lists the changes to its calls.

To record when a parser value becomes available, put a `clocks.Tick[V]` on its mark and use `timecourse.through` with a cut in the same domain `V`. [`timecourse.alignment.place`](packages/timecourse/timecourse/alignment.qvr.md) assigns each mark to an occurrence's anchors, and `amplitudes` applies the anchors' shares. After this step, [`convolution.encode`](packages/convolution/convolution/encode.qvr.md) evaluates the response at the acquisition times. Point and interval predictors use the same basis.

## Response laws

| Earlier module | Target calls |
| --- | --- |
| `response_models.encoding` | `convolution.triangle_value` evaluates a triangular kernel. `convolution.encode.sample_points` evaluates a kernel on timed entries. `encode_points` and `encode_intervals` take a basis and a typed acquisition grid. `fmri.response.double_gamma` takes both gamma components and the lag. The earlier parameters are in the [SPM12 response example](packages/fmri/fmri/examples/spm_response.qvr.md). |
| `response_models.likelihood` | `chronometry.events` scores durations, and `chronometry.choice` scores Boolean choices. `reading.sequences` combines fixation choice and duration. `observation.series` scores residual series, and `observation.mixture` mixes the likelihoods of full recordings. |
| `response_models.electromagnetic` | `electrophysiology.forward` projects source trajectories with their preprocessing chain, and `eeg.forward` and `meg.forward` provide the modality-specific operators. `convolution.adaptation.recovery` retains the adaptation function. |
| `response_models.hemodynamics` | `fmri.vascular.Compose` combines the [classic example’s](packages/fmri/fmri/examples/classic_vascular.qvr.md) components, and `fmri.response.Linearized` obtains its first-order response and integral. The state uses the model's component alphabet. Use that alphabet for state readouts and derivative tensors. |

The EEG example in Parser Linking scores average-referenced data in coordinates on the [retained subspace](packages/electrophysiology/electrophysiology/preprocess.qvr.md). Changing the reference or sensor operator requires applying it to the data, lead field, and covariance together. The fMRI example scores residuals with [stationary AR(1) noise](packages/observation/observation/series.qvr.md). Likelihoods computed with the earlier packages are comparable only if these choices are the same.
