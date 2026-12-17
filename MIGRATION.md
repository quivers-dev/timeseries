# Moving from `timecourse` and `response_models` 0.1

The Time Series workspace groups the clock, event, and observation packages that replace `timecourse` and `response_models` from [Parser Linking 0.1.0](https://github.com/aaronstevenwhite/parser-linking/tree/v0.1.0/packages). This guide gives the replacement for each export of `response_models`, and it describes the edits that require a decision about clocks, evidence, or the observation model.

## Event times and acquisition times

In the earlier `timecourse`, records named the run and the clock. In [`clocks`](packages/clocks/README.md), `clocks.Clock[C](Metric)` represents a metric clock with a domain `C` and a scale in seconds. `clocks.Run` identifies the session and run, and `clocks.maps.affine` checks the mapping between two domains. Choose the domain before placing events, since it determines which acquisitions can be used with them. The [`timecourse` migration guide](packages/timecourse/MIGRATION.md) lists the changes to its calls.

To record when a parser value becomes available, put a `clocks.Tick[V]` on its mark and use `timecourse.through` with a cut in the same domain `V`. [`timecourse.alignment.place`](packages/timecourse/timecourse/alignment.qvr.md) assigns each mark to an occurrence's anchors, and `amplitudes` applies the anchors' shares. After this step, [`convolution.encode`](packages/convolution/convolution/encode.qvr.md) evaluates the response at the acquisition times. Point and interval predictors use the same basis.

## Errors

`response_models.Problem` collected the errors of every module. Each package now reports its own. The likelihoods in `observation`, `chronometry`, and `reading` return [`observation.Problem`](packages/observation/observation.qvr.md), whose constructors `InvalidParameters`, `InvalidObservation`, and `NoAlternatives` keep their earlier meanings. The encodings return [`convolution.Problem`](packages/convolution/convolution.qvr.md), in which `TimeProblem` wraps a `timecourse.Problem` where `ClockProblem` did.

## `response_models.encoding`

| 0.1.0 symbol | Replacement | Change |
|---|---|---|
| `Kernel` | `convolution.Kernel` | Unchanged. |
| `triangle` | `convolution.triangle` | Returns a `convolution.Basis[1]`, which carries the kernel's integral, instead of a `Kernel`. |
| `triangle_value` | `convolution.triangle_value` | Unchanged. |
| `double_gamma` | `fmri.response.double_gamma` | Takes `fmri.response.GammaDifference.Parameters` before the lag. The [SPM12 response example](packages/fmri/fmri/examples/spm_response.qvr.md) gives the parameters of the earlier function. |
| `points` | `convolution.encode.encode_points` | Takes a basis, a stream, and a `clocks.grids.Times` in the stream's domain, in place of a clock, an array of times, and a kernel. |
| `sample_points` | `convolution.encode.sample_points` | Unchanged. |
| `intervals` | `convolution.encode.encode_intervals` | Takes the same arguments as `encode_points`. The basis supplies the integral that the earlier `primitive` argument gave. |
| `project` | `electrophysiology.forward.raw_project` | Takes currents with a row for each time and a lead field with a row for each source, and returns a row of channel values for each time. The earlier function took the transposed field and one time. |

## `response_models.likelihood`

| 0.1.0 symbol | Replacement | Change |
|---|---|---|
| `Duration`, `Time`, `AtLeast`, `Missing` | `chronometry.Duration` and the same constructors | `AtMost` and `Between` are added for durations known only to lie below a bound or between two. |
| `lognormal`, `observed_lognormal` | Same names in `chronometry.events` | Unchanged apart from the error type. |
| `bernoulli_logit` | `chronometry.choice.bernoulli_logit` | Unchanged apart from the error type. |
| `gaussian_ar1_log_scores`, `GaussianRow`, `gaussian_ar1`, `gaussian_iid` | Same names in `observation.series` | Unchanged apart from the error type. |
| `Alternative`, `mixture` | Same names in `observation` | Unchanged apart from the error type. |
| `fixation` | `reading.sequences.lognormal_fixation` | Takes the same arguments. `reading.sequences.fixation` takes any latency law from `chronometry` and its parameters in place of the log mean and log standard deviation. |

## `response_models.electromagnetic`

| 0.1.0 symbol | Replacement | Change |
|---|---|---|
| `Modality`, `Forward`, `Electrode`, `Magnetic` | `electrophysiology.forward.Field` | One type serves both modalities: a lead field and a map from raw sensors to channels. `eeg.forward.electrode(field, reference)` constructs it for electrodes, and `meg.forward.magnetic(field, sensors)` for magnetic sensors. |
| `predict` | `electrophysiology.forward.project` | Computes the same product. For a magnetic field without a sensor map, `meg.forward.project_unmixed` takes the lead field directly. |
| `recovery` | `convolution.adaptation.recovery` | Unchanged. |

## `response_models.hemodynamics`

The earlier module fixed one vascular model. [`fmri.vascular.Compose`](packages/fmri/fmri/vascular.qvr.md) builds a model from a coupling, a balloon, and a readout, and the [classic vascular example](packages/fmri/fmri/examples/classic_vascular.qvr.md) composes `FlowInducing`, `Windkessel`, and `ClassicReadout`, which have the earlier equations.

| 0.1.0 symbol | Replacement | Change |
|---|---|---|
| `Parameters` | `Parameters` of the composed model | The fields are grouped by part: `baseline` holds `extraction` and `resting_volume`, `coupling` holds `efficacy`, `signal_decay`, and `feedback`, `balloon` holds `transit` and `stiffness`, and `readout` holds the readout's parameters. |
| `State` | `Real[Component]` of the composed model | The state is indexed by the model's component alphabet. The classic example names its components `signal`, `flow`, `volume`, and `deoxy`. |
| `Linearization` | `fmri.vascular.interfaces.Linearization[A]` | Indexed by the component alphabet instead of `Fin 4`. |
| `rest` | `rest` of the composed model | Takes the parameters. |
| `rates` | `rates` of the composed model | Returns `fmri.vascular.interfaces.VascularProblem`, which separates `InvalidState` from `InvalidParameters`. |
| `bold` | `readout` of the composed model | Evaluates the chosen readout. |
| `linearize` | `linearize` of the composed model | `fmri.response.Linearized` turns the model into a response basis with closed-form integrals. |

## Comparing likelihoods

The neural example of Parser Linking 0.1.0 applies an average reference to the EEG prediction, as its fitter applies it to the recording, and it scores sensor residuals with stationary AR(1) noise. An average reference removes one dimension of the data, and [`eeg.reference`](packages/eeg/eeg/reference.qvr.md#directions-retained-by-the-average-reference) gives an orthonormal basis of the directions it retains, in which [`electrophysiology.noise`](packages/electrophysiology/electrophysiology/noise.qvr.md) scores residuals. [`electrophysiology.preprocess`](packages/electrophysiology/electrophysiology/preprocess.qvr.md) applies a reference or another sensor operator to the data, the lead field, and the noise covariance together. Likelihoods computed with the earlier packages are comparable to those computed here only if the reference, the coordinates, and the [noise model](packages/observation/observation/series.qvr.md) are the same.
