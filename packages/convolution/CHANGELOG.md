# Changelog

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.1.0] - 2027-01-01

### Added

- [`convolution`](src/convolution.qvr.md) represents a lag basis as `Basis[K]`, with its kernel values, their integrals, and its bounds, and `basis` checks a pair of functions numerically before it accepts them. `triangle`, `box`, `tents`, `fir`, and `erlang` construct bases, and `scaled`, `delayed`, and `stack` combine them. The signatures `KernelFamily` and `ComponentFamily`, with the constructors `single` and `components`, state a kernel or a set of components once, and `lag_laws`, `kernel_laws`, and `component_laws` check the laws of a lag basis at any instance.
- [`convolution.adaptation`](src/convolution/adaptation.qvr.md) provides `recovery`, which divides each event's amplitude by the weighted drive of earlier events, and `causal_history`, which builds the weights from event times and a function of lag.
- [`convolution.encode`](src/convolution/encode.qvr.md) provides `encode_stream`, `encode`, and `design`, which compute the responses to events and to held values at prediction times on a metric clock, for one input or for a design array of several. The signature `Contribution` and its instances `Points` and `Intervals` state what an entry of each support contributes.
- [`convolution.filters`](src/convolution/filters.qvr.md) provides `filtered`, a causal or zero-phase finite impulse response filter that restarts at each segment, and `conditioned`, which applies the steps recorded for a series to a prediction.
- [`convolution.fourier`](src/convolution/fourier.qvr.md) provides `fourier` and `hann_fourier`, harmonic bases on a window without and with a Hann taper, each with integrals in closed form.
- [`convolution.history`](src/convolution/history.qvr.md) provides `history_points`, which passes each event with the events strictly before it to a response function that the caller supplies.
- [`convolution.linear`](src/convolution/linear.qvr.md) provides `LinearResponse` and `LinearKernel`, the impulse response of a linear system over named state components and its integral, as a kernel family.
- [`convolution.splines`](src/convolution/splines.qvr.md) provides `tabulated`, a kernel interpolated in a table of heights, and `bspline`, a B-spline basis of any degree on nondecreasing knots, each with its integral in closed form.
- [`convolution.tables`](src/convolution/tables.qvr.md) provides `EventTable` and `encode_table`, which compute the predictors of `convolution.encode` from events stored as columns.
- `encode_stream` and `encode_table` compute their sums with the same ordered window reduction, which adds the entries in their stored order. For a stream, the reduction takes 64 entries at a time and starts each batch from the sum that the batch before it left at each prediction time.
- [`convolution.transfer`](src/convolution/transfer.qvr.md) provides `continuous`, `discrete`, and `transfer`, the transfer functions of stable linear state dynamics in continuous and discrete time, and `output_spectrum`, the output cross-spectrum under a drive and independent noise. An unstable system is refused with `Unstable`.

## Lineage

- Pending, unreleased. Package derivation that splits `@aaronstevenwhite.io/parser_linking/response_models` 0.1.0 among five packages of this workspace, each at 0.1.0: `@quivers.dev/timeseries/convolution` and `observation`, `chronometry`, `electrophysiology`, `fmri`. The claim is declared with the first release of the workspace and no record exists yet, so this entry does not map the modules of `response_models` to their destinations. The [workspace changelog](https://github.com/quivers-dev/timeseries/blob/v0.1.0/CHANGELOG.md#lineage) lists the related claims.
