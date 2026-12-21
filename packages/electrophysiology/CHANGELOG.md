# Changelog

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.1.0] - Unreleased

### Added

- `electrophysiology.forward` projects source currents through a lead field and a sensor-to-channel map, and composes successive sensor maps.
- `electrophysiology.noise` scores a recording after a rank-reducing reference or projection, using a Gaussian density on the retained sensor coordinates.
- `electrophysiology.preprocess` applies a reference, projection, or whitening map to a recording, its lead field, and its noise covariance together, and keeps a history of the steps applied to each.
- `electrophysiology.inverse` estimates source currents by their Gaussian posterior mean and covariance, and `electrophysiology.beamformer` computes the weights of LCMV and DICS beamformers.
- `electrophysiology.connectivity` measures phase synchrony across epochs with the phase-locking value, pairwise phase consistency, phase lag index, and weighted phase lag index.
- `electrophysiology.frames` converts positions between device, head, and MRI frames with typed rigid transformations.
