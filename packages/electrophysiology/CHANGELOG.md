# Changelog

## 0.1.0

- Project source currents through lead fields and composable sensor maps.
- Score observations after a rank-reducing reference in the retained sensor coordinates.
- Apply a reference, projection, or whitening map to a recording, its lead field, and its noise covariance together, with a record of the steps applied to each.
- Estimate source currents by their Gaussian posterior mean and covariance, and compute the weights of LCMV and DICS beamformers.
- Measure phase synchrony across epochs with the phase-locking value, pairwise phase consistency, phase lag index, and weighted phase lag index.
- Convert positions and orientations between device, head, and MRI frames with typed rigid transforms.
