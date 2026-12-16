# EEG

Use [electrode forward operators](eeg/forward.qvr.md) to project currents to
scalp channels, and [reference operators](eeg/reference.qvr.md) to state
which electrode differences enter the observations. The range basis of the
reference can also be used by the shared electrophysiology noise laws.
[Spherical spline montages](eeg/montage.qvr.md) interpolate missing channels
and compute the surface Laplacian or current source density.

Install with `qvr add eeg`.
