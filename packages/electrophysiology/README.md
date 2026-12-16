# Electrophysiology

A source model describes the currents that generate an electric or magnetic signal.
The [forward operator](electrophysiology/forward.qvr.md) projects those currents
through a lead field and sensor operator. The [noise model](electrophysiology/noise.qvr.md)
scores the resulting observations in the coordinates that the instrument retains.
The [preprocessing module](electrophysiology/preprocess.qvr.md) moves the data,
lead field, and covariance through a shared sensor map.

Install the package with `qvr add electrophysiology`. Its public module is
[`electrophysiology`](electrophysiology.qvr.md).
