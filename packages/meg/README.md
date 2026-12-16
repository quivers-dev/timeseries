# MEG

Use [magnetic forward operators](meg/forward.qvr.md) to project source
currents into sensor or coil coordinates. A sensor map describes
compensation or the transformation from a coil array to recorded channels.
Use [coil quadrature](meg/coils.qvr.md) and a conductor model to compute
a lead field from source and sensor geometry.

[Signal-space separation](meg/sss.qvr.md) reconstructs the internal field
from a joint sensor basis. Its temporal extension removes windowed
components shared with a reference subspace.

Install with `qvr add meg`.
