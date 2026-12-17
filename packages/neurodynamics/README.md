# Neurodynamics

Use [continuous dynamics](neurodynamics/dynamics.qvr.md) to describe how a
neural state responds to an input, and [switching states](neurodynamics/states.qvr.md)
to marginalize a discrete regime over time. A state is shared by the
measurement model without requiring the measurement to be EEG, MEG, or fMRI.

[Synaptic filters](neurodynamics/synapses.qvr.md) describe excitatory
and inhibitory input and its conversion to a firing rate. The
[cortical-column example](neurodynamics/examples/jansen_rit.qvr.md)
composes those operations into a network with external drive.

Install with `qvr add neurodynamics`.
