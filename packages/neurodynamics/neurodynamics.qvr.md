# Neural states through time

Neural dynamics describes the evolution of a state that a measurement model
reads. For a continuous state, a vector field describes its rate of change.
For a discrete regime, a transition kernel and the evidence at each time point
describe which states are likely to have occurred.

```qvr
export import neurodynamics.dynamics
export import neurodynamics.synapses
export import neurodynamics.states
export import neurodynamics.transfer
```
