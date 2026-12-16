# Electrophysiology

The measurement model takes a time series of currents, a lead field, and a
sensor map. The forward calculation and the observation density are available as
separate modules, since two instruments can observe the same currents without
sharing the same noise law.

```qvr
export import electrophysiology.forward
export import electrophysiology.noise
export import electrophysiology.preprocess
```
