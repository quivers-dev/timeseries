# Synaptic filters and firing rates

A synaptic filter converts an input firing rate $r$ to a postsynaptic
potential $v$. For gain $H$ and inverse time constant $\kappa$, its
acceleration is

$$
\ddot v=H\kappa r-2\kappa\dot v-\kappa^2 v.
$$

Its impulse response is $H\kappa t\exp(-\kappa t)$ for $t\geq 0$.
A sigmoid converts the sum of postsynaptic potentials to a population
firing rate. Its midpoint is a voltage, its slope is an inverse voltage,
and its maximum is a firing rate. [Aburn et al. (2012, equations 1–3)](https://doi.org/10.3389/fphys.2012.00331)

```qvr
export record Synapse {gain : Real, rate : Real}
export record Population {maximum : Real, midpoint : Real, slope : Real}
export record FilterState {voltage : Real, velocity : Real}

export define acceleration(synapse : Synapse, state : FilterState, drive : Real) : Real !{} =
    let rate = synapse.rate
    return rate * (synapse.gain * drive - 2.0 * state.velocity - rate * state.voltage)

export define impulse(synapse : Synapse, lag : Real) : Real !{} =
    if lag >= 0.0 then
        let elapsed = synapse.rate * lag
        return synapse.gain * elapsed * exp(-elapsed)
    else
        return 0.0

export define firing_rate(population : Population, voltage : Real) : Real !{} =
    let displacement = population.slope * (voltage - population.midpoint)
    let magnitude = select(displacement >= 0.0, displacement, -displacement)
    let decay = exp(-magnitude)
    let numerator = select(displacement >= 0.0, 1.0, decay)
    return population.maximum * numerator / (1.0 + decay)

export define filter_rate(synapse : Synapse, state : FilterState, input : Real) : FilterState !{} =
    let increase <- acceleration(synapse, state, input)
    return {voltage = state.velocity, velocity = increase}

export define drive_rate(synapse : Synapse, drive : Real) : FilterState !{} =
    return {voltage = 0.0, velocity = synapse.gain * synapse.rate * drive}
```
