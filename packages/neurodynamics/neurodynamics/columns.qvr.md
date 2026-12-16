# Synaptic filters and cortical columns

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

define filter_rate(synapse : Synapse, state : FilterState, input : Real) : FilterState !{} =
    let increase <- acceleration(synapse, state, input)
    return {voltage = state.velocity, velocity = increase}
```

## A cortical column with separately driven populations

Four synaptic filters describe this form of the Jansen–Rit model. Two
excitatory filters carry the pyramidal output to spiny stellate and
inhibitory populations. The other two filters return excitatory and
inhibitory input to the pyramidal population. Its voltage is the
excitatory contribution minus the inhibitory contribution. The
parameters distinguish all four connection strengths and permit
external drive into both the stellate and pyramidal populations. The
drive into the stellate population can be zero if input targets only
the pyramidal population. The same rate function accepts drive from
other columns, including a caller's delayed input.
[Aburn et al. (2012, equations 4–8 and table 1)](https://doi.org/10.3389/fphys.2012.00331)

```qvr
export record ColumnParameters {excitatory : Synapse, inhibitory : Synapse, firing : Population, to_stellate : Real, from_stellate : Real, to_interneuron : Real, from_interneuron : Real}

export record ColumnState {stellate : FilterState, pyramidal_excitation : FilterState, pyramidal_inhibition : FilterState, interneuron : FilterState}

export record ColumnDrive {stellate : Real, pyramidal : Real}

export define cortical_column_parameters() : ColumnParameters !{} =
    return {excitatory = {gain = 3.25, rate = 100.0}, inhibitory = {gain = 22.0, rate = 50.0}, firing = {maximum = 5.0, midpoint = 6.0, slope = 0.56}, to_stellate = 135.0, from_stellate = 108.0, to_interneuron = 33.75, from_interneuron = 33.75}

export define pyramidal_voltage(state : ColumnState) : Real !{} =
    return state.pyramidal_excitation.voltage - state.pyramidal_inhibition.voltage

export define column_rates(p : ColumnParameters, x : ColumnState, drive : ColumnDrive) : ColumnState !{} =
    let voltage <- pyramidal_voltage(x)
    let pyramidal <- firing_rate(p.firing, voltage)
    let stellate <- firing_rate(p.firing, x.stellate.voltage)
    let interneuron <- firing_rate(p.firing, x.interneuron.voltage)
    let to_stellate <- filter_rate(p.excitatory, x.stellate, p.to_stellate * pyramidal + drive.stellate)
    let to_pyramidal <- filter_rate(p.excitatory, x.pyramidal_excitation, p.from_stellate * stellate + drive.pyramidal)
    let inhibition <- filter_rate(p.inhibitory, x.pyramidal_inhibition, p.from_interneuron * interneuron)
    let to_interneuron <- filter_rate(p.excitatory, x.interneuron, p.to_interneuron * pyramidal)
    return {stellate = to_stellate, pyramidal_excitation = to_pyramidal, pyramidal_inhibition = inhibition, interneuron = to_interneuron}

export define drive_rates(p : ColumnParameters, drive : ColumnDrive) : ColumnState !{} =
    let stellate : FilterState = {voltage = 0.0, velocity = p.excitatory.gain * p.excitatory.rate * drive.stellate}
    let pyramidal : FilterState = {voltage = 0.0, velocity = p.excitatory.gain * p.excitatory.rate * drive.pyramidal}
    let zero : FilterState = {voltage = 0.0, velocity = 0.0}
    return {stellate = stellate, pyramidal_excitation = pyramidal, pyramidal_inhibition = zero, interneuron = zero}
```

`column_rates` gives the deterministic drift for an ODE or SDE.
For additive stochastic drive, `drive_rates` injects an input noise
amplitude into the same first-order state coordinates. For correlated
input noise, compose this injection with a factor of the covariance
of the two input rates.

## Checks

Starting every synaptic filter at zero, a midpoint of zero gives a
firing rate of 2.5 per second. The four accelerations then follow
directly from the four connection strengths and the external drive.

```qvr
define stationary_fixture() : Bool !{} =
    let p <- cortical_column_parameters()
    let params : ColumnParameters = {excitatory = p.excitatory, inhibitory = p.inhibitory, firing = {maximum = 5.0, midpoint = 0.0, slope = 1.0}, to_stellate = p.to_stellate, from_stellate = p.from_stellate, to_interneuron = p.to_interneuron, from_interneuron = p.from_interneuron}
    let zero : FilterState = {voltage = 0.0, velocity = 0.0}
    let state : ColumnState = {stellate = zero, pyramidal_excitation = zero, pyramidal_inhibition = zero, interneuron = zero}
    let rate <- column_rates(params, state, {stellate = 3.0, pyramidal = 6.0})
    let injection <- drive_rates(params, {stellate = 3.0, pyramidal = 6.0})
    return rate.stellate.velocity == 110662.5 && rate.pyramidal_excitation.velocity == 89700.0 && rate.pyramidal_inhibition.velocity == 92812.5 && rate.interneuron.velocity == 27421.875 && injection.stellate.velocity == 975.0 && injection.pyramidal_excitation.velocity == 1950.0 && injection.pyramidal_inhibition.velocity == 0.0

test "each cortical population receives the stated local and external drive" [numbers=float64] =
    expect stationary_fixture()

define excitatory_impulse(lag : Real) : Real !{} =
    let p <- cortical_column_parameters()
    impulse(p.excitatory, lag)

test "the synaptic impulse peaks at one time constant" [numbers=float64] =
    expect excitatory_impulse(0.01) == 1.1956081838071875 within 1e-14

test "a synaptic impulse cannot precede its drive" [numbers=float64] =
    expect excitatory_impulse(-0.01) == 0.0 within 1e-15
```
