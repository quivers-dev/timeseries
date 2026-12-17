# A cortical column with separately driven populations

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
import neurodynamics.synapses as S

record ColumnParameters {excitatory : S.Synapse, inhibitory : S.Synapse, firing : S.Population, to_stellate : Real, from_stellate : Real, to_interneuron : Real, from_interneuron : Real}

record ColumnState {stellate : S.FilterState, pyramidal_excitation : S.FilterState, pyramidal_inhibition : S.FilterState, interneuron : S.FilterState}

record ColumnDrive {stellate : Real, pyramidal : Real}

define cortical_column_parameters() : ColumnParameters !{} =
    return {excitatory = {gain = 3.25, rate = 100.0}, inhibitory = {gain = 22.0, rate = 50.0}, firing = {maximum = 5.0, midpoint = 6.0, slope = 0.56}, to_stellate = 135.0, from_stellate = 108.0, to_interneuron = 33.75, from_interneuron = 33.75}

define pyramidal_voltage(state : ColumnState) : Real !{} =
    return state.pyramidal_excitation.voltage - state.pyramidal_inhibition.voltage

define column_rates(p : ColumnParameters, x : ColumnState, drive : ColumnDrive) : ColumnState !{} =
    let voltage <- pyramidal_voltage(x)
    let pyramidal <- S.firing_rate(p.firing, voltage)
    let stellate <- S.firing_rate(p.firing, x.stellate.voltage)
    let interneuron <- S.firing_rate(p.firing, x.interneuron.voltage)
    let to_stellate <- S.filter_rate(p.excitatory, x.stellate, p.to_stellate * pyramidal + drive.stellate)
    let to_pyramidal <- S.filter_rate(p.excitatory, x.pyramidal_excitation, p.from_stellate * stellate + drive.pyramidal)
    let inhibition <- S.filter_rate(p.inhibitory, x.pyramidal_inhibition, p.from_interneuron * interneuron)
    let to_interneuron <- S.filter_rate(p.excitatory, x.interneuron, p.to_interneuron * pyramidal)
    return {stellate = to_stellate, pyramidal_excitation = to_pyramidal, pyramidal_inhibition = inhibition, interneuron = to_interneuron}

define drive_rates(p : ColumnParameters, drive : ColumnDrive) : ColumnState !{} =
    let stellate <- S.drive_rate(p.excitatory, drive.stellate)
    let pyramidal <- S.drive_rate(p.excitatory, drive.pyramidal)
    let zero : S.FilterState = {voltage = 0.0, velocity = 0.0}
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
    let zero : S.FilterState = {voltage = 0.0, velocity = 0.0}
    let state : ColumnState = {stellate = zero, pyramidal_excitation = zero, pyramidal_inhibition = zero, interneuron = zero}
    let rate <- column_rates(params, state, {stellate = 3.0, pyramidal = 6.0})
    let injection <- drive_rates(params, {stellate = 3.0, pyramidal = 6.0})
    return rate.stellate.velocity == 110662.5 && rate.pyramidal_excitation.velocity == 89700.0 && rate.pyramidal_inhibition.velocity == 92812.5 && rate.interneuron.velocity == 27421.875 && injection.stellate.velocity == 975.0 && injection.pyramidal_excitation.velocity == 1950.0 && injection.pyramidal_inhibition.velocity == 0.0

test "each cortical population receives the stated local and external drive" [numbers=float64] =
    expect stationary_fixture()

define excitatory_impulse(lag : Real) : Real !{} =
    let p <- cortical_column_parameters()
    S.impulse(p.excitatory, lag)

test "the synaptic impulse peaks at one time constant" [numbers=float64] =
    expect excitatory_impulse(0.01) == 1.1956081838071875 within 1e-14

test "a synaptic impulse cannot precede its drive" [numbers=float64] =
    expect excitatory_impulse(-0.01) == 0.0 within 1e-15
```
