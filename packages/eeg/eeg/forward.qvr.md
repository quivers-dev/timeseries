# Electrode forward operators

An EEG channel records a difference of electric potentials. Let
$F\in\mathbb R^{S\times E}$ give the raw electrode values per source and
$R\in\mathbb R^{E\times C}$ map electrodes to channel differences.
The [reference](reference.qvr.md) defines $R$ and the common
electrophysiology forward model evaluates $JFR$.

A precomputed field can be obtained from a sphere model or numerical
conductor model. Its columns must be in the order the reference expects.

```qvr
import electrophysiology.forward as F

export define electrode[Source : Nat, Electrode : Nat, Channel : Nat](
    field : Real[Fin Source, Fin Electrode],
    reference : Real[Fin Electrode, Fin Channel],
) : F.Field[Source, Electrode, Channel] !{} =
    return F.Field(field, reference)
```

The test uses two electrodes and one channel, which records electrode 1
relative to electrode 0. Raw voltages $(3,5)$ give the channel value $2$.

```qvr
define bipolar_prediction() : Real !{} =
    let operator <- electrode[2, 2, 1]([[1.0, 0.0], [0.0, 1.0]], [[-1.0], [1.0]])
    let channel <- F.project[1, 2, 2, 1]([[3.0, 5.0]], operator)
    return channel[0, 0]

test "one bipolar channel subtracts the reference electrode" [numbers=float64] =
    expect bipolar_prediction() == 2.0 within 1e-12
```

## Potentials of a current dipole

A unit current dipole with moment $q$ at $r_0$ in an infinite conductor of
conductivity $\sigma$ produces potential
$q\cdot(r-r_0)/(4\pi\sigma\|r-r_0\|^3)$ at electrode $r$.
The conductivity is positive and the electrode is separated from the source.
A lead field evaluates this expression for each source and electrode.
[Sarvas (1987, §3)](https://doi.org/10.1088/0031-9155/32/1/004).

```qvr
export define infinite_dipole(
    origin : Real[Fin 3], moment : Real[Fin 3], electrode : Real[Fin 3],
    conductivity : Real,
) : Real !{} =
    let offset = electrode - origin
    let squared = sum(offset * offset)
    return sum(moment * offset) / (12.566370614359172 * conductivity * squared * sqrt(squared))

define infinite_example() : Real !{} =
    let potential <- infinite_dipole([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 0.0, 1.0], 1.0)
    return potential

test "a unit axial dipole gives one over four pi at unit distance" [numbers=float64] =
    expect infinite_example() == 0.07957747154594767 within 1e-12
```
