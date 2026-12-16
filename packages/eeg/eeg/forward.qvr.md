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

## Potentials on an insulating sphere

A homogeneous sphere with an insulating boundary adds a harmonic term.
For spherical degree $n\geq 1$, the zero-flux condition changes the
surface coefficient of the unbounded expansion by the factor $(2n+1)/n$.
To sum these coefficients, write $v=s/R$, $d=(s-p)/R$, and $h=\lVert d\rVert$,
where $s$ and $p$ are measured from the center and $\lVert s\rVert=R$.
Summing the Legendre series and differentiating in the direction $q$
gives the surface potential

$$
\frac{1}{4\pi\sigma R^2}
q\cdot\left(
\frac{2d}{h^3}+
\frac{v+d/h}{1-v\cdot p/R+h}
\right).
$$

The series fixes the additive constant by omitting degree zero. At a
centered dipole, the spherical surface potential is three times the
unbounded potential at every surface point. The sphere model accepts
electrode directions and projects them onto its declared radius.
[Yao (2017, Appendix C, equations 12 and 27)](https://doi.org/10.1007/s10548-016-0543-x)

```qvr
export define sphere_dipole(
    origin : Real[Fin 3], moment : Real[Fin 3], electrode : Real[Fin 3],
    radius : Real, conductivity : Real,
) : Real !{} =
    let surface = electrode / sqrt(sum(electrode * electrode))
    let source = origin / radius
    let d = surface - source
    let squared = sum(d * d)
    let h = sqrt(squared)
    let correction = (surface + d / h) / (1.0 - sum(surface * source) + h)
    let field = 2.0 * d / (squared * h) + correction
    return sum(moment * field) / (12.566370614359172 * conductivity * radius * radius)

export signature Conductor
    family Params : Type
    define potential(params : Params, origin : Real[Fin 3], moment : Real[Fin 3], electrode : Real[Fin 3]) : Real !{}

export module InfiniteMedium : Conductor
    export family Params : Type = {conductivity : Real}

    export define potential(params : Params, origin : Real[Fin 3], moment : Real[Fin 3], electrode : Real[Fin 3]) : Real !{} =
        infinite_dipole(origin, moment, electrode, params.conductivity)

export module HomogeneousSphere : Conductor
    export family Params : Type = {center : Real[Fin 3], radius : Real, conductivity : Real}

    export define potential(params : Params, origin : Real[Fin 3], moment : Real[Fin 3], electrode : Real[Fin 3]) : Real !{} =
        sphere_dipole(origin - params.center, moment, electrode - params.center, params.radius, params.conductivity)

export module LeadField(Medium : Conductor)
    define sensor_row[Sensor : Nat](
        medium : Medium.Params, origin : Real[Fin 3], moment : Real[Fin 3], electrodes : Real[Fin Sensor, Fin 3],
    ) : Real[Fin Sensor] !{} =
        let row <- traverse(electrodes, position -> Medium.potential(medium, origin, moment, position))
        return row

    export define values[Source : Nat, Sensor : Nat](
        medium : Medium.Params, origins : Real[Fin Source, Fin 3], moments : Real[Fin Source, Fin 3],
        electrodes : Real[Fin Sensor, Fin 3],
    ) : Real[Fin Source, Fin Sensor] !{} =
        let indices = for i : Fin Source. int(i)
        let field <- traverse(indices, i -> sensor_row(medium, origins[i], moments[i], electrodes))
        return field
```

Positions and moments should share a frame. Conductivity and radius are
positive. A dipole must lie inside the sphere, and a sensor direction
must be defined from its center. Both analytic conductors produce the same
raw field type as a precomputed field. A reference acts on that field when
it enters the recording model.

```qvr
module SphericalField = LeadField(HomogeneousSphere)

define sphere_fixture() : Bool !{} =
    let moment = [0.0, 0.0, 1.0]
    let north = [0.0, 0.0, 1.0]
    let zero = [0.0, 0.0, 0.0]
    let infinite <- infinite_dipole(zero, moment, north, 1.0)
    let centered <- sphere_dipole(zero, moment, north, 1.0, 1.0)
    let medium : HomogeneousSphere.Params = {center = [2.0, 3.0, 4.0], radius = 1.0, conductivity = 1.0}
    let field <- SphericalField.values[1, 2](medium, [[2.0, 3.0, 4.5]], [[0.0, 0.0, 1.0]], [[2.0, 3.0, 5.0], [2.0, 3.0, 3.0]])
    let field_operator <- electrode[1, 2, 1](field, [[1.0], [-1.0]])
    let contrasted <- F.project[1, 1, 2, 1]([[1.0]], field_operator)
    let scale = 12.566370614359172
    return abs(infinite * scale - 1.0) < 1e-12 && abs(centered - 3.0 * infinite) < 1e-12 && abs(contrasted[0, 0] * scale - (10.0 + 14.0 / 9.0)) < 1e-12

test "the insulating sphere gives the centered factor and the displaced axial contrast" [numbers=float64] =
    expect sphere_fixture()
```
