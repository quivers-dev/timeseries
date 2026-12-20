---
title: "Electrode forward operators"
description: "Lead fields of a current dipole in an unbounded medium or an insulating sphere, paired with an electrode reference."
---

The forward model for EEG predicts the potential at each electrode from the currents in the brain. This module combines a lead field with a [reference](reference.qvr.md), and it computes lead fields for two conductors whose potentials have closed forms.

Let $F \in \mathbb{R}^{S \times E}$ give the potential of each of $E$ electrodes for a unit current at each of $S$ sources, and let $R \in \mathbb{R}^{E \times C}$ be the reference. `electrode` packages them as the `Field` of [`electrophysiology.forward`](https://github.com/quivers-dev/timeseries/blob/main/packages/electrophysiology/src/electrophysiology/forward.qvr.md), which predicts the recording $JFR$. The lead field can come from this module or from a numerical model of a realistic head. In either case, its columns must be in the electrode order that the reference assumes.

```qvr
import electrophysiology.forward as F

export define electrode[Source : Nat, Electrode : Nat, Channel : Nat](
    field : Real[Fin Source, Fin Electrode],
    reference : Real[Fin Electrode, Fin Channel],
) : F.Field[Source, Electrode, Channel] !{} =
    return F.Field(field, reference)
```

In the test, one channel records the second of two electrodes relative to the first, so that potentials $(3, 5)$ give the value $2$.

```qvr
define bipolar_prediction() : Real !{} =
    let operator <- electrode[2, 2, 1]([[1.0, 0.0], [0.0, 1.0]], [[-1.0], [1.0]])
    let channel <- F.project[1, 2, 2, 1]([[3.0, 5.0]], operator)
    return channel[0, 0]

test "one bipolar channel subtracts the reference electrode" [numbers=float64] =
    expect bipolar_prediction() == 2.0 within 1e-12
```

## A dipole in an unbounded conductor

The activity of a small patch of cortex is usually modeled as a current dipole, a source with a position $r_0$ and a moment $q$. In an unbounded medium with conductivity $\sigma > 0$, its potential at $r \neq r_0$ is ([Sarvas, 1987, §3](https://doi.org/10.1088/0031-9155/32/1/004))

$$V(r) = \frac{q \cdot (r - r_0)}{4\pi\sigma\, \lVert r - r_0 \rVert^3}.$$

The potential falls off with the square of the distance. With the moment in ampere-meters, distances in meters, and the conductivity in siemens per meter, it is in volts.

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

## A dipole in a conducting sphere

The head is surrounded by air, which does not conduct, so currents cannot leave through the scalp. The simplest model with this property is a homogeneous sphere of radius $R$ with an insulating boundary. Because the current returns within the sphere, potentials on its surface are larger than in an unbounded medium.

The potential can be expanded in Legendre polynomials. The condition that no current crosses the surface multiplies the coefficient of degree $n \geq 1$ in the unbounded expansion by $(2n + 1)/n$. The resulting series has a closed form. Let $p$ and $s$ be the positions of the dipole and the electrode relative to the center, with $\lVert s \rVert = R$, and write $v = s/R$, $d = (s - p)/R$, and $h = \lVert d \rVert$. The surface potential is ([Yao, 2017, Appendix C, eqs. 12 and 27](https://doi.org/10.1007/s10548-016-0543-x))

$$
V(s) = \frac{1}{4\pi\sigma R^2}\;
q \cdot \left(
\frac{2d}{h^3} +
\frac{v + d/h}{1 - v \cdot p/R + h}
\right).
$$

The series omits degree zero, which fixes the arbitrary constant in the potential. For a dipole at the center, $d = v$ and $h = 1$, so the expression in parentheses is $3v$, and the potential is three times that of the unbounded medium.

`Conductor` is the interface to a model of the head, `InfiniteMedium` and `HomogeneousSphere` are its two instances, and `LeadField` computes $F$ for any instance by evaluating the potential for each source and electrode. `HomogeneousSphere` projects each electrode onto the surface of the sphere along the line from its center. A homogeneous sphere does not represent the low conductivity of the skull, which attenuates and blurs the potential.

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

All positions and moments must be in one coordinate frame, and [`electrophysiology.frames`](https://github.com/quivers-dev/timeseries/blob/main/packages/electrophysiology/src/electrophysiology/frames.qvr.md) converts between frames. The conductivity and the radius must be positive, the dipole must lie inside the sphere, and no electrode may lie at its center.

The test compares the centered dipole with the unbounded medium. It then places a dipole halfway between the center and an electrode, pointing along the axis. The electrode has $4\pi\sigma R^2 V = 10$, the opposite one has $-14/9$, and a bipolar channel records their difference.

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

## References

- Sarvas, J. (1987). Basic mathematical and electromagnetic concepts of the biomagnetic inverse problem. *Physics in Medicine and Biology*, 32(1), 11–22. [doi:10.1088/0031-9155/32/1/004](https://doi.org/10.1088/0031-9155/32/1/004)
- Yao, D. (2017). Is the surface potential integral of a dipole in a volume conductor always zero? A cloud over the average reference of EEG and ERP. *Brain Topography*, 30(2), 161–171. [doi:10.1007/s10548-016-0543-x](https://doi.org/10.1007/s10548-016-0543-x)
