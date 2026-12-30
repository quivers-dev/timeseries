---
title: "Electrode forward operators"
description: "Lead fields of a current dipole in an unbounded medium or a homogeneous sphere with an insulating boundary, paired with an electrode reference."
---

The forward model for EEG gives the potential that a current in the brain produces at each electrode and what each channel then reports, as a pair of matrices. This module computes lead fields for two conductors in which the potential of a current dipole has a closed form, and it shows how a lead field is paired with a [reference](reference.qvr.md).

## A lead field with a reference

Let $F \in \mathbb{R}^{S \times E}$ give the potential at each of $E$ electrodes for a unit current at each of $S$ sources, and let $R \in \mathbb{R}^{E \times C}$ be the reference, which maps electrode potentials to $C$ channels. For source amplitudes $J \in \mathbb{R}^{T \times S}$ at $T$ times, the predicted recording is $JFR$.

The `Field` of [`electrophysiology.forward`](../../../electrophysiology/src/electrophysiology/forward.qvr.md) pairs $F$ and $R$, and the `project` of that module computes the product $JFR$. The types ensure that the two matrices agree on the number of electrodes. They cannot ensure that the columns of $F$ are in the electrode order that $R$ assumes, which is a precondition on the caller. The lead field may come from this module or from a numerical model of a realistic head.

In the test below, the lead field is the identity and one channel records the second of two electrodes relative to the first, so that source amplitudes $(3, 5)$ give the value $2$.

```qvr
import electrophysiology.forward as F

define bipolar_prediction() : Real !{} =
    let operator : F.Field[2, 2, 1] = F.Field([[1.0, 0.0], [0.0, 1.0]], [[-1.0], [1.0]])
    let channel <- F.project[1, 2, 2, 1]([[3.0, 5.0]], operator)
    return channel[0, 0]

test "one bipolar channel subtracts the reference electrode" [numbers=float64] =
    expect bipolar_prediction() == 2.0 within 1e-12
```

## A dipole in an unbounded conductor

The activity of a small patch of cortex is usually modeled as a current dipole, that is, a source with a position $r_0$ and a moment $q$. In an unbounded homogeneous medium with conductivity $\sigma > 0$, its potential at $r \neq r_0$ is ([Sarvas, 1987, §3](https://doi.org/10.1088/0031-9155/32/1/004))

$$V(r) = \frac{q \cdot (r - r_0)}{4\pi\sigma\, \lVert r - r_0 \rVert^3}.$$

The potential is positive on the side toward which the moment points, and it falls off with the square of the distance. With the moment in ampere-meters, distances in meters, and the conductivity in siemens per meter, it is in volts.

`infinite_dipole` evaluates this expression, taking the potential at infinity as zero. It does not check its arguments. A nonpositive conductivity gives a sign-reversed or infinite value, and an electrode at the position of the dipole gives a division of zero by zero. The test evaluates a unit dipole at unit distance along its own axis with $\sigma = 1$, where the potential is $1/(4\pi)$.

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

The head is surrounded by air, which does not conduct, and so no current leaves through the scalp. The simplest model with this property is a homogeneous sphere of radius $R$ with an insulating boundary. Since the current must return within the sphere, the potentials on its surface are larger than those at the same points in an unbounded medium.

The potential can be expanded in Legendre polynomials. The condition that no current crosses the surface multiplies the coefficient of degree $n \geq 1$ in the unbounded expansion, evaluated on the surface, by $(2n + 1)/n$, and the resulting series has a closed form. Let $p$ and $s$ be the positions of the dipole and the electrode relative to the center, with $\lVert s \rVert = R$, and write $v = s/R$, $d = (s - p)/R$, and $h = \lVert d \rVert$. The surface potential is ([Yao, 2017, Appendix B, eq. 7](https://doi.org/10.1007/s10548-016-0543-x), with the series in Appendix C, eqs. 12 and 27)

$$
V(s) = \frac{1}{4\pi\sigma R^2}\;
q \cdot \left(
\frac{2d}{h^3} +
\frac{v + d/h}{1 - v \cdot p/R + h}
\right).
$$

The first term in the parentheses is twice the unbounded potential, and the second is the remainder of the boundary correction. The series omits degree zero, which fixes the arbitrary constant in the potential by giving it a zero mean over the surface. For a dipole at the center, $d = v$ and $h = 1$, so that the expression in parentheses is $3v$ and the potential is three times that of the unbounded medium.

`sphere_dipole` evaluates the closed form for positions relative to the center of the sphere. It divides the electrode position by its own length, and so an electrode that is off the surface is projected onto it along the line from the center. The radius and the conductivity must be positive, the dipole must lie strictly inside the sphere, and no electrode may lie at the center. None of these conditions is checked.

A model of the head is a `PotentialConductor` of [`electrophysiology.forward`](../../../electrophysiology/src/electrophysiology/forward.qvr.md#sensor-arrays-and-the-shared-lead-field), whose `reading` is the potential at a point for a dipole. This module ascribes two modules to that signature. The `reading` of `InfiniteMedium` is `infinite_dipole`, and its one parameter is the conductivity. The `reading` of `OriginSphere` is `sphere_dipole` for a sphere centered at the origin, and its parameters are the radius and the conductivity.

`HomogeneousSphere` is `F.Centered(OriginSphere)`, whose parameters are a `center` and the parameters of the sphere as `medium`. It subtracts the center from the position of the dipole and from the position of the electrode before it evaluates `sphere_dipole`.

`Electrodes(M)` is the `SensorArray` of a conductor `M` whose sensors are electrode positions, and its `respond` evaluates `M.reading` at each position. The second index of its `Sensors` type, which the signature provides for sensors that integrate over several points, is unused for electrodes, and the calls below pass 1. The `values` of `F.ArrayField(Electrodes(M))` computes $F$ by evaluating the potential for each source and electrode. Each source has a fixed moment, and so a source with free orientation occupies three rows.

The type checker establishes that `InfiniteMedium` and `OriginSphere` have the types of a `PotentialConductor` and that `Electrodes(M)` has those of a `SensorArray`. None of these modules checks its parameters, and the preconditions of the two dipole functions thus pass to their callers.

A homogeneous sphere does not represent the low conductivity of the skull, which attenuates and blurs the potential on the scalp. A lead field from this module thus suits checks and illustrations more than the analysis of a recording.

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

export module InfiniteMedium : F.PotentialConductor
    export family Params : Type = {conductivity : Real}
    export family Reading : Type = Real

    export define reading(params : Params, origin : Real[Fin 3], moment : Real[Fin 3], point : Real[Fin 3]) : Reading !{} =
        infinite_dipole(origin, moment, point, params.conductivity)

export module OriginSphere : F.PotentialConductor
    export family Params : Type = {radius : Real, conductivity : Real}
    export family Reading : Type = Real

    export define reading(params : Params, origin : Real[Fin 3], moment : Real[Fin 3], point : Real[Fin 3]) : Reading !{} =
        sphere_dipole(origin, moment, point, params.radius, params.conductivity)

export module HomogeneousSphere = F.Centered(OriginSphere)

export module Electrodes(Medium : F.PotentialConductor) : F.SensorArray
    export family Params : Type = Medium.Params
    export family Sensors[Count : Nat, Point : Nat] : Type = Real[Fin Count, Fin 3]

    export define respond[Count : Nat, Point : Nat](
        params : Params, origin : Real[Fin 3], moment : Real[Fin 3], sensors : Sensors[Count, Point],
    ) : Real[Fin Count] !{} =
        let row <- traverse(sensors, position -> Medium.reading(params, origin, moment, position))
        return row
```

All positions and moments must be expressed in one coordinate frame, and [`electrophysiology.frames`](../../../electrophysiology/src/electrophysiology/frames.qvr.md) converts between frames.

The first test below compares the centered dipole with the unbounded medium and requires the factor of three to within $10^{-12}$. It also requires `OriginSphere.reading` at a conductivity of 2 to give half the potential at a conductivity of 1. It then places a dipole halfway between the center and an electrode, pointing along the axis that joins them, in a unit sphere whose center is at $(2, 3, 4)$, and computes the lead field through `F.ArrayField`. That electrode has $4\pi\sigma R^2 V = 10$, the opposite one has $-14/9$, and a bipolar channel records their difference.

Both values follow from the series as well as from the closed form, since $\sum_n (2n+1)\,2^{1-n}(\pm 1)^n$ is $10$ and $-14/9$.

Every dipole in the first test is radial, so that $v$, $d$, and $q$ are parallel throughout. That test thus supports the closed form for radial dipoles at these positions. The second test takes a tangential dipole in a unit sphere, at $(0, 0, 0.5)$ with moment $(1, 0, 0)$, and an electrode at $(1, 0, 0)$, for which $4\pi\sigma R^2 V = 2/h^3 + (1 + 1/h)/(1 + h)$ with $h = \sqrt{1.25}$.

The second test compares the potential with this value to within $10^{-12}$, and it checks that an electrode at $(3, 0, 0)$, off the surface, gives exactly the potential of its projection $(1, 0, 0)$. The expected value is the closed form itself, evaluated at this geometry. The host check `checks/test_eeg_reference_values.py` obtains the same value to within $10^{-9}$ from the Legendre series of a point source, differentiated with respect to the source position.

```qvr
module SphereElectrodes = Electrodes(HomogeneousSphere)
module SphericalField = F.ArrayField(SphereElectrodes)

define sphere_fixture() : Bool !{} =
    let moment = [0.0, 0.0, 1.0]
    let north = [0.0, 0.0, 1.0]
    let zero = [0.0, 0.0, 0.0]
    let infinite <- infinite_dipole(zero, moment, north, 1.0)
    let centered <- sphere_dipole(zero, moment, north, 1.0, 1.0)
    let conductor : OriginSphere.Params = {radius = 1.0, conductivity = 2.0}
    let half <- OriginSphere.reading(conductor, zero, moment, north)
    let medium : HomogeneousSphere.Params = {center = [2.0, 3.0, 4.0], medium = {radius = 1.0, conductivity = 1.0}}
    let field <- SphericalField.values[1, 2, 1](medium, [[2.0, 3.0, 4.5]], [[0.0, 0.0, 1.0]], [[2.0, 3.0, 5.0], [2.0, 3.0, 3.0]])
    let field_operator : F.Field[1, 2, 1] = F.Field(field, [[1.0], [-1.0]])
    let contrasted <- F.project[1, 1, 2, 1]([[1.0]], field_operator)
    let scale = 12.566370614359172
    return abs(2.0 * half - centered) < 1e-12 && abs(infinite * scale - 1.0) < 1e-12 && abs(centered - 3.0 * infinite) < 1e-12 && abs(contrasted[0, 0] * scale - (10.0 + 14.0 / 9.0)) < 1e-12

test "the insulating sphere gives the centered factor and the displaced axial contrast" [numbers=float64] =
    expect sphere_fixture()

define tangential_fixture() : Bool !{} =
    let potential <- sphere_dipole([0.0, 0.0, 0.5], [1.0, 0.0, 0.0], [1.0, 0.0, 0.0], 1.0, 1.0)
    let h = sqrt(1.25)
    let expected = 2.0 / (h * h * h) + (1.0 + 1.0 / h) / (1.0 + h)
    let outside <- sphere_dipole([0.0, 0.0, 0.5], [1.0, 0.0, 0.0], [3.0, 0.0, 0.0], 1.0, 1.0)
    return abs(potential * 12.566370614359172 - expected) < 1e-12 && outside == potential

test "a tangential dipole gets the boundary correction perpendicular to its position" [numbers=float64] =
    expect tangential_fixture()
```


## Linearity of the lead field

A lead field is linear in the dipole moment, since the potential of a current dipole is a linear function of its moment for a fixed source position and conductor. The property below checks this law for both conductors through `F.linear_in_moment`, which is written once against `SensorArray`. On 40 drawn pairs of moments and coefficients, it requires the field of $a m_1 + b m_2$ to be $a$ times the field of $m_1$ plus $b$ times the field of $m_2$, for a dipole at $(0.1, 0.2, 0.3)$ and three electrodes. The summed absolute difference must be at most $10^{-10}$ times $(1 + \lvert a \rvert + \lvert b \rvert)(1 + \lVert m_1 \rVert_1 + \lVert m_2 \rVert_1)$, which is the tolerance of that law. The 40 cases support the law for this geometry and for the generator's range of moments and coefficients.

```qvr
module UnboundedElectrodes = Electrodes(InfiniteMedium)

define both_linear(first : Real[Fin 3], second : Real[Fin 3], a : Real, b : Real) : Bool !{} =
    let origin = [0.1, 0.2, 0.3]
    let electrodes = [[1.0, 0.0, 2.0], [0.0, -2.0, 1.0], [0.5, 1.5, -2.0]]
    let sphere : HomogeneousSphere.Params = {center = [0.0, 0.0, 0.0], medium = {radius = 3.0, conductivity = 0.33}}
    let unbounded : InfiniteMedium.Params = {conductivity = 0.33}
    let spherical <- F.linear_in_moment[3, 1](SphereElectrodes, sphere, origin, first, second, a, b, electrodes)
    let infinite <- F.linear_in_moment[3, 1](UnboundedElectrodes, unbounded, origin, first, second, a, b, electrodes)
    return spherical && infinite

property "the lead field of a combination of moments is the combination of their lead fields" [numbers=float64, cases=40, seed=61] forall (first : Real[Fin 3], second : Real[Fin 3], a : Real, b : Real) =
    expect both_linear(first, second, a, b)
```

## References

- Sarvas, J. (1987). Basic mathematical and electromagnetic concepts of the biomagnetic inverse problem. *Physics in Medicine and Biology*, 32(1), 11–22. [doi:10.1088/0031-9155/32/1/004](https://doi.org/10.1088/0031-9155/32/1/004)
- Yao, D. (2017). Is the surface potential integral of a dipole in a volume conductor always zero? A cloud over the average reference of EEG and ERP. *Brain Topography*, 30(2), 161–171. [doi:10.1007/s10548-016-0543-x](https://doi.org/10.1007/s10548-016-0543-x)
