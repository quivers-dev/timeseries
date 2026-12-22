---
title: "Electrode forward operators"
description: "Lead fields of a current dipole in an unbounded medium or a homogeneous sphere with an insulating boundary, paired with an electrode reference."
---

The forward model for EEG gives the potential that a current in the brain produces at each electrode and what each channel then reports, as a pair of matrices. This module pairs a lead field with a [reference](reference.qvr.md), and it computes lead fields for two conductors in which the potential of a current dipole has a closed form.

## A lead field with a reference

Let $F \in \mathbb{R}^{S \times E}$ give the potential at each of $E$ electrodes for a unit current at each of $S$ sources, and let $R \in \mathbb{R}^{E \times C}$ be the reference, which maps electrode potentials to $C$ channels. For source amplitudes $J \in \mathbb{R}^{T \times S}$ at $T$ times, the predicted recording is $JFR$.

`electrode` packages $F$ and $R$ as the `Field` of [`electrophysiology.forward`](https://github.com/quivers-dev/timeseries/blob/main/packages/electrophysiology/src/electrophysiology/forward.qvr.md), whose `project` computes that product. The types ensure that the two matrices agree on the number of electrodes. They cannot ensure that the columns of $F$ are in the electrode order that $R$ assumes, which is a precondition on the caller. The lead field may come from this module or from a numerical model of a realistic head.

```qvr
import electrophysiology.forward as F

export define electrode[Source : Nat, Electrode : Nat, Channel : Nat](
    field : Real[Fin Source, Fin Electrode],
    reference : Real[Fin Electrode, Fin Channel],
) : F.Field[Source, Electrode, Channel] !{} =
    return F.Field(field, reference)
```

In the test below, the lead field is the identity and one channel records the second of two electrodes relative to the first, so that source amplitudes $(3, 5)$ give the value $2$.

```qvr
define bipolar_prediction() : Real !{} =
    let operator <- electrode[2, 2, 1]([[1.0, 0.0], [0.0, 1.0]], [[-1.0], [1.0]])
    let channel <- F.project[1, 2, 2, 1]([[3.0, 5.0]], operator)
    return channel[0, 0]

test "one bipolar channel subtracts the reference electrode" [numbers=float64] =
    expect bipolar_prediction() == 2.0 within 1e-12
```

## A dipole in an unbounded conductor

The activity of a small patch of cortex is usually modeled as a current dipole, that is, a source with a position $r_0$ and a moment $q$. In an unbounded homogeneous medium with conductivity $\sigma > 0$, its potential at $r \neq r_0$ is ([Sarvas, 1987, §3](https://doi.org/10.1088/0031-9155/32/1/004))

$$V(r) = \frac{q \cdot (r - r_0)}{4\pi\sigma\, \lVert r - r_0 \rVert^3}.$$

The potential is positive on the side toward which the moment points, and it falls off with the square of the distance. With the moment in ampere-meters, distances in meters, and the conductivity in siemens per meter, it is in volts.

`infinite_dipole` evaluates this expression, taking the potential at infinity as zero. It does not check its arguments: a nonpositive conductivity gives a sign-reversed or infinite value, and an electrode at the position of the dipole gives a division of zero by zero. The test evaluates a unit dipole at unit distance along its own axis with $\sigma = 1$, where the potential is $1/(4\pi)$.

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

The head is surrounded by air, which does not conduct, so no current leaves through the scalp. The simplest model with this property is a homogeneous sphere of radius $R$ with an insulating boundary. Since the current must return within the sphere, the potentials on its surface are larger than those at the same points in an unbounded medium.

The potential can be expanded in Legendre polynomials. The condition that no current crosses the surface multiplies the coefficient of degree $n \geq 1$ in the unbounded expansion, evaluated on the surface, by $(2n + 1)/n$, and the resulting series has a closed form. Let $p$ and $s$ be the positions of the dipole and the electrode relative to the center, with $\lVert s \rVert = R$, and write $v = s/R$, $d = (s - p)/R$, and $h = \lVert d \rVert$. The surface potential is ([Yao, 2017, Appendix C, eqs. 12 and 27](https://doi.org/10.1007/s10548-016-0543-x))

$$
V(s) = \frac{1}{4\pi\sigma R^2}\;
q \cdot \left(
\frac{2d}{h^3} +
\frac{v + d/h}{1 - v \cdot p/R + h}
\right).
$$

The first term in the parentheses is twice the unbounded potential, and the second is the remainder of the boundary correction. The series omits degree zero, which fixes the arbitrary constant in the potential by giving it a zero mean over the surface. For a dipole at the center, $d = v$ and $h = 1$, so the expression in parentheses is $3v$ and the potential is three times that of the unbounded medium.

`sphere_dipole` evaluates the closed form for positions relative to the center of the sphere. It divides the electrode position by its own length, so an electrode that is off the surface is projected onto it along the line from the center. The radius and the conductivity must be positive, the dipole must lie strictly inside the sphere, and no electrode may lie at the center. None of these conditions is checked.

`Conductor` is the interface to a model of the head: a type of parameters and a function `potential` from those parameters, a dipole position, a moment, and an electrode position to a potential. `InfiniteMedium` and `HomogeneousSphere` are its two instances, and the second subtracts its `center` from both positions before calling `sphere_dipole`. `LeadField` takes any instance and exports `values`, which computes $F$ by evaluating the potential for each source and electrode. Each source has a fixed moment, so a source with free orientation occupies three rows.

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

All positions and moments must be expressed in one coordinate frame, and [`electrophysiology.frames`](https://github.com/quivers-dev/timeseries/blob/main/packages/electrophysiology/src/electrophysiology/frames.qvr.md) converts between frames.

The test first compares the centered dipole with the unbounded medium. It then places a dipole halfway between the center and an electrode, pointing along the axis that joins them, in a sphere whose center is away from the origin. That electrode has $4\pi\sigma R^2 V = 10$, the opposite one has $-14/9$, and a bipolar channel records their difference. Both values follow from the series as well as from the closed form, since $\sum_n (2n+1)\,2^{1-n}(\pm 1)^n$ is $10$ and $-14/9$.

Every dipole in the test is radial, so $v$, $d$, and $q$ are parallel throughout. That test thus supports the closed form for radial dipoles at these positions. A second test takes a tangential dipole in a unit sphere, at $(0, 0, 0.5)$ with moment $(1, 0, 0)$, and an electrode at $(1, 0, 0)$, for which $4\pi\sigma R^2 V = 2/h^3 + (1 + 1/h)/(1 + h)$ with $h = \sqrt{1.25}$. It compares the potential with this value to within $10^{-12}$, and the host check `checks/test_eeg_reference_values.py` confirms the value from the Legendre series to within $10^{-9}$.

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

define tangential_fixture() : Bool !{} =
    let potential <- sphere_dipole([0.0, 0.0, 0.5], [1.0, 0.0, 0.0], [1.0, 0.0, 0.0], 1.0, 1.0)
    let h = sqrt(1.25)
    let expected = 2.0 / (h * h * h) + (1.0 + 1.0 / h) / (1.0 + h)
    return abs(potential * 12.566370614359172 - expected) < 1e-12

test "a tangential dipole gets the boundary correction perpendicular to its position" [numbers=float64] =
    expect tangential_fixture()
```


## Linearity of the lead field

A lead field is linear in the dipole moment, since the potential of a current dipole is a linear function of its moment for a fixed source position and conductor. The property below checks this law for both conductors through the functor, on generated moments and coefficients: the field of $a m_1 + b m_2$ is $a$ times the field of $m_1$ plus $b$ times the field of $m_2$.

```qvr
module UnboundedField = LeadField(InfiniteMedium)

define linear_in_moment(first : Real[Fin 3], second : Real[Fin 3], a : Real, b : Real) : Bool !{} =
    let origins = [[0.1, 0.2, 0.3]]
    let electrodes = [[1.0, 0.0, 2.0], [0.0, -2.0, 1.0], [0.5, 1.5, -2.0]]
    let sphere : HomogeneousSphere.Params = {center = [0.0, 0.0, 0.0], radius = 3.0, conductivity = 0.33}
    let unbounded : InfiniteMedium.Params = {conductivity = 0.33}
    let combined = a * first + b * second
    let s1 <- SphericalField.values[1, 3](sphere, origins, [first], electrodes)
    let s2 <- SphericalField.values[1, 3](sphere, origins, [second], electrodes)
    let s3 <- SphericalField.values[1, 3](sphere, origins, [combined], electrodes)
    let u1 <- UnboundedField.values[1, 3](unbounded, origins, [first], electrodes)
    let u2 <- UnboundedField.values[1, 3](unbounded, origins, [second], electrodes)
    let u3 <- UnboundedField.values[1, 3](unbounded, origins, [combined], electrodes)
    let size = (1.0 + abs(a) + abs(b)) * (1.0 + sum(abs(first)) + sum(abs(second)))
    return sum(sum(abs(s3 - a * s1 - b * s2))) <= 1e-10 * size && sum(sum(abs(u3 - a * u1 - b * u2))) <= 1e-10 * size

property "the lead field of a combination of moments is the combination of their lead fields" [numbers=float64, cases=40, seed=61] forall (first : Real[Fin 3], second : Real[Fin 3], a : Real, b : Real) =
    expect linear_in_moment(first, second, a, b)
```

## References

- Sarvas, J. (1987). Basic mathematical and electromagnetic concepts of the biomagnetic inverse problem. *Physics in Medicine and Biology*, 32(1), 11–22. [doi:10.1088/0031-9155/32/1/004](https://doi.org/10.1088/0031-9155/32/1/004)
- Yao, D. (2017). Is the surface potential integral of a dipole in a volume conductor always zero? A cloud over the average reference of EEG and ERP. *Brain Topography*, 30(2), 161–171. [doi:10.1007/s10548-016-0543-x](https://doi.org/10.1007/s10548-016-0543-x)
