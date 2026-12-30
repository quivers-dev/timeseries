---
title: "Magnetic forward operators"
description: "Current dipole fields in unbounded and spherical conductors, and lead fields for any coil array and channel map."
---

The forward model for MEG gives what each magnetic sensor records when a current flows at a known place in the brain, as a lead field and a map from sensors to channels. This module computes lead fields for two conductors with closed-form fields and for any array of [coils](coils.qvr.md), and it shows how a lead field is paired with a channel map.

## A lead field with a channel map

Let $F$ give the response of each raw sensor to a unit current at each source, including the orientation and sensitivity of the sensor, and let $P$ map raw sensors to channels, as when a system subtracts the signal of reference sensors. For source amplitudes $J$, with a row for each time, the predicted recording is $JFP$.

The `Field` of [`electrophysiology.forward`](../../../electrophysiology/src/electrophysiology/forward.qvr.md) pairs $F$ and $P$, and the `project` of that module computes the product $JFP$. Its `raw_project` computes $JF$ alone, for systems whose channels are the raw sensors. The types ensure that the dimensions of the matrices agree, and the order of the sensors in the columns of $F$ and the rows of $P$ is a precondition on the caller.

In the test below, the lead field is the identity, so that the raw sensors record the currents $(3, 5)$, and a channel that subtracts the second sensor from the first records $-2$.

```qvr
import electrophysiology.forward as F
import meg.coils as C

define field_example() : Bool !{} =
    let field = [[1.0, 0.0], [0.0, 1.0]]
    let currents = [[3.0, 5.0]]
    let raw <- F.raw_project[1, 2, 2](currents, field)
    let operator : F.Field[2, 2, 1] = F.Field(field, [[1.0], [-1.0]])
    let projected <- F.project[1, 2, 2, 1](currents, operator)
    return raw[0, 0] == 3.0 && raw[0, 1] == 5.0 && projected[0, 0] == -2.0

test "magnetic fields can be projected before or after coil combination" [numbers=float64] =
    expect field_example()
```

## Fields of a current dipole

A current dipole with moment $q$ at $r_0$ in an unbounded homogeneous conductor produces the magnetic field

$$B(r) = \frac{\mu_0}{4\pi} \, \frac{q \times (r - r_0)}{\lVert r - r_0 \rVert^3}.$$

The functions take the constant $\mu_0/4\pi$ as the argument `scale`, so that the units are the caller's choice. In SI units it is $10^{-7}$ tesla-meters per ampere, which gives a field in tesla for a moment in ampere-meters and distances in meters.

The head is closer to a sphere than to an unbounded medium, and the currents that return through the tissue then contribute to the field. For a conductor with spherical symmetry, the field outside it has a closed form that does not depend on the conductivity or the radius. With positions relative to the center, $a = r - r_0$, and

$$F = \lVert a \rVert \big(\lVert r \rVert\, \lVert a \rVert + a \cdot r\big),$$

the field is ([Sarvas, 1987, §4, eq. 25](https://doi.org/10.1088/0031-9155/32/1/004))

$$B(r) = \frac{\mu_0}{4\pi F^2} \Big[ F\, (q \times r_0) - \big((q \times r_0) \cdot r\big)\, \nabla F \Big].$$

Here $F$ is a scalar function of $r$, unrelated to the lead field above, and $\nabla F$ is its gradient with respect to $r$, which the implementation expands by the product rule.

Two consequences of this formula bear on the interpretation of recordings. First, the radial component $B(r) \cdot r/\lVert r \rVert$ is the same as in an unbounded medium, and so the return currents do not affect a sensor whose normal points at the center. Second, the field is zero when $q$ is parallel to $r_0$, so that MEG does not detect a radial source in a sphere, though EEG does.

`infinite_dipole` and `sphere_dipole` return the field vector at one point. `sphere_dipole` takes positions relative to the center of the sphere, and its result is the field only for a point outside the conductor. Neither function checks its arguments. The point must differ from the position of the dipole, and for the sphere it must also differ from the center.

```qvr
define cross3(left : Real[Fin 3], right : Real[Fin 3]) : Real[Fin 3] !{} =
    return [
        left[1] * right[2] - left[2] * right[1],
        left[2] * right[0] - left[0] * right[2],
        left[0] * right[1] - left[1] * right[0],
    ]

export define infinite_dipole(
    origin : Real[Fin 3], moment : Real[Fin 3], pickup : Real[Fin 3], scale : Real,
) : Real[Fin 3] !{} =
    let offset = pickup - origin
    let squared = sum(offset * offset)
    let direction <- cross3(moment, offset)
    return direction * (scale / (squared * sqrt(squared)))

export define sphere_dipole(
    origin : Real[Fin 3], moment : Real[Fin 3], pickup : Real[Fin 3], scale : Real,
) : Real[Fin 3] !{} =
    let offset = pickup - origin
    let distance = sqrt(sum(offset * offset))
    let radius = sqrt(sum(pickup * pickup))
    let projection = sum(offset * pickup)
    let radial_term = radius * distance + projection
    let denominator = distance * radial_term
    let grad_distance = offset / distance
    let grad_radius = pickup / radius
    let gradient = grad_distance * radial_term + distance * (grad_radius * distance + radius * grad_distance + pickup + offset)
    let cross <- cross3(moment, origin)
    return (cross * denominator - sum(cross * pickup) * gradient) * (scale / (denominator * denominator))
```

For a source at $r_0 = (1, 0, 0)$ and a sensor at $r = (0, 0, 2)$, the tangential moment $(0, 1, 0)$ gives a radial component of $1/(5\sqrt{5})$ in both conductors, with the constant set to one. The radial moment $(1, 0, 0)$ gives no field. The first test checks the radial component in each conductor to within $10^{-12}$ and requires the field of the radial source to be exactly zero. It also checks that a unit moment along $x$ at the origin gives exactly $(0, -1, 0)$ at $(0, 0, 1)$ in the unbounded conductor.

The second test examines the tangential components of the field in the sphere, in which the two conductors differ. At the same pickup the $x$ component is $-1/(10\sqrt{5})$, by eq. 25 of [Sarvas (1987)](https://doi.org/10.1088/0031-9155/32/1/004), and the $y$ component is zero. The test checks both to within $10^{-12}$.

At the oblique pickup $(1, 1, 2)$ the radial component again equals that of the unbounded conductor, and the absolute differences between the field vector and three reference values sum to less than $10^{-10}$. The host check `checks/test_meg_reference_values.py` obtains those values without the closed form, by integrating the unbounded radial field along the ray from the point to infinity and differentiating the resulting potential, and it agrees with them to within $10^{-11}$.

```qvr
define sphere_example() : Bool !{} =
    let origin = [1.0, 0.0, 0.0]
    let pickup = [0.0, 0.0, 2.0]
    let field <- sphere_dipole(origin, [0.0, 1.0, 0.0], pickup, 1.0)
    let infinite <- infinite_dipole(origin, [0.0, 1.0, 0.0], pickup, 1.0)
    let silent <- sphere_dipole(origin, [1.0, 0.0, 0.0], pickup, 1.0)
    let crossed <- infinite_dipole([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0], 1.0)
    let along_y = abs(crossed[0]) + abs(crossed[1] + 1.0) + abs(crossed[2])
    return abs(field[2] - 1.0 / (5.0 * sqrt(5.0))) < 1e-12 && abs(field[2] - infinite[2]) < 1e-12 && sum(abs(silent)) == 0.0 && along_y == 0.0

test "the sphere preserves the radial induction and screens a radial source" [numbers=float64] =
    expect sphere_example()

define tangential_example() : Bool !{} =
    let origin = [1.0, 0.0, 0.0]
    let moment = [0.0, 1.0, 0.0]
    let above <- sphere_dipole(origin, moment, [0.0, 0.0, 2.0], 1.0)
    let oblique = [1.0, 1.0, 2.0]
    let field <- sphere_dipole(origin, moment, oblique, 1.0)
    let unbounded <- infinite_dipole(origin, moment, oblique, 1.0)
    let reference = [0.015586122014445146, 0.04973360445974702, 0.056782855862950544]
    let tangential = abs(above[0] + 1.0 / (10.0 * sqrt(5.0))) < 1e-12 && abs(above[1]) < 1e-12
    let radial = abs(sum(field * oblique) - sum(unbounded * oblique)) < 1e-12
    return tangential && radial && sum(abs(field - reference)) < 1e-10

test "the sphere adds return currents to the tangential field" [numbers=float64] =
    expect tangential_example()
```

## Lead fields

A model of the head is a `FieldConductor` of [`electrophysiology.forward`](../../../electrophysiology/src/electrophysiology/forward.qvr.md#sensor-arrays-and-the-shared-lead-field), whose `reading` is the field at a point for a source. This module ascribes two modules to that signature, each with the constant `scale` as its one parameter. The `reading` of `InfiniteMedium` is `infinite_dipole`, and that of `OriginSphere` is `sphere_dipole` for a sphere centered at the origin.

`Sphere` is `F.Centered(OriginSphere)`, whose parameters are a `center` and the parameters of the sphere as `medium`. It subtracts the center from the position of the source and from the point before it evaluates `sphere_dipole`.

`Coils(M)` is the `SensorArray` of a conductor `M` whose sensors are coils, given as arrays of points, normals, and weights with one row for each sensor. Its `respond` evaluates `M.reading` at the points of each coil and passes the field to `respond` of [`meg.coils`](coils.qvr.md). The `values` of `F.ArrayField(Coils(M))` computes $F$: for source $s$ and a sensor $j$ with points $x_k$, normals $n_k$, and weights $w_k$,

$$F_{sj} = \sum_k w_k\; n_k \cdot B_s(x_k),$$

where $B_s$ is the field of a dipole at the position of source $s$ with its moment. Each source has a fixed moment, and so a source with free orientation occupies three rows. The type checker establishes that `InfiniteMedium` and `OriginSphere` have the types of a `FieldConductor` and that `Coils(M)` has those of a `SensorArray`. None of these modules checks its parameters or its geometry.

Positions and orientations must be expressed in one coordinate frame, and [`electrophysiology.frames`](../../../electrophysiology/src/electrophysiology/frames.qvr.md) converts between frames. Every sensor in an array must have the same number of points, though weights of zero can pad the smaller ones. A padding point must still be a valid point for the conductor, since its field is evaluated before it is multiplied by zero.

The test places a tangential and a radial source at one position in a sphere whose center is at $(2, 3, 4)$. Two sensors at one position with opposite normals have opposite responses to the first source, and so a channel that takes their difference records twice the response of either, $2/(5\sqrt{5})$, which the test checks to within $10^{-12}$. Neither sensor responds to the second source, whose amplitude of 5 thus leaves the channel unchanged, and the test requires that row of the lead field to be exactly zero. Changing the scale from 1 to 2.5 multiplies the response of the first sensor by 2.5, giving $1/(2\sqrt{5})$.

```qvr
export module InfiniteMedium : F.FieldConductor
    export family Params : Type = {scale : Real}
    export family Reading : Type = Real[Fin 3]

    export define reading(params : Params, origin : Real[Fin 3], moment : Real[Fin 3], point : Real[Fin 3]) : Reading !{} =
        infinite_dipole(origin, moment, point, params.scale)

export module OriginSphere : F.FieldConductor
    export family Params : Type = {scale : Real}
    export family Reading : Type = Real[Fin 3]

    export define reading(params : Params, origin : Real[Fin 3], moment : Real[Fin 3], point : Real[Fin 3]) : Reading !{} =
        sphere_dipole(origin, moment, point, params.scale)

export module Sphere = F.Centered(OriginSphere)

export module Coils(Medium : F.FieldConductor) : F.SensorArray
    export family Params : Type = Medium.Params
    export family Sensors[Count : Nat, Point : Nat] : Type = {points : Real[Fin Count, Fin Point, Fin 3], normals : Real[Fin Count, Fin Point, Fin 3], weights : Real[Fin Count, Fin Point]}

    define response[Point : Nat](
        params : Medium.Params, origin : Real[Fin 3], moment : Real[Fin 3],
        points : Real[Fin Point, Fin 3], normals : Real[Fin Point, Fin 3], weights : Real[Fin Point],
    ) : Real !{} =
        let indices = for k : Fin Point. int(k)
        let field <- traverse(indices, k -> Medium.reading(params, origin, moment, points[k]))
        C.respond[Point]({points = points, normals = normals, weights = weights}, field)

    export define respond[Count : Nat, Point : Nat](
        params : Params, origin : Real[Fin 3], moment : Real[Fin 3], sensors : Sensors[Count, Point],
    ) : Real[Fin Count] !{} =
        let points = sensors.points
        let normals = sensors.normals
        let weights = sensors.weights
        let indices = for j : Fin Count. int(j)
        let row <- traverse(indices, j -> response(params, origin, moment, points[j], normals[j], weights[j]))
        return row

module SphereCoils = Coils(Sphere)
module SphericalField = F.ArrayField(SphereCoils)

define sensor_geometry_example() : Bool !{} =
    let params : Sphere.Params = {center = [2.0, 3.0, 4.0], medium = {scale = 1.0}}
    let origins = [[3.0, 3.0, 4.0], [3.0, 3.0, 4.0]]
    let moments = [[0.0, 1.0, 0.0], [1.0, 0.0, 0.0]]
    let pickups = [[[2.0, 3.0, 6.0]], [[2.0, 3.0, 6.0]]]
    let normals = [[[0.0, 0.0, 1.0]], [[0.0, 0.0, -1.0]]]
    let sensors : SphereCoils.Sensors[2, 1] = {points = pickups, normals = normals, weights = [[1.0], [1.0]]}
    let field <- SphericalField.values[2, 2, 1](params, origins, moments, sensors)
    let scaled : Sphere.Params = {center = params.center, medium = {scale = 2.5}}
    let rescaled <- SphericalField.values[2, 2, 1](scaled, origins, moments, sensors)
    let model : F.Field[2, 2, 1] = F.Field(field, [[1.0], [-1.0]])
    let recorded <- F.project[1, 2, 2, 1]([[1.0, 5.0]], model)
    return abs(recorded[0, 0] - 2.0 / (5.0 * sqrt(5.0))) < 1e-12 && sum(abs(field[1])) == 0.0 && abs(rescaled[0, 0] - 0.5 / sqrt(5.0)) < 1e-12

test "the same conductor evaluates signed pickups and screens the radial source" [numbers=float64] =
    expect sensor_geometry_example()
```


## Linearity of the lead field

The magnetic field of a current dipole is linear in its moment, and a coil's response is a weighted sum of the field at its points, so that the lead field is linear in the moment as well. The property below checks this for both conductors through `F.linear_in_moment`, which is written once against `SensorArray`. It runs on 40 drawn pairs of moments $m_1$ and $m_2$ and coefficients $a$ and $b$, for a dipole at $(0.1, 0.2, 0.3)$ and two gradiometers of two points each. The summed absolute difference between the field of $a m_1 + b m_2$ and the same combination of the two fields must be at most $10^{-10}$ times $(1 + \lvert a \rvert + \lvert b \rvert)(1 + \lVert m_1 \rVert_1 + \lVert m_2 \rVert_1)$, which is the tolerance of that law. The 40 cases support the law for this geometry and for the generator's range of moments and coefficients.

```qvr
module UnboundedCoils = Coils(InfiniteMedium)

define both_linear(first : Real[Fin 3], second : Real[Fin 3], a : Real, b : Real) : Bool !{} =
    let origin = [0.1, 0.2, 0.3]
    let gradiometers : SphereCoils.Sensors[2, 2] = {points = [[[0.0, 0.0, 2.0], [0.0, 0.0, 2.5]], [[1.0, 1.0, 2.0], [1.2, 1.2, 2.4]]], normals = [[[0.0, 0.0, 1.0], [0.0, 0.0, 1.0]], [[0.0, 0.6, 0.8], [0.0, 0.6, 0.8]]], weights = [[1.0, -1.0], [1.0, -1.0]]}
    let sphere : Sphere.Params = {center = [0.0, 0.0, 0.0], medium = {scale = 1.0}}
    let unbounded : InfiniteMedium.Params = {scale = 1.0}
    let spherical <- F.linear_in_moment[2, 2](SphereCoils, sphere, origin, first, second, a, b, gradiometers)
    let infinite <- F.linear_in_moment[2, 2](UnboundedCoils, unbounded, origin, first, second, a, b, gradiometers)
    return spherical && infinite

property "the lead field of a combination of moments is the combination of their lead fields" [numbers=float64, cases=40, seed=67] forall (first : Real[Fin 3], second : Real[Fin 3], a : Real, b : Real) =
    expect both_linear(first, second, a, b)
```

## References

- Sarvas, J. (1987). Basic mathematical and electromagnetic concepts of the biomagnetic inverse problem. *Physics in Medicine and Biology*, 32(1), 11–22. [doi:10.1088/0031-9155/32/1/004](https://doi.org/10.1088/0031-9155/32/1/004)
