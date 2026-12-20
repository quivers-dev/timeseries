---
title: "Magnetic forward operators"
description: "Current dipole fields in unbounded and spherical conductors, and lead fields for any coil array and channel map."
---

The forward model for MEG predicts the response of each sensor from the currents in the brain. This module combines a lead field with a map from sensors to channels, and it computes lead fields for two conductors and for any [coil](coils.qvr.md).

Let $F$ give the response of each raw sensor to a unit current at each source, including the orientation and sensitivity of the sensor, and let $P$ map raw sensors to channels, as when a system subtracts the signal of reference sensors. `magnetic` packages them as the `Field` of [`electrophysiology.forward`](https://github.com/quivers-dev/timeseries/blob/main/packages/electrophysiology/src/electrophysiology/forward.qvr.md), which predicts the recording $JFP$ from currents $J$. `project_unmixed` computes $JF$, for systems whose channels are the raw sensors.

```qvr
import electrophysiology.forward as F
import meg.coils as C

export define magnetic[Source : Nat, Sensor : Nat, Channel : Nat](
    field : Real[Fin Source, Fin Sensor],
    sensors : Real[Fin Sensor, Fin Channel],
) : F.Field[Source, Sensor, Channel] !{} =
    return F.Field(field, sensors)

export define project_unmixed[Time : Nat, Source : Nat, Channel : Nat](
    currents : Real[Fin Time, Fin Source], field : Real[Fin Source, Fin Channel],
) : Real[Fin Time, Fin Channel] !{} =
    let values <- F.raw_project[Time, Source, Channel](currents, field)
    return values
```

In the test, the lead field is the identity, so the raw sensors record the currents $(3, 5)$, and a channel that subtracts the second from the first records $-2$.

```qvr
define field_example() : Bool !{} =
    let field = [[1.0, 0.0], [0.0, 1.0]]
    let currents = [[3.0, 5.0]]
    let raw <- project_unmixed[1, 2, 2](currents, field)
    let operator <- magnetic[2, 2, 1](field, [[1.0], [-1.0]])
    let projected <- F.project[1, 2, 2, 1](currents, operator)
    return raw[0, 0] == 3.0 && raw[0, 1] == 5.0 && projected[0, 0] == -2.0

test "magnetic fields can be projected before or after coil combination" [numbers=float64] =
    expect field_example()
```

## Fields of a current dipole

A current dipole with moment $q$ at $r_0$ in an unbounded homogeneous conductor produces the magnetic field

$$B(r) = \frac{\mu_0}{4\pi} \, \frac{q \times (r - r_0)}{\lVert r - r_0 \rVert^3}.$$

The functions take the constant $\mu_0/4\pi$ as the argument `scale`, so that the units are the caller's choice.

The head is closer to a sphere than to an unbounded medium, and the currents that return through the tissue then contribute to the field. For a conductor with spherical symmetry, the field outside it has a closed form that does not depend on the conductivity or the radius. With positions relative to the center, $a = r - r_0$, and

$$F = \lVert a \rVert \big(\lVert r \rVert\, \lVert a \rVert + a \cdot r\big),$$

the field is ([Sarvas, 1987, §§3–4](https://doi.org/10.1088/0031-9155/32/1/004))

$$B(r) = \frac{\mu_0}{4\pi F^2} \Big[ F\, (q \times r_0) - \big((q \times r_0) \cdot r\big)\, \nabla F \Big].$$

Two consequences are important for interpreting recordings. The radial component $B(r) \cdot r$ is the same as in an unbounded medium, so the return currents do not affect a sensor that points at the center. And the field is zero when $q$ is parallel to $r_0$, so that MEG does not detect a radial source in a sphere. EEG does.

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

For a source at $r_0 = (1, 0, 0)$ and a sensor at $r = (0, 0, 2)$, the tangential moment $(0, 1, 0)$ gives a radial component of $1/(5\sqrt{5})$ in both conductors, with the constant set to one. The radial moment $(1, 0, 0)$ gives no field.

```qvr
define sphere_example() : Bool !{} =
    let origin = [1.0, 0.0, 0.0]
    let pickup = [0.0, 0.0, 2.0]
    let field <- sphere_dipole(origin, [0.0, 1.0, 0.0], pickup, 1.0)
    let infinite <- infinite_dipole(origin, [0.0, 1.0, 0.0], pickup, 1.0)
    let silent <- sphere_dipole(origin, [1.0, 0.0, 0.0], pickup, 1.0)
    return abs(field[2] - 1.0 / (5.0 * sqrt(5.0))) < 1e-12 && abs(field[2] - infinite[2]) < 1e-12 && sum(abs(silent)) == 0.0

test "the sphere preserves the radial induction and screens a radial source" [numbers=float64] =
    expect sphere_example()
```

## Lead fields

`Conductor` is the interface to a model of the head, with the field at a point for a source as its one operation. `InfiniteMedium` and `Sphere` are its two instances. `LeadField` computes $F$ for any instance: for source $s$ and a sensor with points $x_k$, normals $n_k$, and weights $w_k$,

$$F_{sj} = \sum_k w_k\; n_k \cdot B_s(x_k).$$

Positions and orientations must be in one coordinate frame, and [`electrophysiology.frames`](https://github.com/quivers-dev/timeseries/blob/main/packages/electrophysiology/src/electrophysiology/frames.qvr.md) converts between frames. Every sensor in an array must have the same number of points, though weights of zero can pad the smaller ones.

The test places a tangential and a radial source in a sphere whose center is not the origin. Two sensors at one position with opposite normals have opposite responses to the first source, so their difference is twice the response of either, and neither responds to the second.

```qvr
export signature Conductor
    family Params : Type
    define induction(params : Params, origin : Real[Fin 3], moment : Real[Fin 3], point : Real[Fin 3]) : Real[Fin 3] !{}

export module InfiniteMedium : Conductor
    export family Params : Type = {scale : Real}

    export define induction(params : Params, origin : Real[Fin 3], moment : Real[Fin 3], point : Real[Fin 3]) : Real[Fin 3] !{} =
        infinite_dipole(origin, moment, point, params.scale)

export module Sphere : Conductor
    export family Params : Type = {center : Real[Fin 3], scale : Real}

    export define induction(params : Params, origin : Real[Fin 3], moment : Real[Fin 3], point : Real[Fin 3]) : Real[Fin 3] !{} =
        sphere_dipole(origin - params.center, moment, point - params.center, params.scale)

export module LeadField(Medium : Conductor)
    define response[Point : Nat](
        params : Medium.Params, origin : Real[Fin 3], moment : Real[Fin 3],
        points : Real[Fin Point, Fin 3], normals : Real[Fin Point, Fin 3], weights : Real[Fin Point],
    ) : Real !{} =
        let indices = for k : Fin Point. int(k)
        let field <- traverse(indices, k -> Medium.induction(params, origin, moment, points[k]))
        C.respond[Point]({points = points, normals = normals, weights = weights}, field)

    define sensor_row[Sensor : Nat, Point : Nat](
        params : Medium.Params, origin : Real[Fin 3], moment : Real[Fin 3],
        points : Real[Fin Sensor, Fin Point, Fin 3], normals : Real[Fin Sensor, Fin Point, Fin 3],
        weights : Real[Fin Sensor, Fin Point],
    ) : Real[Fin Sensor] !{} =
        let indices = for j : Fin Sensor. int(j)
        let row <- traverse(indices, j -> response(params, origin, moment, points[j], normals[j], weights[j]))
        return row

    export define values[Source : Nat, Sensor : Nat, Point : Nat](
        params : Medium.Params, origins : Real[Fin Source, Fin 3], moments : Real[Fin Source, Fin 3],
        points : Real[Fin Sensor, Fin Point, Fin 3], normals : Real[Fin Sensor, Fin Point, Fin 3],
        weights : Real[Fin Sensor, Fin Point],
    ) : Real[Fin Source, Fin Sensor] !{} =
        let indices = for s : Fin Source. int(s)
        let field <- traverse(indices, s -> sensor_row(params, origins[s], moments[s], points, normals, weights))
        return field

module SphericalField = LeadField(Sphere)

define sensor_geometry_example() : Bool !{} =
    let params : Sphere.Params = {center = [2.0, 3.0, 4.0], scale = 1.0}
    let origins = [[3.0, 3.0, 4.0], [3.0, 3.0, 4.0]]
    let moments = [[0.0, 1.0, 0.0], [1.0, 0.0, 0.0]]
    let pickups = [[[2.0, 3.0, 6.0]], [[2.0, 3.0, 6.0]]]
    let normals = [[[0.0, 0.0, 1.0]], [[0.0, 0.0, -1.0]]]
    let field <- SphericalField.values[2, 2, 1](params, origins, moments, pickups, normals, [[1.0], [1.0]])
    let model <- magnetic[2, 2, 1](field, [[1.0], [-1.0]])
    let recorded <- F.project[1, 2, 2, 1]([[1.0, 5.0]], model)
    return abs(recorded[0, 0] - 2.0 / (5.0 * sqrt(5.0))) < 1e-12 && sum(abs(field[1])) == 0.0

test "the same conductor evaluates signed pickups and screens the radial source" [numbers=float64] =
    expect sensor_geometry_example()
```

## References

- Sarvas, J. (1987). Basic mathematical and electromagnetic concepts of the biomagnetic inverse problem. *Physics in Medicine and Biology*, 32(1), 11–22. [doi:10.1088/0031-9155/32/1/004](https://doi.org/10.1088/0031-9155/32/1/004)
