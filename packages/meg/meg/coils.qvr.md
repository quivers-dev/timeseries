---
title: "Coil response"
description: "Weighted point sums that describe magnetometers, axial and planar gradiometers, and optically pumped sensors, with their field responses."
---

A magnetic sensor does not report the field at a point. A pickup coil responds to the flux through its area, a gradiometer to the difference between two coils, and an optically pumped magnetometer to the component of the field along its sensitive axis. This module represents all of these as a weighted sum over points.

A `Coil` consists of points $x_k$, unit normals $n_k$, and weights $w_k$. Its response to a field $B$ is

$$\sum_k w_k\; n_k \cdot B(x_k).$$

With weights that sum to one over the area of a coil, this approximates the mean of the normal component, in tesla. The module constructs two simple rules.

- `point` has one point with a given gain, for a small magnetometer or an optically pumped one.
- `difference` has two points separated by $\delta$ along a unit vector $u$ around a center $x$, with weights $\pm 1/\delta$. Its response, $n \cdot [B(x + \tfrac{\delta}{2}u) - B(x - \tfrac{\delta}{2}u)]/\delta$, approximates the derivative of $n \cdot B$ along $u$, in tesla per meter.

```qvr
export family Coil[Point : Nat] : Type = {points : Real[Fin Point, Fin 3], normals : Real[Fin Point, Fin 3], weights : Real[Fin Point]}

export define respond[Point : Nat](coil : Coil[Point], field : Real[Fin Point, Fin 3]) : Real !{} =
    let projected = for p : Fin Point. sum(coil.normals[p] * field[p])
    return sum(coil.weights * projected)

export define point(center : Real[Fin 3], normal : Real[Fin 3], gain : Real) : Coil[1] !{} =
    return {points = [center], normals = [normal], weights = [gain]}

export define difference(
    center : Real[Fin 3], normal : Real[Fin 3], direction : Real[Fin 3], separation : Real,
) : Coil[2] !{} =
    let offset = (0.5 * separation) * direction
    let weights = [1.0 / separation, -1.0 / separation]
    return {points = [center + offset, center - offset], normals = [normal, normal], weights = weights}
```

For an axial gradiometer, $u$ is the normal $n$. For a planar gradiometer, $u$ lies in the plane of the coil. Both respond weakly to distant sources, whose fields are nearly uniform over the sensor. The separation must be positive, and an extended coil can be described by supplying its own points and weights.

## Example

In the field $B(x, y, z) = (2z, 0, 2x)$, a magnetometer at $x = 0.3$ with normal $z$ records $0.6$. A planar gradiometer along $x$ records the derivative $2$, and an axial one records zero, since $B_z$ does not depend on $z$. The test also checks that a uniform field gives a gradiometer no response.

```qvr
define linear_field[Point : Nat](coil : Coil[Point]) : Real !{} =
    let values = for p : Fin Point. [2.0 * coil.points[p, 2], 0.0, 2.0 * coil.points[p, 0]]
    respond[Point](coil, values)

define coil_responses() : Bool !{} =
    let center = [0.3, 0.0, 0.0]
    let normal = [0.0, 0.0, 1.0]
    let sensor <- point(center, normal, 1.0)
    let planar <- difference(center, normal, [1.0, 0.0, 0.0], 0.1)
    let axial <- difference(center, normal, normal, 0.1)
    let magnetometer <- linear_field[1](sensor)
    let perpendicular <- linear_field[2](planar)
    let parallel <- linear_field[2](axial)
    let homogeneous <- respond[2](planar, [[1.0, 2.0, 3.0], [1.0, 2.0, 3.0]])
    let optical <- point(center, [1.0, 0.0, 0.0], 0.9)
    let calibrated <- respond[1](optical, [[1.0, 2.0, 3.0]])
    let expected = abs(magnetometer - 0.6) < 1e-12 && abs(perpendicular - 2.0) < 1e-12
    return expected && parallel == 0.0 && homogeneous == 0.0 && calibrated == 0.9

test "pickup axes, gain, and baseline distinguish sensor responses" [numbers=float64] =
    expect coil_responses()
```

The response is linear in the field, and a difference coil does not respond to a field that is the same at its two points. The properties check both exactly on drawn rational fields, with a rational separation.

```qvr
define linear_response(normals : Real[Fin 2, Fin 3], weights : Real[Fin 2], a : Real[Fin 2, Fin 3], b : Real[Fin 2, Fin 3], scale : Real) : Bool !{} =
    let coil : Coil[2] = {points = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]], normals = normals, weights = weights}
    let combined <- respond[2](coil, a + scale * b)
    let first <- respond[2](coil, a)
    let second <- respond[2](coil, b)
    return combined == first + scale * second

property "a coil's response is linear in the field" [cases=50, seed=7] forall (normals : Real[Fin 2, Fin 3], weights : Real[Fin 2], a : Real[Fin 2, Fin 3], b : Real[Fin 2, Fin 3], scale : Real) =
    expect linear_response(normals, weights, a, b, scale)

define uniform_cancels(field : Real[Fin 3], normal : Real[Fin 3], direction : Real[Fin 3]) : Bool !{} =
    let gradiometer <- difference([0.0, 0.0, 0.0], normal, direction, 0.25)
    let response <- respond[2](gradiometer, [field, field])
    return response == 0.0

property "a difference coil cancels a uniform field" [cases=50, seed=9] forall (field : Real[Fin 3], normal : Real[Fin 3], direction : Real[Fin 3]) =
    expect uniform_cancels(field, normal, direction)
```
