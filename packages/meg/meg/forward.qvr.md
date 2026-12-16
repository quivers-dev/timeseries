# Magnetic forward operators

A raw magnetic lead field gives the response of each sensor to a unit source
current. For a pickup coil this response includes the sensitivity and
orientation of the coil. For a gradiometer it includes the signed difference
between pickups.

A further map can model a linear compensation or combine raw pickups into
measurement channels. With $J$ the current series, $F$ its raw field, and $P$
the sensor map, the resulting predicted recording is $JFP$.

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

For an identity field the raw sensors record the source currents. A
difference map with weights $(1,-1)$ takes two raw sensor values $(3,5)$ to
$-2$.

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

In a homogeneous unbounded conductor, a unit current dipole has moment
$q$ at $r_0$. The induction at $r$ is
$c\,q\times(r-r_0)/\|r-r_0\|^3$, where $c=\mu_0/(4\pi)$.
In a spherical conductor, the radial component outside the conductor agrees
with this expression even though the full vector can differ. The full spherical
field follows from differentiating $(q\times r_0)\cdot r / F$ with respect
to $r$, where
$F=\|a\|(\|r\|\|a\|+a\cdot r)$ and $a=r-r_0$.
Positions are relative to the sphere center. For an array, dot the result
with each pickup orientation and combine pickups with `magnetic`.
[Sarvas (1987, §§3–4)](https://doi.org/10.1088/0031-9155/32/1/004).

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

With $r_0=(1,0,0)$, $q=(0,1,0)$, and $r=(0,0,2)$, the radial field is
$1/(5\sqrt 5)$ when $c=1$. Taking $q=(1,0,0)$ instead gives a zero field,
since the orientation is radial at the source.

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

## Lead fields from coil geometry

A conductor specifies the induction at a point for a given source moment.
A coil then integrates the component of that induction along its normal.
The `LeadField` functor assembles a row for each oriented source and a
column for each coil. Give source and sensor positions and orientations in
the same coordinate frame. With `Sphere`, a source radial to the declared
center has zero response at every coil.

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
