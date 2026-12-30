---
title: "Signal-space separation"
description: "Separates brain fields from external interference by a joint harmonic fit, and rejects nearby interference by its time course."
---

The field of the brain is many orders of magnitude weaker than that of the surroundings, and so interference has to be removed from a recording before it can be interpreted. Signal-space separation (SSS; [Taulu and Kajola, 2005](https://doi.org/10.1063/1.1935742)) does so using the geometry of the sensors. Between the head and the surroundings there are no currents, and the field there is the sum of one part whose sources lie inside the sensor array and another whose sources lie outside it. Each part can be expanded in its own set of harmonic functions, and fitting both expansions to the sensors separates them.

This module performs the separation, given the values of the two sets of functions at the sensors. It also implements the temporal extension of [Taulu and Simola (2006)](https://doi.org/10.1088/0031-9155/51/7/008), which removes interference from sources close to the sensors. It does not construct the harmonic functions or calibrate the sensors.

## Separation by a joint fit

Let the columns of $S_{\mathrm{in}}$ and $S_{\mathrm{out}}$ be the responses of the sensors to the internal and external functions. A sample $y$ is modeled as

$$y = S_{\mathrm{in}}\, \alpha + S_{\mathrm{out}}\, \beta + \varepsilon.$$

With $S = [S_{\mathrm{in}}\ S_{\mathrm{out}}]$, the least-squares estimate of the coefficients is $S^{+} y$, where $S^{+}$ is the pseudoinverse. Multiplying each block of coefficients by its own basis reconstructs the internal and external fields, and what remains is the residual. The two bases are not orthogonal in general. The internal reconstruction is thus an oblique projection, and fitting one basis alone would attribute part of the other field to it.

`sss` computes the pseudoinverse and returns it, split into its internal and external rows, together with the two bases as a `Spatial`. `reconstruct` applies a `Spatial` to a recording, which has a row for each time and a column for each sensor, and returns a `Split` of the internal field, the external field, and the residual, in that order. `internal_operator` returns the matrix $M$ for which the internal field of a recording $Y$ is $YM$.

The internal coefficients describe the field and not the sensors. Multiplying them by the internal basis of another array, with its columns in the same order and normalization, thus predicts what that array would have recorded ([Taulu and Kajola, 2005, §V.B, eq. 39](https://doi.org/10.1063/1.1935742)). `reconstruct_at` does this, for instance to express recordings with different head positions in a common one.

`sss` returns a `SeparationProblem` when the fit is not well determined, for the first of the following reasons that applies. It reports `EmptyAxis` when there are no sensors or when either basis has no columns, `InvalidTolerance` unless `relative_cutoff` lies strictly between zero and one, and `NonfiniteBasis` when either basis contains a value that is not finite. A singular value of $S$ counts toward its rank if it exceeds `relative_cutoff` times the largest, and `RankDeficient` reports the rank that was found and the number of columns when the two differ, which is always the case with fewer sensors than columns.

The bases and the recording must be in the same units, and where magnetometers and gradiometers are combined, their rows should be scaled to comparable magnitudes. Neither condition can be checked from the matrices alone.

```qvr
import std.data as D
import std.math as Math

export family SeparationProblem : Type
    constructor EmptyAxis : SeparationProblem
    constructor InvalidTolerance : SeparationProblem
    constructor NonfiniteBasis : SeparationProblem
    constructor NonfiniteWindow : SeparationProblem
    constructor RankDeficient : Int, Int -> SeparationProblem

export family Spatial[Sensor : Nat, Internal : Nat, External : Nat] : Type
    constructor Spatial : Real[Fin Sensor, Fin Internal], Real[Fin Sensor, Fin External], Real[Fin Internal, Fin Sensor], Real[Fin External, Fin Sensor] -> Spatial[Sensor, Internal, External]

export family Split[Time : Nat, Sensor : Nat] : Type
    constructor Split : Real[Fin Time, Fin Sensor], Real[Fin Time, Fin Sensor], Real[Fin Time, Fin Sensor] -> Split[Time, Sensor]

define finite_matrix[Row : Nat, Column : Nat](matrix : Real[Fin Row, Fin Column]) : Bool !{} =
    return sum(sum(real(matrix - matrix != 0.0))) == 0.0

export define sss[Sensor : Nat, Internal : Nat, External : Nat](
    inside : Real[Fin Sensor, Fin Internal], outside : Real[Fin Sensor, Fin External],
    relative_cutoff : Real,
) : D.Result[SeparationProblem, Spatial[Sensor, Internal, External]] !{} =
    let internal_count = length(adjoint(inside))
    let external_count = length(adjoint(outside))
    if length(inside) == 0 || internal_count == 0 || external_count == 0 then
        return D.Err(EmptyAxis)
    else
        if not (relative_cutoff > 0.0 && relative_cutoff < 1.0) then
            return D.Err(InvalidTolerance)
        else
            let inside_ok <- finite_matrix[Sensor, Internal](inside)
            let outside_ok <- finite_matrix[Sensor, External](outside)
            if inside_ok && outside_ok then
                let in_rows = adjoint(inside)
                let out_rows = adjoint(outside)
                let stacked = for mode : Fin nat_add(Internal, External). select(int(mode) < internal_count, in_rows[min(int(mode), internal_count - 1)], out_rows[max(0, int(mode) - internal_count)])
                let basis = adjoint(stacked)
                let required = internal_count + external_count
                let rank = matrix_rank(basis, relative_cutoff)
                if rank == required then
                    let decoder = pinv(basis, relative_cutoff)
                    let recover_inside = for i : Fin Internal. decoder[int(i)]
                    let recover_outside = for i : Fin External. decoder[internal_count + int(i)]
                    return D.Ok(Spatial(inside, outside, recover_inside, recover_outside))
                else
                    return D.Err(RankDeficient(rank, required))
            else
                return D.Err(NonfiniteBasis)

export define internal_operator[Sensor : Nat, Internal : Nat, External : Nat](
    spatial : Spatial[Sensor, Internal, External],
) : Real[Fin Sensor, Fin Sensor] !{} =
    case spatial
        Spatial(inside, _, recover, _) =>
            return adjoint(matmul(inside, recover))

export define reconstruct[Time : Nat, Sensor : Nat, Internal : Nat, External : Nat](
    spatial : Spatial[Sensor, Internal, External], data : Real[Fin Time, Fin Sensor],
) : Split[Time, Sensor] !{} =
    case spatial
        Spatial(inside, outside, recover_inside, recover_outside) =>
            let to_inside : ObliqueProjection.Operator[Time, Sensor, Internal] = {basis = inside, recover = recover_inside}
            let to_outside : ObliqueProjection.Operator[Time, Sensor, External] = {basis = outside, recover = recover_outside}
            let internal <- ObliqueProjection.apply[Time, Sensor, Internal](to_inside, data)
            let external <- ObliqueProjection.apply[Time, Sensor, External](to_outside, data)
            return Split(internal, external, data - (internal + external))

export define reconstruct_at[Time : Nat, Sensor : Nat, Internal : Nat, External : Nat, Target : Nat](
    spatial : Spatial[Sensor, Internal, External], data : Real[Fin Time, Fin Sensor],
    target_inside : Real[Fin Target, Fin Internal],
) : Real[Fin Time, Fin Target] !{} =
    case spatial
        Spatial(_, _, recover, _) =>
            return matmul(matmul(data, adjoint(recover)), adjoint(target_inside))
```

## Interference from nearby sources

A source very close to the sensors, such as a dental implant, satisfies neither expansion well, and some of its field leaks into the internal reconstruction. The temporal extension, tSSS, identifies it by its time course. Activity of the brain should appear only in the internal part, and so a waveform that also appears in a part that should contain no brain activity is taken to be interference ([Taulu and Simola, 2006](https://doi.org/10.1088/0031-9155/51/7/008)).

Within a window of time, let $Q_i$ and $Q_r$ be orthonormal bases for the waveforms of the internal reconstruction and of a reference. The singular values of $Q_i^{\mathsf T} Q_r$ are the cosines of the principal angles between the two spaces, or their canonical correlations, and a value of one means that a waveform lies in both. `tsss` finds them from the eigenvalues of

$$(Q_i^{\mathsf T} Q_r)^{\mathsf T} (Q_i^{\mathsf T} Q_r),$$

which are their squares, and it clamps each eigenvalue to $[0, 1]$, so that rounding cannot give a squared correlation outside that interval. For each correlation that strictly exceeds `limit`, it takes the corresponding waveform in the reference space. With these waveforms as the orthonormal columns of $V$, `reject_shared` computes

$$Y - V (V^{\mathsf T} Y)$$

for data $Y$ with a row for each time, without forming a matrix indexed by pairs of times. This is an orthogonal projection, and so applying it twice has the same result as applying it once. `tsss` returns the selected waveforms and their number as a `Temporal`, and `temporal_rank` returns that number.

`tsss` returns `EmptyAxis` when the window has no times or either input has no columns, `InvalidTolerance` unless `energy_cutoff` lies strictly between zero and one and `limit` is positive and at most one, and `NonfiniteWindow` when either input contains a value that is not finite. It checks these conditions in that order. An input that is zero throughout is not refused, since it has no waveform above the energy cutoff, and `tsss` then returns a `Temporal` that selects nothing and whose rank is zero.

The reference can be the external coefficients, the reconstructed external field, or the residual of the separation, and each exposes different interference. Four conditions bear on the interpretation of the result.

- A selected waveform is removed entirely, including any brain activity that follows it. A limit of one removes nothing.
- The waveforms are estimated from the data, so the operation is linear only once they are fixed. The same operation can then be applied to the prediction of a model.
- The comparison includes the mean of the window unless both inputs have been centered.
- Each input is divided by its largest absolute entry before its Gram matrix is formed. `energy_cutoff` is relative to the largest eigenvalue of each Gram matrix, and it is thus a cutoff on squared singular values. Directions at or below it are excluded from the bases.

```qvr
export family Temporal[Time : Nat, Reference : Nat] : Type
    constructor Temporal : Real[Fin Time, Fin Reference], Int -> Temporal[Time, Reference]

define time_basis[Time : Nat, Feature : Nat](
    values : Real[Fin Time, Fin Feature], energy_cutoff : Real,
) : Real[Fin Time, Fin Feature] !{} =
    let scale = max(max(abs(values), axis=1), axis=0)
    let normalized = values / select(scale > 0.0, scale, 1.0)
    let gram = matmul(adjoint(normalized), normalized)
    let modes = eigh(gram)
    let active = modes.values > energy_cutoff * max(modes.values, axis=0)
    let safe = select(active, modes.values, 1.0)
    let weights = select(active, 1.0 / sqrt(safe), 0.0)
    return matmul(normalized, matmul(modes.vectors, diag(weights)))

export define tsss[Time : Nat, Internal : Nat, Reference : Nat](
    internal : Real[Fin Time, Fin Internal], reference : Real[Fin Time, Fin Reference],
    energy_cutoff : Real, limit : Real,
) : D.Result[SeparationProblem, Temporal[Time, Reference]] !{} =
    if length(internal) == 0 || length(adjoint(internal)) == 0 || length(adjoint(reference)) == 0 then
        return D.Err(EmptyAxis)
    else
        if not (energy_cutoff > 0.0 && energy_cutoff < 1.0 && limit > 0.0 && limit <= 1.0) then
            return D.Err(InvalidTolerance)
        else
            let inside_ok <- finite_matrix[Time, Internal](internal)
            let reference_ok <- finite_matrix[Time, Reference](reference)
            if inside_ok && reference_ok then
                let inside <- time_basis[Time, Internal](internal, energy_cutoff)
                let ref <- time_basis[Time, Reference](reference, energy_cutoff)
                let cross = matmul(adjoint(inside), ref)
                let modes = eigh(matmul(adjoint(cross), cross))
                let correlation_squared = min(1.0, max(0.0, modes.values))
                let selected = correlation_squared > (limit * limit)
                let directions = matmul(ref, matmul(modes.vectors, diag(real(selected))))
                return D.Ok(Temporal(directions, int(sum(real(selected)))))
            else
                return D.Err(NonfiniteWindow)

export define temporal_rank[Time : Nat, Reference : Nat](operation : Temporal[Time, Reference]) : Int !{} =
    case operation
        Temporal(_, rank) =>
            return rank

export define reject_shared[Time : Nat, Reference : Nat, Channel : Nat](
    operation : Temporal[Time, Reference], data : Real[Fin Time, Fin Channel],
) : Real[Fin Time, Fin Channel] !{} =
    case operation
        Temporal(directions, _) =>
            return data - matmul(directions, matmul(adjoint(directions), data))
```

## Examples

The spatial example has one internal function, with responses $(1, 1, 0)$ at three sensors, and one external function, with responses $(0, 1, 1)$. The two overlap at the second sensor. The first row of the recording is $2(1, 1, 0) - (0, 1, 1)$ plus the residual $(0.5, -0.5, 0.5)$, which is orthogonal to both functions, and the joint fit recovers both coefficients and the residual. The test also checks that `internal_operator` reproduces the internal field and that `reconstruct_at` gives the coefficients times a second basis $(2, -1)$.

A pair of proportional bases at two sensors is reported as having rank 1 where 2 is required.

In the first temporal example, the reference has two columns, one of them zero, and shares one of two internal waveforms. Rejection with a limit of $0.98$ removes that waveform, retains the other, and has no further effect when repeated. In the second, the internal waveform $(1, 0)$ and the reference waveform $(0.8, 0.6)$ have correlation $0.8$. The waveform is rejected with a limit of $0.79$, leaving $(0.36, -0.48)$, and the data are returned unchanged with a limit of $0.81$. A reference that is zero throughout selects no waveform.

The last two tests check the other kinds of refusal. `sss` reports `EmptyAxis` with no sensors or no internal column, `InvalidTolerance` for a cutoff of 1 or 0, and `NonfiniteBasis` for a basis entry that is not a number. `tsss` reports `EmptyAxis` with no times, `InvalidTolerance` for a limit of 0 or 1.5 and for an energy cutoff of 1, and `NonfiniteWindow` for an infinite entry of the window.

The tests compare sums of absolute errors with $10^{-12}$, and the data retained under the higher limit must equal the input exactly.

```qvr
define spatial_fixture() : Bool !{} =
    let fit <- sss[3, 1, 1]([[1.0], [1.0], [0.0]], [[0.0], [1.0], [1.0]], 1e-10)
    case fit
        D.Err(_) =>
            return false
        D.Ok(spatial) =>
            let data = [[2.5, 0.5, -0.5], [-1.25, 2.25, 2.75]]
            let split <- reconstruct[2, 3, 1, 1](spatial, data)
            let operation <- internal_operator[3, 1, 1](spatial)
            let virtual_field <- reconstruct_at[2, 3, 1, 1, 2](spatial, data, [[2.0], [-1.0]])
            case split
                Split(inside, outside, residual) =>
                    let inside_error = sum(sum(abs(inside - [[2.0, 2.0, 0.0], [-1.0, -1.0, 0.0]])))
                    let outside_error = sum(sum(abs(outside - [[0.0, -1.0, -1.0], [0.0, 3.0, 3.0]])))
                    let residual_error = sum(sum(abs(residual - [[0.5, -0.5, 0.5], [-0.25, 0.25, -0.25]])))
                    let operator_error = sum(sum(abs(matmul(data, operation) - inside)))
                    let virtual_error = sum(sum(abs(virtual_field - [[4.0, -2.0], [-2.0, 1.0]])))
                    return inside_error + outside_error + residual_error + operator_error + virtual_error < 1e-12

define rank_fixture() : Bool !{} =
    let fit <- sss[2, 1, 1]([[1.0], [2.0]], [[2.0], [4.0]], 1e-10)
    case fit
        D.Err(RankDeficient(actual, required)) =>
            return actual == 1 && required == 2
        _ =>
            return false

define shared_fixture() : Bool !{} =
    let internal = [[1.0, 0.0], [-1.0, 0.0], [0.0, 1.0], [0.0, -1.0]]
    let reference = [[2.0, 0.0], [-2.0, 0.0], [0.0, 0.0], [0.0, 0.0]]
    let fitted <- tsss[4, 2, 2](internal, reference, 1e-10, 0.98)
    case fitted
        D.Err(_) =>
            return false
        D.Ok(operation) =>
            let rank <- temporal_rank[4, 2](operation)
            let clean <- reject_shared[4, 2, 2](operation, internal)
            let twice <- reject_shared[4, 2, 2](operation, clean)
            let expected = [[0.0, 0.0], [0.0, 0.0], [0.0, 1.0], [0.0, -1.0]]
            return rank == 1 && sum(sum(abs(clean - expected))) < 1e-12 && sum(sum(abs(clean - twice))) < 1e-12

define threshold_fixture() : Bool !{} =
    let internal = [[1.0], [0.0]]
    let reference = [[0.8], [0.6]]
    let reject <- tsss[2, 1, 1](internal, reference, 1e-10, 0.79)
    let keep <- tsss[2, 1, 1](internal, reference, 1e-10, 0.81)
    let empty <- tsss[2, 1, 1](internal, [[0.0], [0.0]], 1e-10, 0.79)
    case (reject, keep, empty)
        (D.Ok(below), D.Ok(above), D.Ok(zero)) =>
            let changed <- reject_shared[2, 1, 1](below, internal)
            let unchanged <- reject_shared[2, 1, 1](above, internal)
            let rank <- temporal_rank[2, 1](zero)
            return rank == 0 && sum(sum(abs(changed - [[0.36], [-0.48]]))) < 1e-12 && sum(sum(abs(unchanged - internal))) == 0.0
        _ =>
            return false

test "joint fitting separates nonorthogonal sensor bases and supports a new sensor basis" [numbers=float64] =
    expect spatial_fixture()

test "overlapping sensor bases disclose the rank of the combined fit" [numbers=float64] =
    expect rank_fixture()

test "a shared waveform is removed while an independent waveform is retained" [numbers=float64] =
    expect shared_fixture()

test "the correlation threshold selects reference directions and a zero reference removes none" [numbers=float64] =
    expect threshold_fixture()

define spatial_problem[Sensor : Nat, Internal : Nat, External : Nat](result : D.Result[SeparationProblem, Spatial[Sensor, Internal, External]]) : Int !{} =
    case result
        D.Err(EmptyAxis) =>
            return 1
        D.Err(InvalidTolerance) =>
            return 2
        D.Err(NonfiniteBasis) =>
            return 3
        D.Err(NonfiniteWindow) =>
            return 4
        _ =>
            return 0

define temporal_problem[Time : Nat](result : D.Result[SeparationProblem, Temporal[Time, 1]]) : Int !{} =
    case result
        D.Err(EmptyAxis) =>
            return 1
        D.Err(InvalidTolerance) =>
            return 2
        D.Err(NonfiniteBasis) =>
            return 3
        D.Err(NonfiniteWindow) =>
            return 4
        _ =>
            return 0

define refused_separations() : Bool !{} =
    let inside = [[1.0], [1.0], [0.0]]
    let outside = [[0.0], [1.0], [1.0]]
    let undefined <- Math.nan()
    let no_sensors <- sss[0, 1, 1](for s : Fin 0, k : Fin 1. 1.0, for s : Fin 0, k : Fin 1. 1.0, 1e-10)
    let no_internal <- sss[3, 0, 1](for s : Fin 3, k : Fin 0. 1.0, outside, 1e-10)
    let whole <- sss[3, 1, 1](inside, outside, 1.0)
    let zero <- sss[3, 1, 1](inside, outside, 0.0)
    let missing <- sss[3, 1, 1]([[1.0], [undefined], [0.0]], outside, 1e-10)
    let empty_code <- spatial_problem[0, 1, 1](no_sensors)
    let internal_code <- spatial_problem[3, 0, 1](no_internal)
    let whole_code <- spatial_problem[3, 1, 1](whole)
    let zero_code <- spatial_problem[3, 1, 1](zero)
    let missing_code <- spatial_problem[3, 1, 1](missing)
    return empty_code == 1 && internal_code == 1 && whole_code == 2 && zero_code == 2 && missing_code == 3

define refused_windows() : Bool !{} =
    let internal = [[1.0], [0.0]]
    let reference = [[0.8], [0.6]]
    let unbounded <- Math.inf()
    let no_times <- tsss[0, 1, 1](for t : Fin 0, k : Fin 1. 1.0, for t : Fin 0, k : Fin 1. 1.0, 1e-10, 0.9)
    let no_limit <- tsss[2, 1, 1](internal, reference, 1e-10, 0.0)
    let above_one <- tsss[2, 1, 1](internal, reference, 1e-10, 1.5)
    let full_energy <- tsss[2, 1, 1](internal, reference, 1.0, 0.9)
    let infinite <- tsss[2, 1, 1]([[unbounded], [0.0]], reference, 1e-10, 0.9)
    let empty_code <- temporal_problem[0](no_times)
    let limit_code <- temporal_problem[2](no_limit)
    let above_code <- temporal_problem[2](above_one)
    let energy_code <- temporal_problem[2](full_energy)
    let infinite_code <- temporal_problem[2](infinite)
    return empty_code == 1 && limit_code == 2 && above_code == 2 && energy_code == 2 && infinite_code == 4

test "the spatial fit refuses an empty axis, a cutoff outside the unit interval, and a nonfinite basis" [numbers=float64] =
    expect refused_separations()

test "the temporal fit refuses an empty window, a limit or cutoff out of range, and a nonfinite window" [numbers=float64] =
    expect refused_windows()
```


## Projections

Both separations apply a projection to the data. The spatial fit projects onto the span of one basis along the span of the other and the orthogonal complement of the two, by recovering coefficients with rows of the pseudoinverse and multiplying them by the basis. The temporal extension removes the span of the selected waveforms.

`Projector` is the signature of such an operation. It has a type `Operator`, indexed by the number of times, the number of channels, and the dimension of the span, and an operation `apply`, which maps data with a row for each time to data of the same shape.

`ObliqueProjection` and `SharedRejection` are its instances. The operator of the first is a basis with the rows of the pseudoinverse that recover its coefficients, and the operator of the second is a `Temporal`. `reconstruct` applies the first to each block of the spatial fit.

A projection is idempotent. The signature fixes types only, and so idempotence is an obligation on each instance. `projection_gap` measures how far an operator of any instance is from idempotent on given data, as $\lvert P(P(Y)) - P(Y) \rvert$ summed over entries.

```qvr
export signature Projector
    family Operator[Time : Nat, Channel : Nat, Rank : Nat] : Type
    define apply[Time : Nat, Channel : Nat, Rank : Nat](operator : Operator[Time, Channel, Rank], data : Real[Fin Time, Fin Channel]) : Real[Fin Time, Fin Channel] !{}

export module ObliqueProjection : Projector
    export family Operator[Time : Nat, Channel : Nat, Rank : Nat] : Type = {basis : Real[Fin Channel, Fin Rank], recover : Real[Fin Rank, Fin Channel]}

    export define apply[Time : Nat, Channel : Nat, Rank : Nat](operator : Operator[Time, Channel, Rank], data : Real[Fin Time, Fin Channel]) : Real[Fin Time, Fin Channel] !{} =
        return matmul(matmul(data, adjoint(operator.recover)), adjoint(operator.basis))

export module SharedRejection : Projector
    export family Operator[Time : Nat, Channel : Nat, Rank : Nat] : Type = Temporal[Time, Rank]

    export define apply[Time : Nat, Channel : Nat, Rank : Nat](operator : Operator[Time, Channel, Rank], data : Real[Fin Time, Fin Channel]) : Real[Fin Time, Fin Channel] !{} =
        reject_shared[Time, Rank, Channel](operator, data)

export define projection_gap[Time : Nat, Channel : Nat, Rank : Nat](
    module P : Projector, operator : P.Operator[Time, Channel, Rank], data : Real[Fin Time, Fin Channel],
) : Real !{} =
    let once <- P.apply[Time, Channel, Rank](operator, data)
    let twice <- P.apply[Time, Channel, Rank](operator, once)
    return sum(sum(abs(twice - once)))
```

The property below checks the law for the temporal rejection on 40 generated windows of six times, with two internal and two reference waveforms and three channels of data. It fits `tsss` with an energy cutoff of $10^{-6}$ and a limit of $0.5$, and it requires the gap to be at most $10^{-8}$ times one plus the sum of the absolute values of the data. A window that `tsss` refuses fails the property. The next section checks the laws of the spatial fit.

```qvr
define rejection_idempotent(internal : Real[Fin 6, Fin 2], reference : Real[Fin 6, Fin 2], data : Real[Fin 6, Fin 3]) : Bool !{} =
    let fit <- tsss[6, 2, 2](internal, reference, 0.000001, 0.5)
    case fit
        D.Ok(operation) =>
            let gap <- projection_gap[6, 3, 2](SharedRejection, operation, data)
            return gap <= 1e-8 * (1.0 + sum(sum(abs(data))))
        D.Err(_) =>
            return false

property "rejecting shared waveforms a second time changes nothing" [numbers=float64, cases=40, seed=71, size=3] forall (internal : Real[Fin 6, Fin 2], reference : Real[Fin 6, Fin 2], data : Real[Fin 6, Fin 3]) =
    expect rejection_idempotent(internal, reference, data)
```

## Laws of the separation

The spatial fit is a pair of oblique projections. The property below checks their laws on 40 generated cases of four sensors, with one internal and two external functions, two rows of data, and a cutoff of $10^{-8}$.

A generated basis whose three columns are dependent must be refused with `RankDeficient`, a required rank of 3, and a found rank below 3 that equals `matrix_rank` of the stacked basis at the same cutoff. That comparison repeats the computation inside `sss`. It thus confirms how the columns are stacked and what is reported, but it does not determine the rank a second time.

For every other basis the property checks five laws: (i) the internal operator is idempotent, both as a matrix and through `projection_gap` on the data; (ii) it fixes every internal response; (iii) it removes every external one; (iv) the internal field, the external field, and the residual add up to the data; and (v) separating the internal field a second time returns it unchanged. With $M$ the internal operator, $Y$ the data, and $\lVert \cdot \rVert_1$ the sum of absolute entries, each discrepancy must be at most $10^{-8}$ times $(1 + \lVert M \rVert_1)(1 + \lVert Y \rVert_1 + \lVert S_{\mathrm{in}} \rVert_1 + \lVert S_{\mathrm{out}} \rVert_1)$. The 40 cases support the laws for bases and data of these sizes in the generator's range.

```qvr
define oblique_part(spatial : Spatial[4, 1, 2]) : ObliqueProjection.Operator[2, 4, 1] !{} =
    case spatial
        Spatial(inside, _, recover, _) =>
            let operator : ObliqueProjection.Operator[2, 4, 1] = {basis = inside, recover = recover}
            return operator

define projection_laws(inside : Real[Fin 4, Fin 1], outside : Real[Fin 4, Fin 2], data : Real[Fin 2, Fin 4]) : Bool !{} =
    let fit <- sss[4, 1, 2](inside, outside, 1e-8)
    case fit
        D.Err(RankDeficient(actual, required)) =>
            let stacked = for i : Fin 4, j : Fin 3. select(j == 0, inside[i, 0], outside[i, max(0, int(j) - 1)])
            return required == 3 && actual < 3 && actual == matrix_rank(stacked, 1e-8)
        D.Err(_) =>
            return false
        D.Ok(spatial) =>
            let operation <- internal_operator[4, 1, 2](spatial)
            let split <- reconstruct[2, 4, 1, 2](spatial, data)
            let to_inside <- oblique_part(spatial)
            let generic <- projection_gap[2, 4, 1](ObliqueProjection, to_inside, data)
            let size = (1.0 + sum(sum(abs(operation)))) * (1.0 + sum(sum(abs(data))) + sum(sum(abs(inside))) + sum(sum(abs(outside))))
            let idempotent = sum(sum(abs(matmul(operation, operation) - operation)))
            let keeps = sum(sum(abs(matmul(adjoint(inside), operation) - adjoint(inside))))
            let removes = sum(sum(abs(matmul(adjoint(outside), operation))))
            case split
                Split(internal, external, residual) =>
                    let again <- reconstruct[2, 4, 1, 2](spatial, internal)
                    case again
                        Split(twice, _, _) =>
                            let parts = sum(sum(abs(internal + external + residual - data)))
                            let stable = sum(sum(abs(twice - internal)))
                            return generic <= 1e-8 * size && idempotent <= 1e-8 * size && keeps <= 1e-8 * size && removes <= 1e-8 * size && parts <= 1e-8 * size && stable <= 1e-8 * size

property "the internal operator is an idempotent projection that keeps internal and removes external responses" [numbers=float64, cases=40, seed=59, size=3] forall (inside : Real[Fin 4, Fin 1], outside : Real[Fin 4, Fin 2], data : Real[Fin 2, Fin 4]) =
    expect projection_laws(inside, outside, data)
```

## References

- Taulu, S., & Kajola, M. (2005). Presentation of electromagnetic multichannel data: The signal space separation method. *Journal of Applied Physics*, 97(12), 124905. [doi:10.1063/1.1935742](https://doi.org/10.1063/1.1935742)
- Taulu, S., & Simola, J. (2006). Spatiotemporal signal space separation method for rejecting nearby interference in MEG measurements. *Physics in Medicine and Biology*, 51(7), 1759–1768. [doi:10.1088/0031-9155/51/7/008](https://doi.org/10.1088/0031-9155/51/7/008)
