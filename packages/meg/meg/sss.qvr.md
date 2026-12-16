# Signal-space separation on sensor bases

Signal-space separation (SSS) fits internal and external components jointly.
The columns of each basis give the sensor response to one spatial component.
Let $S=[S_{\mathrm{in}}\ S_{\mathrm{out}}]$ in the sensor coordinates of the
recording. For each sample, the fitted coefficients are $S^+y$. Multiplying
each block of coefficients by its own basis reconstructs that component.
The residual is the original sample minus both fitted fields. The harmonic
construction uses distinct internal and external expansions evaluated at the
sensors. The operators here accept those responses or other supplied bases
with the same separation model. [Taulu and Kajola (2005, §§III–V and Appendix B)](https://doi.org/10.1063/1.1935742)

## Spatial fit and reconstruction

Supply both bases in the same calibrated or scaled sensor coordinates as
the data. All three spatial axes must be nonempty. The positive relative
cutoff $r$ is less than one. A singular value at or below $r$ times the
largest is discarded when determining numerical rank. If the joint basis
cannot identify all its columns at that cutoff, the fit reports the observed
and required ranks. Otherwise the two maps are the corresponding row blocks
of the joint pseudoinverse. The spatial internal reconstruction is generally
an oblique projection.

Recordings in this module have one row per time point and one column per
sensor. The same internal map can reconstruct on a second sensor basis,
provided its columns represent the same internal coefficients in the same
order and normalization. This is the virtual-sensor reconstruction in
equation (39). A sequence of changing poses requires the corresponding
source bases at those poses. [Taulu and Kajola (2005, §V)](https://doi.org/10.1063/1.1935742)

```qvr
import std.data as D

export family SeparationProblem : Type
    constructor EmptyAxis : SeparationProblem
    constructor InvalidTolerance : SeparationProblem
    constructor NonfiniteBasis : SeparationProblem
    constructor NonfiniteWindow : SeparationProblem
    constructor RankDeficient : Int * Int -> SeparationProblem

export family Spatial[Sensor : Nat, Internal : Nat, External : Nat] : Type
    constructor Spatial : Real[Fin Sensor, Fin Internal] * Real[Fin Sensor, Fin External] * Real[Fin Internal, Fin Sensor] * Real[Fin External, Fin Sensor] -> Spatial[Sensor, Internal, External]

export family Split[Time : Nat, Sensor : Nat] : Type
    constructor Split : Real[Fin Time, Fin Sensor] * Real[Fin Time, Fin Sensor] * Real[Fin Time, Fin Sensor] -> Split[Time, Sensor]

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
                let stacked = for mode : Fin nat_add(Internal, External). select(mode < internal_count, in_rows[min(mode, internal_count - 1)], out_rows[max(0, mode - internal_count)])
                let basis = adjoint(stacked)
                let required = internal_count + external_count
                let rank = matrix_rank(basis, relative_cutoff)
                if rank == required then
                    let decoder = pinv(basis, relative_cutoff)
                    let recover_inside = for i : Fin Internal. decoder[i]
                    let recover_outside = for i : Fin External. decoder[internal_count + i]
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
            let internal = matmul(matmul(data, adjoint(recover_inside)), adjoint(inside))
            let external = matmul(matmul(data, adjoint(recover_outside)), adjoint(outside))
            return Split(internal, external, data - (internal + external))

export define reconstruct_at[Time : Nat, Sensor : Nat, Internal : Nat, External : Nat, Target : Nat](
    spatial : Spatial[Sensor, Internal, External], data : Real[Fin Time, Fin Sensor],
    target_inside : Real[Fin Target, Fin Internal],
) : Real[Fin Time, Fin Target] !{} =
    case spatial
        Spatial(_, _, recover, _) =>
            return matmul(matmul(data, adjoint(recover)), adjoint(target_inside))
```

## Shared temporal modes

For one window, form orthonormal bases $Q_i$ and $Q_r$ for the temporal
column spaces of the internal reconstruction and a reference for residual
interference. The original tSSS method admits the external coefficients,
the reconstructed external field, or the part left after reconstructing
both spatial components as the reference. Each choice exposes a different
set of waveforms to the comparison. Choose the reference appropriate to
the interference you are modeling. This operation works on the supplied
window values, so a caller who wants to exclude the window mean from the
comparison can center its two inputs first.
[Taulu and Simola (2006, §3.4)](https://doi.org/10.1088/0031-9155/51/7/008)

The eigenvalues of $(Q_i^\top Q_r)^\top (Q_i^\top Q_r)$ are the squared
canonical correlations. For each correlation strictly above the limit,
take the corresponding direction in $Q_r$. With these directions in $V$,
the temporal operation is $Y - V(V^\top Y)$. Choosing the reference-side
direction fixes the convention for pairs that are nearly collinear. An
exactly shared direction belongs to both spaces. The same estimated
operation can act on any series indexed by that window, including a model
prediction. It removes each selected direction in full, including signal
of interest along that direction. Estimation uses the measured window, so this fixed linear map
is conditional on the window used to fit it.
[Taulu and Simola (2006, §3.4, eq. 12)](https://doi.org/10.1088/0031-9155/51/7/008)

The two channel Gram decompositions keep eigenvalues greater than the
specified relative energy cutoff times the largest eigenvalue of their
own block. This is a cutoff on squared singular values. Give the cutoff
explicitly in $(0,1)$ at the working precision of the Gram computations.
A zero block has rank zero. The correlation limit belongs to $(0,1]$,
and a limit of one rejects no component. The factors retain their declared
column extents and fill excluded columns with zeros. The eigensolves are
over feature axes, and applying the factor does not require a dense
time-by-time matrix. A window is a caller-selected block of time samples.
Sensor calibration, harmonic basis construction, and assembly of filters
across windows are upstream of these operations.

```qvr
export family Temporal[Time : Nat, Reference : Nat] : Type
    constructor Temporal : Real[Fin Time, Fin Reference] * Int -> Temporal[Time, Reference]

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

## Fixtures

The spatial example uses overlapping internal and external sensor responses
with an orthogonal residual. Its two coefficients are identified by their
joint fit. The temporal examples include a rank-deficient reference and a
pair with correlation $0.8$. The latter fixes the choice of reference-side
direction and tests both sides of the correlation cutoff.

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
```
