# When two designs predict the same means

Let $X$ and $Y$ be two sets of predictors after convolution, projection,
and sampling, and let $C$ contain the controls shared by both. If every
coefficient is free, the models can predict the same means exactly when

$$
\mathrm{col}([C\ X])=\mathrm{col}([C\ Y]).
$$

The span of the combined design contains each of these spaces, so it
suffices to check that each has the same dimension as their sum. The
function takes designs on the same observation rows. It reports numerical
ranks at a common absolute singular-value cutoff. The two mean families
also give the same observation laws when they use the same additive noise
law. For a Gaussian model this requires the same covariance on those rows.

For a matrix $D$, the nonzero eigenvalues of $D D^\top$ are the squares of
the singular values of $D$. The row Gram matrices let us add the three
designs without requiring them to have the same number of columns. When
small singular values matter, squaring their scale in the Gram matrix may
obscure the distinction. The tolerance must reflect the precision of
the observation designs.

```qvr
import std.data as D
import std.math as Math

export family Problem : Type deriving (Eq)
    constructor InvalidTolerance : Problem

export record Comparison {left_rank : Int, right_rank : Int, joint_rank : Int, equivalent : Bool}

define gram_rank[n : Nat](gram : Real[Fin n, Fin n], threshold : Real) : Int !{} =
    let spectrum = eigvalsh(gram)
    return sum(select(spectrum > threshold, 1, 0))

export define linear_means[n : Nat, c : Nat, a : Nat, b : Nat](controls : Real[Fin n, Fin c], left : Real[Fin n, Fin a], right : Real[Fin n, Fin b], tolerance : Real) : D.Result[Problem, Comparison] !{} =
    let cutoff = tolerance * tolerance
    let valid <- Math.finite(cutoff)
    if not valid || tolerance <= 0.0 || cutoff == 0.0 then
        return D.Err(InvalidTolerance)
    else
        let shared = matmul(controls, transpose(controls))
        let first = matmul(left, transpose(left))
        let second = matmul(right, transpose(right))
        let x <- gram_rank[n](shared + first, cutoff)
        let y <- gram_rank[n](shared + second, cutoff)
        let joint <- gram_rank[n](shared + first + second, cutoff)
        return D.Ok({left_rank = x, right_rank = y, joint_rank = joint, equivalent = x == joint && y == joint})

define compares() : Bool !{} =
    let controls = [[1.0], [1.0], [1.0]]
    let first = [[1.0], [0.0], [0.0]]
    let changed_basis = [[3.0], [1.0], [1.0]]
    let different = [[0.0], [1.0], [0.0]]
    let equal <- linear_means[3, 1, 1, 1](controls, first, changed_basis, 1e-6)
    let unequal <- linear_means[3, 1, 1, 1](controls, first, different, 1e-6)
    case (equal, unequal)
        (D.Ok(same), D.Ok(other)) =>
            return same.equivalent && same.joint_rank == 2 && not other.equivalent && other.joint_rank == 3
        _ =>
            return false

test "reparameterizing a link preserves its fitted means under shared controls" [numbers=float64] =
    expect compares()
```
