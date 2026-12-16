# Regression on recorded volumes

A regression specifies a mean at each recorded volume. For a design
$X_{ti}$ and coefficients $\beta_i$, this mean is
$\mu_t=\sum_i X_{ti}\beta_i$. A design with a separate response-basis
axis $X_{tij}$ can constrain the coefficient matrix to
$\beta_i a_j$, where $a_j$ is shared across conditions. This model
requires a scale constraint on one factor to identify the other.

For multiple echoes, a shared signal $s_t$ and echo-specific gain and
offset give $\mu_{te}=g_e s_t+b_e$. A model with residual correlations
across echoes also needs a joint residual law.

```qvr
import observation as O
import observation.series as S
import std.data as D
import std.math as Math

export define linear[n : Nat, k : Nat](
    design : Real[Fin n, Fin k], coefficients : Real[Fin k],
) : Real[Fin n] !{} =
    return matmul(design, coefficients)

export define separable[n : Nat, k : Nat, b : Nat](
    design : Real[Fin n, Fin k, Fin b], coefficients : Real[Fin k], basis : Real[Fin b],
) : Real[Fin n] !{} =
    let effects = matmul(design, basis)
    linear[n, k](effects, coefficients)

export define echoes[n : Nat, e : Nat](
    signal : Real[Fin n], gain : Real[Fin e], offset : Real[Fin e],
) : Real[Fin n, Fin e] !{} =
    return for t : Fin n, j : Fin e. gain[j] * signal[t] + offset[j]
```

## Conditional scoring

The observation mask determines which residuals enter the density.
The segment mask determines where the law restarts. For disjoint sets
of conditioning volumes $C$ and scored volumes $H$, the mean score
is

$$
\frac{\log p(y_{C\cup H}\mid\mu)-\log p(y_C\mid\mu)}{|H|}.
$$

This conditions on residuals at $C$ using the same mean and noise
parameters in both terms. With an empty $C$, it gives a marginal
held-out score. In a prospective experiment, set $C$ to the volumes
available when the predictions are made.

```qvr
export module Series(Noise : S.SeriesNoise)
    export define log_density[n : Nat](
        p : Noise.Parameters, response : Real[Fin n], mean : Real[Fin n],
        observed : Bool[Fin n], first : Bool[Fin n],
    ) : D.Result[O.Problem, Real] !{} =
        let valid <- Noise.valid(p)
        if valid then
            evaluate[n](p, response - mean, observed, first)
        else
            return D.Err(O.InvalidParameters)

    export define held_out_score[n : Nat](
        p : Noise.Parameters, response : Real[Fin n], mean : Real[Fin n],
        conditioning : Bool[Fin n], held_out : Bool[Fin n], first : Bool[Fin n],
    ) : D.Result[O.Problem, Real] !{} =
        let count = sum(select(held_out, 1.0, 0.0))
        let overlap = sum over i : Fin n. select(conditioning[i] && held_out[i], 1.0, 0.0)
        let valid <- Noise.valid(p)
        if not valid then
            return D.Err(O.InvalidParameters)
        else
            if count == 0.0 || overlap > 0.0 then
                return D.Err(O.InvalidObservation)
            else
                let residual = response - mean
                let together = for i : Fin n. conditioning[i] || held_out[i]
                let joint <- evaluate[n](p, residual, together, first)
                let given <- evaluate[n](p, residual, conditioning, first)
                case (joint, given)
                    (D.Ok(a), D.Ok(b)) =>
                        let score = (a - b) / count
                        if score == score then
                            return D.Ok(score)
                        else
                            return D.Err(O.InvalidObservation)
                    _ =>
                        return D.Err(O.InvalidObservation)

    define evaluate[n : Nat](
        p : Noise.Parameters, residual : Real[Fin n],
        observed : Bool[Fin n], first : Bool[Fin n],
    ) : D.Result[O.Problem, Real] !{} =
        let present = select(observed, residual, 0.0)
        let bound <- Math.inf()
        let invalid = sum over i : Fin n. select(abs(present[i]) < bound, 0.0, 1.0)
        if invalid == 0.0 then
            let score <- Noise.log_density[n](p, present, observed, first)
            return D.Ok(score)
        else
            return D.Err(O.InvalidObservation)
```

## Tests

A one-column response basis gives the linear predictor when its
coefficient is one. The two echoes scale that predictor independently.
With an AR(1) coefficient of one half, the third residual conditional on
the first has mean one quarter of the first residual and variance
$1+(1/2)^2=1.25$ when the middle volume is missing and the innovation
variance is one.

```qvr
module Independent = Series(S.Iid)
module Correlated = Series(S.Ar1)

define mean_example() : Bool !{} =
    let design : Real[Fin 2, Fin 2] = [[1.0, 0.0], [0.0, 1.0]]
    let separated : Real[Fin 2, Fin 2, Fin 1] = [[[1.0], [0.0]], [[0.0], [1.0]]]
    let fitted <- linear[2, 2](design, [2.0, 3.0])
    let constrained <- separable[2, 2, 1](separated, [2.0, 3.0], [1.0])
    let recorded <- echoes[2, 2](fitted, [1.0, 2.0], [0.0, 1.0])
    let second : Real[Fin 2] = [recorded[0, 1], recorded[1, 1]]
    return sum(abs(fitted - constrained)) < 1e-12 && sum(abs(second - [5.0, 7.0])) < 1e-12

define conditional_example() : Bool !{} =
    let p : S.Ar1.Parameters = {innovation_sd = 1.0, rho = 0.5}
    let y : Real[Fin 3] = [2.0, 0.0, 1.0]
    let mean : Real[Fin 3] = [0.0, 0.0, 0.0]
    let first : Bool[Fin 3] = [true, false, false]
    let training : Bool[Fin 3] = [true, false, false]
    let test_set : Bool[Fin 3] = [false, false, true]
    let conditional <- Correlated.held_out_score[3](p, y, mean, training, test_set, first)
    let independent <- Independent.held_out_score[3](1.0, y, mean, training, test_set, first)
    let overlap <- Correlated.held_out_score[3](p, y, mean, training, training, first)
    let expected = -0.9189385332046727 - 0.5 * (log(1.25) + 0.25 / 1.25)
    case (conditional, independent, overlap)
        (D.Ok(a), D.Ok(b), D.Err(O.InvalidObservation)) =>
            return abs(a - expected) < 1e-12 && abs(b + 1.4189385332046727) < 1e-12
        _ =>
            return false

test "a normalized response basis gives the linear mean and maps it to echoes" [numbers=float64] =
    expect mean_example()

test "the conditional volume score accounts for an unrecorded intermediate volume" [numbers=float64] =
    expect conditional_example()
```
