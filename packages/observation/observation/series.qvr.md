# Series noise

A series model scores residuals $r_i=y_i-\mu_i$. We first define the vector score for fully observed Gaussian residuals, then extend it to account for missing samples by propagating the conditional mean and variance.

## Gaussian scores

For a stationary first-order autoregression with innovation variance $\sigma^2$ and $|\rho|<1$, an initial residual has variance $\sigma^2/(1-\rho^2)$, and each later residual is normal with mean $\rho r_{i-1}$ and variance $\sigma^2$. `gaussian_ar1_log_scores` restarts the stationary term wherever `first` is true.

```qvr
import observation as O
import std.data as D
import std.math as Math

define normal(value : Real, mean : Real, sd : Real) : Real !{} =
    let z = (value - mean) / sd
    return -0.9189385332046727 - log(sd) - 0.5 * z * z

define positive_sd(sd : Real) : Bool !{} =
    let valid <- Math.finite(sd)
    return valid && sd > 0.0

# Vector form for observed samples. The predecessor of a segment's first
# element can name that element itself. Supply a positive innovation scale
# and a coefficient strictly within (-1, 1).
export define gaussian_ar1_log_scores[n : Nat](
    response : Real[Fin n], mean : Real[Fin n],
    predecessor : Real[Fin n], first : Bool[Fin n], innovation_sd : Real, rho : Real,
) : Real[Fin n] !{} =
    let residual = response - mean
    let initial = sqrt(1.0 - rho * rho)
    let delta = residual - rho * residual[int(predecessor)]
    let innovation = select(first, initial * residual, delta)
    let z = innovation / innovation_sd
    return -0.9189385332046727 - log(innovation_sd) - 0.5 * z * z + select(first, log(initial), 0.0)
```

At a missing sample, the predictive state $(m,V)$ becomes $(\rho m,\sigma^2+\rho^2V)$ and contributes zero to the total. At an observed residual $r_i$, the model scores $\log\mathcal{N}(r_i;m,V)$ and advances the state to $(\rho r_i,\sigma^2)$.

```qvr
export record GaussianRow {mean : Real, value : D.Option[Real]}

# Regularly sampled residuals. Start each run separately. A missing row advances
# the process and integrates over that sample, retaining the later correlation.
export define gaussian_ar1(
    rows : D.List[GaussianRow], innovation_sd : Real, rho : Real,
) : D.Result[O.Problem, Real] !{} =
    let valid <- positive_sd(innovation_sd)
    if valid && abs(rho) < 1.0 then
        let innovation = innovation_sd * innovation_sd
        let stationary = innovation / (1.0 - rho * rho)
        let valid_variance <- positive_sd(stationary)
        if valid_variance && innovation > 0.0 then
            gaussian_steps(rows, innovation, rho, 0.0, stationary, 0.0)
        else
            return D.Err(O.InvalidParameters)
    else
        return D.Err(O.InvalidParameters)

define gaussian_steps(
    rows : D.List[GaussianRow], innovation : Real, rho : Real,
    predicted_residual : Real, variance : Real, total : Real,
) : D.Result[O.Problem, Real] !{} =
    case rows
        D.Nil =>
            return D.Ok(total)
        D.Cons(row, rest) =>
            case row.value
                D.None =>
                    gaussian_steps(rest, innovation, rho, rho * predicted_residual, innovation + rho * rho * variance, total)
                D.Some(value) =>
                    let valid_value <- Math.finite(value)
                    let valid_mean <- Math.finite(row.mean)
                    if valid_value && valid_mean then
                        let residual = value - row.mean
                        let density <- normal(residual, predicted_residual, sqrt(variance))
                        gaussian_steps(rest, innovation, rho, rho * residual, innovation, total + density)
                    else
                        return D.Err(O.InvalidObservation)

export define gaussian_iid(rows : D.List[GaussianRow], sd : Real) : D.Result[O.Problem, Real] !{} =
    gaussian_ar1(rows, sd, 0.0)
```

## The series noise interface

`SeriesNoise` separates the model's parameters from the observed residuals and the segment layout. `first[i]` starts a new stationary realization and `observed[i]` determines whether sample $i$ contributes a density. Callers use `valid` before scoring, and `Iid` can ignore segment starts because the residuals are independent.

```qvr
export signature SeriesNoise
    family Parameters : Type
    define valid(p : Parameters) : Bool !{}
    define log_density[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n]) : Real !{}

export signature Innovations
    family Parameters : Type
    define valid(p : Parameters) : Bool !{}
    define score_innovations[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n], density : Real * Real -> Real !{}) : Real !{}

define gaussian_innovation(error : Real, sd : Real) : Real !{} =
    normal(error, 0.0, sd)

export module Iid
    export family Parameters : Type = Real

    export define valid(p : Parameters) : Bool !{} =
        positive_sd(p)

    export define log_density[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n]) : Real !{} =
        let present = select(observed, residual, 0.0)
        let z = present / p
        return sum(select(observed, -0.9189385332046727 - log(p) - 0.5 * z * z, 0.0))

    export define score_innovations[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n], density : Real * Real -> Real !{}) : Real !{} =
        let present = select(observed, residual, 0.0)
        let values <- traverse(present, r -> density(r, p))
        return sum(select(observed, values, 0.0))

record Ar1State {position : Int, mean : Real, variance : Real, score : Real}

define ar1_step(state : Ar1State, residual : Real, observed : Bool, first : Bool, innovation : Real, rho : Real, stationary : Real, density : Real * Real -> Real !{}) : Ar1State !{} =
    let mean = select(first, 0.0, state.mean)
    let variance = select(first, stationary, state.variance)
    if observed then
        let term <- density(residual - mean, sqrt(variance))
        return {position = state.position + 1, mean = rho * residual, variance = innovation, score = state.score + term}
    else
        return {position = state.position + 1, mean = rho * mean, variance = innovation + rho * rho * variance, score = state.score}

export module Ar1
    export family Parameters : Type = {innovation_sd : Real, rho : Real}

    export define valid(p : Parameters) : Bool !{} =
        let scale_ok <- positive_sd(p.innovation_sd)
        let variance = p.innovation_sd * p.innovation_sd
        if scale_ok && variance > 0.0 && abs(p.rho) < 1.0 then
            positive_sd(variance / (1.0 - p.rho * p.rho))
        else
            return false

    export define log_density[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n]) : Real !{} =
        score_innovations[n](p, residual, observed, first, gaussian_innovation)

    export define score_innovations[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n], density : Real * Real -> Real !{}) : Real !{} =
        let innovation = p.innovation_sd * p.innovation_sd
        let stationary = innovation / (1.0 - p.rho * p.rho)
        let initial : Ar1State = {position = 0, mean = 0.0, variance = stationary, score = 0.0}
        let final <- fold(residual, initial, s -> r -> ar1_step(s, r, observed[s.position], first[s.position], innovation, p.rho, stationary, density))
        return final.score
```

## Higher-order and moving-average noise

An autoregression of order $p$ carries the latest $p$ residuals as a state. Its companion transition $A$ has the autoregression coefficients in its first row and shifts the remaining coordinates by one position. The stationary state covariance $P$ solves $P=APA^\mathsf{T}+Q$, with $Q_{11}=\sigma^2$ and other entries zero. The scorer starts each segment at this covariance, observes the first state coordinate when a residual is present, and advances the full state even when a residual is absent.

For ARMA(1,1), the two state coordinates are the latest residual and innovation. The AR and MA coefficients occupy the first row of the transition, and the same new innovation enters both coordinates. This gives stationary residual variance $\sigma^2(1+2\phi\theta+\theta^2)/(1-\phi^2)$ and covariance $\sigma^2$ between the residual and the latest innovation.

```qvr
family Filter : Type
    constructor Predict : Real * Real * (Real * Bool -> Filter !{}) -> Filter

record FilterRun {position : Int, next : Filter, score : Real}

define predict[p : Nat](transition : Real[Fin p, Fin p], noise : Real[Fin p, Fin p], mean : Real[Fin p], covariance : Real[Fin p, Fin p]) : Filter !{} =
    return Predict(mean[0], covariance[0, 0], advance)
where
    define advance(value : Real, keep : Bool) : Filter !{} =
        if keep then
            let variance = covariance[0, 0]
            let column = for i : Fin p. covariance[i, 0]
            let posterior = mean + ((value - mean[0]) / variance) * column
            let uncertainty = for i : Fin p. for j : Fin p. covariance[i, j] - column[i] * column[j] / variance
            propagate[p](transition, noise, posterior, uncertainty)
        else
            propagate[p](transition, noise, mean, covariance)

define propagate[p : Nat](transition : Real[Fin p, Fin p], noise : Real[Fin p, Fin p], mean : Real[Fin p], covariance : Real[Fin p, Fin p]) : Filter !{} =
    let location = matmul(transition, mean)
    let dispersed = matmul(matmul(transition, covariance), adjoint(transition)) + noise
    predict[p](transition, noise, location, dispersed)

define filter_step(state : FilterRun, initial : Filter, residual : Real, observed : Bool, first : Bool, density : Real * Real -> Real !{}) : FilterRun !{} =
    if first then
        filter_observe(state, initial, residual, observed, density)
    else
        filter_observe(state, state.next, residual, observed, density)

define filter_observe(state : FilterRun, prediction : Filter, residual : Real, observed : Bool, density : Real * Real -> Real !{}) : FilterRun !{} =
    case prediction
        Predict(mean, variance, advance) =>
            if observed then
                let term <- density(residual - mean, sqrt(variance))
                let updated <- advance(residual, true)
                return {position = state.position + 1, next = updated, score = state.score + term}
            else
                let updated <- advance(0.0, false)
                return {position = state.position + 1, next = updated, score = state.score}

define filter_score[n : Nat](initial : Filter, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n], density : Real * Real -> Real !{}) : Real !{} =
    let start : FilterRun = {position = 0, next = initial, score = 0.0}
    let final <- fold(residual, start, state -> value -> filter_step(state, initial, value, observed[state.position], first[state.position], density))
    return final.score

define stable_ar[p : Nat](coefficients : Real[Fin p], order : Int) : Bool !{} =
    if order == 0 then
        return true
    else
        let reflection = coefficients[order - 1]
        if abs(reflection) < 1.0 then
            let indices = for j : Fin p. j
            let smaller <- traverse(indices, j -> lower_coefficient(coefficients, j, order, reflection))
            stable_ar[p](smaller, order - 1)
        else
            return false

define lower_coefficient[p : Nat](coefficients : Real[Fin p], j : Int, order : Int, reflection : Real) : Real !{} =
    if j < order - 1 then
        return (coefficients[j] + reflection * coefficients[order - 2 - j]) / (1.0 - reflection * reflection)
    else
        return 0.0

define ar_filter[p : Nat](coefficients : Real[Fin p], scale : Real) : Filter !{} =
    let order = length(coefficients)
    let transition = for i : Fin p. for j : Fin p. select(i == 0, coefficients[j], select(i == j + 1, 1.0, 0.0))
    let variance = scale * scale
    let noise = for i : Fin p. for j : Fin p. select(i == 0 && j == 0, variance, 0.0)
    let operator = for u : Fin nat_mul(p, p). for v : Fin nat_mul(p, p). select(u == v, 1.0, 0.0) - transition[int(floor(real(u) / real(order))), int(floor(real(v) / real(order)))] * transition[u % order, v % order]
    let rhs = for i : Fin nat_mul(p, p). select(i == 0, variance, 0.0)
    let solved = solve(operator, rhs)
    let covariance = for i : Fin p. for j : Fin p. 0.5 * (solved[i * order + j] + solved[j * order + i])
    let mean = for i : Fin p. 0.0
    predict[p](transition, noise, mean, covariance)

export module Ar
    export family Parameters : Type = D.Option[Filter]

    export define parameters[p : Nat](innovation_sd : Real, coefficients : Real[Fin p]) : Parameters !{} =
        let order = length(coefficients)
        let scale_ok <- positive_sd(innovation_sd)
        let stationary <- stable_ar[p](coefficients, order)
        if scale_ok && innovation_sd * innovation_sd > 0.0 && stationary && order > 0 then
            let filter <- ar_filter[p](coefficients, innovation_sd)
            return D.Some(filter)
        else
            return D.None

    export define valid(p : Parameters) : Bool !{} =
        case p
            D.None =>
                return false
            D.Some(_) =>
                return true

    export define log_density[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n]) : Real !{} =
        score_innovations[n](p, residual, observed, first, gaussian_innovation)

    export define score_innovations[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n], density : Real * Real -> Real !{}) : Real !{} =
        case p
            D.Some(filter) =>
                filter_score[n](filter, residual, observed, first, density)
            D.None =>
                let infinity <- Math.inf()
                return -infinity

export module Arma11
    export family Parameters : Type = {innovation_sd : Real, ar : Real, ma : Real}

    export define valid(p : Parameters) : Bool !{} =
        let scale_ok <- positive_sd(p.innovation_sd)
        let ma_ok <- Math.finite(p.ma)
        let variance = p.innovation_sd * p.innovation_sd
        if scale_ok && variance > 0.0 && abs(p.ar) < 1.0 && ma_ok then
            positive_sd(variance * (1.0 + 2.0 * p.ar * p.ma + p.ma * p.ma) / (1.0 - p.ar * p.ar))
        else
            return false

    export define log_density[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n]) : Real !{} =
        score_innovations[n](p, residual, observed, first, gaussian_innovation)

    export define score_innovations[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n], density : Real * Real -> Real !{}) : Real !{} =
        let variance = p.innovation_sd * p.innovation_sd
        let marginal = variance * (1.0 + 2.0 * p.ar * p.ma + p.ma * p.ma) / (1.0 - p.ar * p.ar)
        let transition = [[p.ar, p.ma], [0.0, 0.0]]
        let covariance = [[marginal, variance], [variance, variance]]
        let noise = [[variance, variance], [variance, variance]]
        let initial <- predict[2](transition, noise, [0.0, 0.0], covariance)
        filter_score[n](initial, residual, observed, first, density)
```

## Student innovations

`Student(E)` uses the prediction errors and scales of its base model `E` and scores the standardized errors with independent Student densities. This defines the Student score for each given observation mask through the base model's triangular innovation transform. A sufficiently large degrees-of-freedom parameter approaches the base Gaussian score.

```qvr
define student_constant(df : Real) : Real !{} =
    if df > 100000.0 then
        return -0.9189385332046727 - 0.25 / df
    else
        return lgamma((df + 1.0) / 2.0) - lgamma(df / 2.0) - 0.5 * log(3.141592653589793 * df)

export module Student(E : Innovations)
    export family Parameters : Type = {base : E.Parameters, df : Real}

    export define valid(p : Parameters) : Bool !{} =
        let base_ok <- E.valid(p.base)
        let df_ok <- positive_sd(p.df)
        return base_ok && df_ok

    export define log_density[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n]) : Real !{} =
        E.score_innovations[n](p.base, residual, observed, first, student_score)
    where
        define student_score(error : Real, sd : Real) : Real !{} =
            let constant <- student_constant(p.df)
            let z = error / sd
            return constant - log(sd) - 0.5 * (p.df + 1.0) * log1p(z * z / p.df)
```

## Tests

For $\rho=1/2$ and $\sigma=1$, residuals $2$ and $1/2$ separated by a missing row have conditional means $0$ and $1/2$, and variances $4/3$ and $5/4$. The score is the sum of the two corresponding log densities.

```qvr
define ar_mask() : Bool !{} =
    let first : GaussianRow = {mean = 0.0, value = D.Some(2.0)}
    let missing : GaussianRow = {mean = 0.0, value = D.None}
    let last : GaussianRow = {mean = 0.0, value = D.Some(0.5)}
    let values = D.Cons(first, D.Cons(missing, D.Cons(last, D.Nil)))
    let result <- gaussian_ar1(values, 1.0, 0.5)
    let a <- normal(2.0, 0.0, sqrt(4.0 / 3.0))
    let b <- normal(0.5, 0.5, sqrt(1.25))
    case result
        D.Ok(value) =>
            return abs(value - a - b) < 1e-12
        D.Err(_) =>
            return false

define vector_ar_example() : Bool !{} =
    let values <- gaussian_ar1_log_scores[3]([0.0, 1.0, 1.0], [0.0, 0.0, 0.0], [0.0, 0.0, 2.0], [true, false, true], 1.0, 0.5)
    return abs(values[0] + 1.062779569430563) < 1e-12 && abs(values[1] + 1.4189385332046727) < 1e-12 && abs(values[2] + 1.437779569430563) < 1e-12

test "vector AR scores reset their stationary term at each segment" [numbers=float64] =
    expect vector_ar_example()

test "a missing sample is marginalized during AR propagation" [numbers=float64] =
    expect ar_mask()


define independent_rows() : Bool !{} =
    let first : GaussianRow = {mean = 0.0, value = D.Some(1.0)}
    let missing : GaussianRow = {mean = 5.0, value = D.None}
    let last : GaussianRow = {mean = 1.0, value = D.Some(1.0)}
    let result <- gaussian_iid(D.Cons(first, D.Cons(missing, D.Cons(last, D.Nil))), 2.0)
    case result
        D.Ok(value) =>
            return abs(value + 3.349171427529236) < 1e-12
        D.Err(_) =>
            return false

test "independent residuals sum their normal scores and skip a missing sample" [numbers=float64] =
    expect independent_rows()

define score[n : Nat](module E : SeriesNoise, p : E.Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n]) : Real !{} =
    E.log_density[n](p, residual, observed, first)

define noise_instances() : Bool !{} =
    let iid <- score[3](Iid, 2.0, [1.0, 5.0, 0.0], [true, false, true], [true, false, false])
    let p : Ar1.Parameters = {innovation_sd = 1.0, rho = 0.5}
    let ar <- score[3](Ar1, p, [0.0, 1.0, 1.0], [true, true, true], [true, false, true])
    let masked <- score[3](Ar1, p, [2.0, 5.0, 0.5], [true, false, true], [true, false, false])
    let before <- normal(2.0, 0.0, sqrt(4.0 / 3.0))
    let after <- normal(0.5, 0.5, sqrt(1.25))
    return abs(iid + 3.349171427529236) < 1e-12 && abs(ar + 3.919497672065799) < 1e-12 && abs(masked - before - after) < 1e-12

test "the series noise interface preserves stationary starts and missing samples" [numbers=float64] =
    expect noise_instances()

module StudentAr1 = Student(Ar1)

define other_noise_instances() : Bool !{} =
    let residual = [2.0, 6.0, 0.5, -0.5]
    let observed = [true, false, true, true]
    let first = [true, false, false, true]
    let ar1 : Ar1.Parameters = {innovation_sd = 1.0, rho = 0.5}
    let ar <- Ar.parameters[1](1.0, [0.5])
    let arma : Arma11.Parameters = {innovation_sd = 1.0, ar = 0.5, ma = 0.0}
    let student : StudentAr1.Parameters = {base = ar1, df = 100000000.0}
    let expected <- score[4](Ar1, ar1, residual, observed, first)
    let higher <- score[4](Ar, ar, residual, observed, first)
    let moving <- score[4](Arma11, arma, residual, observed, first)
    let robust <- score[4](StudentAr1, student, residual, observed, first)
    return abs(higher - expected) < 1e-12 && abs(moving - expected) < 1e-12 && abs(robust - expected) < 1e-6

test "the companion filter reduces to AR one and the large-df Student score converges" [numbers=float64] =
    expect other_noise_instances()

define stationary_examples() : Bool !{} =
    let ar <- Ar.parameters[2](1.0, [0.5, 0.2])
    let ar_score <- score[3](Ar, ar, [1.0, -0.25, 0.7], [true, true, true], [true, false, false])
    let ar_variance = 1.0 / 0.585
    let ar_start <- normal(1.0, 0.0, sqrt(ar_variance))
    let ar_next <- normal(-0.25, 0.625, sqrt(ar_variance * (1.0 - 0.625 * 0.625)))
    let ar_last <- normal(0.7, 0.075, 1.0)
    let arma : Arma11.Parameters = {innovation_sd = 1.0, ar = 0.5, ma = 0.25}
    let arma_score <- score[2](Arma11, arma, [2.0, -0.5], [true, true], [true, false])
    let arma_start <- normal(2.0, 0.0, sqrt(1.75))
    let arma_next <- normal(-0.5, 2.0 * 1.125 / 1.75, sqrt(1.75 - 1.125 * 1.125 / 1.75))
    return abs(ar_score - ar_start - ar_next - ar_last) < 1e-12 && abs(arma_score - arma_start - arma_next) < 1e-12

test "AR two and ARMA one-one start from their stationary autocovariances" [numbers=float64] =
    expect stationary_examples()
```
