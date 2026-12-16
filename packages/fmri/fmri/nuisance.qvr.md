# Nuisance regressors

For $n$ equally spaced measurements, the nonconstant cosine column $j$
is $\sqrt{2/n}\cos(\pi(t+1/2)j/n)$ for $j=1,\ldots,k$. With a run of
length $nT_R$ and a cutoff period $T_c$, the frequency rule includes
$\lfloor 2nT_R/T_c\rfloor$ nonconstant columns, up to $n-1$.

```qvr
import std.data as D
import std.math as Math

export define cosine_count[n : Nat](repetition : Real, cutoff : Real) : D.Option[Int] !{} =
    let tr_ok <- Math.finite(repetition)
    let cutoff_ok <- Math.finite(cutoff)
    let indices = for i : Fin n. i
    let samples = length(indices)
    if samples > 0 && tr_ok && cutoff_ok && repetition > 0.0 && cutoff > 0.0 then
        return D.Some(int(min(real(samples - 1), 2.0 * real(samples) * repetition / cutoff)))
    else
        return D.None

export define cosine[n : Nat, k : Nat]() : D.Option[Real[Fin n, Fin k]] !{} =
    let times = for t : Fin n. t
    let basis = for j : Fin k. j
    let samples = length(times)
    if samples > 0 && length(basis) < samples then
        let pi <- Math.pi()
        let scale = sqrt(2.0 / real(samples))
        let columns = for t : Fin n, j : Fin k. scale * cos(pi * (real(t) + 0.5) * (real(j) + 1.0) / real(samples))
        return D.Some(columns)
    else
        return D.None
```

## Motion and marked volumes

The motion expansion starts from six measured columns. The next six
are first differences, using zero for the first volume, and the last
twelve square the measured and differenced columns. Each marked volume
also defines a nuisance column equal to one on that volume.

```qvr
export define motion_twelve[n : Nat](motion : Real[Fin n, Fin 6]) : Real[Fin n, Fin 12] !{} =
    let differences = for t : Fin n, j : Fin 6. motion[t, j] - motion[max(0, t - 1), j]
    return concat(motion, differences)

export define motion_twenty_four[n : Nat](motion : Real[Fin n, Fin 6]) : Real[Fin n, Fin 24] !{} =
    let twelve <- motion_twelve[n](motion)
    return concat(twelve, twelve * twelve)

export define spikes[n : Nat, k : Nat](frames : Int[Fin k]) : D.Option[Real[Fin n, Fin k]] !{} =
    let times = for t : Fin n. t
    let valid = sum over j : Fin k. real(frames[j] >= 0 && frames[j] < length(times))
    if valid == real(length(frames)) then
        let columns = for t : Fin n, j : Fin k. real(t == frames[j])
        return D.Some(columns)
    else
        return D.None
```

## Cardiac phase

Between successive R peaks $a$ and $b$, phase at time $t$ is
$2\pi(t-a)/(b-a)$. Each peak is the start of the following cycle.

```qvr
export define cardiac_phase(time : Real, last_peak : Real, next_peak : Real) : D.Option[Real] !{} =
    let last <- Math.finite(last_peak)
    let next <- Math.finite(next_peak)
    if last && next && time >= last_peak && time < next_peak then
        let pi <- Math.pi()
        return D.Some(2.0 * pi * (time - last_peak) / (next_peak - last_peak))
    else
        return D.None
```

## Tests

A run of 362 observations two seconds apart with a 128-second cutoff
gives eleven nonconstant columns. Their Gram matrix is the identity,
and each column is orthogonal to the constant.

```qvr
define nuisance_example() : Bool !{} =
    let count <- cosine_count[362](2.0, 128.0)
    let columns <- cosine[362, 11]()
    let phase <- cardiac_phase(0.5, 0.0, 1.0)
    let pi <- Math.pi()
    case (count, columns, phase)
        (D.Some(k), D.Some(x), D.Some(midpoint)) =>
            let gram = matmul(transpose(x), x)
            let expected = for i : Fin 11, j : Fin 11. real(i == j)
            let means = sum(x, axis=0)
            return k == 11 && max(max(abs(gram - expected))) < 1e-12 && max(abs(means)) < 1e-12 && abs(midpoint - pi) < 1e-12
        _ =>
            return false

define motion_example() : Bool !{} =
    let constant = for t : Fin 3, j : Fin 6. real(j) + 1.0
    let columns <- motion_twenty_four[3](constant)
    return columns[0, 6] == 0.0 && columns[2, 11] == 0.0 && columns[1, 23] == 0.0 && columns[2, 12] == 1.0

test "the high-pass cosines are orthogonal to one another and to the constant" [numbers=float64] =
    expect nuisance_example()

test "a constant motion estimate gives zero differences" [numbers=float64] =
    expect motion_example()
```
