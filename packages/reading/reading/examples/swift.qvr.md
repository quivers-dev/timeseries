# Word activation and saccades in SWIFT

A timed SWIFT history records the activation field when a labile program
becomes non-labile. It also records the launch position and the times at
which the process changes state. This example combines the processing rates,
the location density given the field at selection, and the complete-data
density of a jump between successive latent states. Integrating a scanpath
likelihood requires a law over the unobserved histories. Seelig et al.
combine a pseudo-marginal spatial calculation with a density approximation
for fixation durations. [Seelig et al. (2020, §§2–3)](https://doi.org/10.1016/j.jmp.2019.102313)

## Parallel processing and the saccade timer

The character processing field has an inverted-parabolic profile within
its left and right extents. The integral over the two halves is one. The
word rate sums the processing at its character positions and divides by
the word length raised to the length exponent. Use a mask for unused slots
in a padded character table and give each word at least one character.

Foveal inhibition divides the jump rate of the saccade timer by
$1+h a/\alpha$, with $a$ the current foveal activation. With the other
state variables fixed, the next event is a race of exponential clocks. If
their current rates are $r_j$, the joint log density of event $j$ after
elapsed time $u$ is $\log r_j-u\sum_k r_k$. Inactive clocks have rate zero.
The same conditional factor applies at each step of a complete path when
the rates stay fixed between jumps.

The example reads its processing field from `reading.activation` and its
landing density from `reading.targeting`. `reading.jumps` scores the jump
history at the rates specified for each step.

```qvr
import chronometry.races as R
import reading.activation as A
import reading.jumps as J
import reading.targeting as T
import std.data as D
```

## Target selection and landing

At target selection, word $i$ has weight $a_i^\gamma$. The field is
nonnegative. If no word is active, use a uniform distribution on the
offered targets. The uniform distribution also gives the boundary rule at
$\gamma=0$. A target has a Gaussian landing density with its mean and
standard deviation depending on the distance from launch to the word
center. The calibration vectors allow different range-error parameters
for different kinds of saccade. The observed location density sums over
the unobserved target, with the weights fixed at the time of selection.

With activations $(1,2,0)$ and exponent one, the target masses are
$(1/3,2/3,0)$. A fixation halfway between two equal unit-scale landing
means has the same density under either intended target.

The same positive-rate race also gives this jump density through `chronometry.races.score`.

```qvr
define swift_fixture() : Bool !{} =
    let log_targets <- T.target_log_weights[3]([1.0, 2.0, 0.0], 1.0)
    let landing <- T.landing_log_density[2]([1.0, 2.0], 1.0, [0.0, 2.0], 0.0, 1.0, [0.0, 0.0], [0.0, 0.0], [1.0, 1.0], [0.0, 0.0])
    let jump <- J.jump_score[3]([2.0, 3.0, 0.0], 0.7, 1)
    let stopped <- J.jump_score[3]([2.0, 3.0, 0.0], 0.7, 2)
    let laws : D.List[Sampleable[Real]] = D.Cons(Exponential(rate=2.0), D.Cons(Exponential(rate=3.0), D.Nil))
    let race <- R.score(laws, R.Finish(1, 0.7))
    case race
        D.Ok(score) =>
            return sum(abs(exp(log_targets) - [1.0 / 3.0, 2.0 / 3.0, 0.0])) < 1e-12 && abs(landing + 1.4189385332046727) < 1e-12 && abs(jump - log(3.0) + 3.5) < 1e-12 && exp(stopped) == 0.0 && abs(score - jump) < 1e-12
        D.Err(_) =>
            return false

test "a conditional field gives normalized targets and the complete-path jump score" [numbers=float64] =
    expect swift_fixture()

test "a letter outside the processing field contributes no rate" [numbers=float64] =
    expect A.character_rate(-3.0, 2.0, 4.0) == 0.0 within 1e-15

test "the processing field has its declared foveal rate" [numbers=float64] =
    expect A.character_rate(0.0, 2.0, 4.0) == 0.25 within 1e-12

define padded_word_fixture() : Bool !{} =
    let positions = [[0.0, 1.0, 3.0], [-2.0, -1.0, 0.0]]
    let present = [[true, true, false], [true, true, true]]
    let rates <- A.word_rates[2, 3](positions, present, 0.0, 2.0, 4.0, 1.0)
    return sum(abs(rates - [0.2421875, 0.14583333333333334])) < 1e-12

test "padding does not enter the word-length correction" [numbers=float64] =
    expect padded_word_fixture()

test "foveal inhibition slows the timer rate" [numbers=float64] =
    expect A.timer_rate(15, 250.0, 50.0, 50.0, 0.5) == 0.04 within 1e-12
```

## Generating and scoring a jump path

The total rate sets the exponential holding time. Conditional on a jump,
the event probabilities are the individual rates divided by that total.
`next_jump` returns an empty result if every clock is inactive. A path
score multiplies the holding-time and choice densities across the declared
history and includes the probability of waiting for its terminal interval
without a jump. A caller can use the returned mark to update its clock or
activation state before presenting the next set of rates. Terminal rates
describe the state immediately after the last recorded jump.

Consider a first jump after 0.5 units at rate 2 in a race with total
rate 5, then a second jump after 0.25 units at rate 4 in a race with
total rate 4. Waiting for 2 units at a final total rate of 1 adds
$-2$. The path's log density is $\log 8-5.5$.

```qvr
define path_fixture() : Real !{} =
    let first : J.PathStep[2] = {rates = [2.0, 3.0], jump = {elapsed = 0.5, event = 0}}
    let second : J.PathStep[2] = {rates = [0.0, 4.0], jump = {elapsed = 0.25, event = 1}}
    J.path_score[2](D.Cons(first, D.Cons(second, D.Nil)), [1.0, 0.0], 2.0)

test "a complete jump path includes the terminal survival factor" [numbers=float64] =
    expect path_fixture() == -3.4205584583201643 within 1e-14
```
