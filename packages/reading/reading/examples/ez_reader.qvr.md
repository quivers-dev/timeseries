---
title: "The E-Z Reader model"
description: "Simulates scanpaths under E-Z Reader, with integration failures and regressions, and checks stage timing and word skipping using fixed draws."
---

E-Z Reader holds that readers attend to one word at a time, and that moving the eyes and moving attention are separate processes triggered by different stages of recognizing a word. This example simulates version 10 of the model, which adds an account of how difficulty in integrating a word with the sentence leads to regressions ([Reichle et al., 2009](https://doi.org/10.3758/PBR.16.1.1)).

## The stages

Recognition of a word proceeds through a familiarity check ($L_1$) and lexical access ($L_2$).

1. When $L_1$ is complete, the reader begins to program a saccade to the next word. The program has a labile stage ($M_1$), in which a new program can replace it, and a nonlabile stage ($M_2$), in which the saccade can no longer be cancelled.
2. When $L_2$ is complete, the word begins to be integrated with the sentence ($I$), and attention shifts to the next word ($A$), where $L_1$ then begins.

Because attention can reach the next word before the eyes do, a word may be recognized while the eyes are still on the one before it. If this happens during $M_1$, a program to fixate the following word replaces the current one, and the word is skipped.

## Durations

Times are in milliseconds and positions in character spaces. For a word with frequency $f$ per million and predictability $p$, $L_1$ has mean

$$t_1 = \big(\alpha_1 - \alpha_2 \log f - \alpha_3\, p\big)\, \varepsilon^{\bar d},$$

where $\bar d$ is the mean distance of its letters from the gaze, so words seen at a distance are recognized more slowly. With probability $p$, the word is guessed from context, and $L_1$ takes no time. The mean of $L_2$ is $\Delta(\alpha_1 - \alpha_2 \log f - \alpha_3\, p)$, which does not depend on distance. While the preceding word has not been integrated, the context does not yet support a prediction, and $p$ is replaced by zero.

Each duration is drawn from a gamma distribution with the stated mean $\mu$ and standard deviation $0.22\mu$, that is, with shape $1/0.22^2$ and scale $0.22^2 \mu$.

## Inputs

The simulator takes the words of one line in reading order, with their centers and letter positions. `log_frequency` is the natural logarithm of $f$. Each word also has a mean integration time, a probability that integration fails, and the probability that a regression after a failure is aimed at the word itself and not the one before it. These are 25 ms, zero, and one in the absence of any particular difficulty. `default_params` gives the lexical and motor parameters on p. 9 of Reichle et al. (2009).

```qvr
import std.data as D
import std.math as M

instance random : Random

record Word {center : Real, letters : D.List[Real], log_frequency : Real, predictability : Real, integration_mean : Real, rapid_failure : Real, return_to_source : Real}

record Params {alpha1 : Real, alpha2 : Real, alpha3 : Real, acuity : Real, delta : Real, visual_delay : Real, attention_mean : Real, labile_mean : Real, committed_mean : Real, flight_time : Real, regression_delay : Real, preferred_length : Real, bias_intercept : Real, bias_divisor : Real, error_intercept : Real, error_slope : Real, refixation_slope : Real}

define default_params() : Params !{} =
    return {alpha1 = 98.0, alpha2 = 2.0, alpha3 = 27.0, acuity = 1.15, delta = 0.25, visual_delay = 50.0, attention_mean = 50.0, labile_mean = 125.0, committed_mean = 25.0, flight_time = 25.0, regression_delay = 30.0, preferred_length = 7.0, bias_intercept = 7.3, bias_divisor = 3.0, error_intercept = 0.5, error_slope = 0.15, refixation_slope = 0.05}

record Fixation {word : Int, location : Real, onset : Real, duration : Real}

family Status : Type
    constructor Completed : Status
    constructor EventLimit : Status
    constructor InvalidInput : Status

record Scanpath {fixations : D.List[Fixation], end_time : Real, status : Status}

define gamma_shape() : Real !{} =
    return 1.0 / (0.22 * 0.22)

define lexical_mean(p : Params, frequency : Real, predicted : Real) : Real !{} =
    return p.alpha1 - p.alpha2 * frequency - p.alpha3 * predicted

define disparity(letters : D.List[Real], gaze : Real) : Real !{} =
    case letters
        D.Nil =>
            return 0.0
        D.Cons(x, rest) =>
            let tail <- disparity(rest, gaze)
            return abs(x - gaze) + tail

define familiarity_mean(p : Params, word : Word, gaze : Real, predicted : Real) : Real !{} =
    let count <- D.length[Real](word.letters)
    let distance <- disparity(word.letters, gaze)
    let mean <- lexical_mean(p, word.log_frequency, predicted)
    return mean * pow(p.acuity, distance / real(count))

define access_mean(p : Params, word : Word, predicted : Real) : Real !{} =
    let mean <- lexical_mean(p, word.log_frequency, predicted)
    return p.delta * mean

define landing(p : Params, launch : Real, center : Real, dwell : Real, noise : Real) : Real !{} =
    let signed_length = center - launch
    let size = abs(signed_length)
    let direction = select(signed_length < 0.0, -1.0, 1.0)
    let bias = (p.preferred_length - size) * (p.bias_intercept - log(dwell)) / p.bias_divisor
    let error = noise * (p.error_intercept + p.error_slope * size)
    return center + direction * bias + error
```

## Integration failure and regressions

Integration of a word can fail in two ways. It may end in failure, or the next word may complete $L_2$ before the integration is finished. In both cases, attention and the eyes are directed back to the word or to the one before it. Any saccade program in $M_1$ is replaced, but one that has reached $M_2$ is still executed. Programs for saccades to earlier words take longer by a fixed delay.

## Saccades

A saccade aimed at distance $\ell$ lands at the center of its target with a systematic and a random error. After a fixation of duration $D$,

$$\text{error} = \pm\,(\Psi - \ell)\, \frac{\Omega_1 - \log D}{\Omega_2} + (\eta_1 + \eta_2\, \ell)\, z, \qquad z \sim \mathcal{N}(0, 1),$$

where the sign is that of the direction of movement. The preferred length is $\Psi = 7$ characters, so short saccades tend to overshoot and long ones to undershoot, and the bias decreases after longer fixations. On landing, the reader may plan a second fixation on the same word, with a probability proportional to the distance from its center.

## Simulation choices

The published description leaves some details open, and the simulator settles them as follows.

- The distance $\bar d$ is measured when $L_1$ begins and does not change if the eyes move during the stage.
- A landing position belongs to the word with the nearest center.
- A program that completes $M_1$ waits if another saccade is in $M_2$ or in flight.
- If several events are due at the same time, a saccade's launch or landing comes first, followed by the end of $M_1$, integration, and recognition.
- Integration can end in failure only the first time through a word. On rereading, it can still be overtaken by recognition of the next word.
- $D$ is at least one millisecond in the equation for the error.

The simulation ends when the last word has been integrated.

```qvr
record Timer {word : Int, deadline : Real}
record Flight {active : Bool, destination : Real, deadline : Real}

family Phase : Type
    constructor Attention : Phase
    constructor Familiarity : Phase
    constructor Access : Phase

record State {time : Real, gaze : Real, viewed : Int, onset : Real, phase : Phase, lexical : Timer, integration : Timer, labile : Timer, committed : Timer, flight : Flight, repairing_through : Int, finished : Bool, recorded : D.List[Fixation]}

record Noise {lexical : Real, integration : Real, motor : Real, choice : Real, failure : Real, landing : Real}

define draw_noise() : Noise !{random} =
    let shape <- gamma_shape()
    let lexical <- perform random.sample[Real](site("ez.lexical"), Gamma(concentration=shape, rate=shape))
    let integration <- perform random.sample[Real](site("ez.integration"), Gamma(concentration=shape, rate=shape))
    let motor <- perform random.sample[Real](site("ez.motor"), Gamma(concentration=shape, rate=shape))
    let choice <- perform random.sample[Real](site("ez.choice"), Uniform(low=0.0, high=1.0))
    let failure <- perform random.sample[Real](site("ez.failure"), Uniform(low=0.0, high=1.0))
    let landing <- perform random.sample[Real](site("ez.landing"), Normal(loc=0.0, scale=1.0))
    return {lexical = lexical, integration = integration, motor = motor, choice = choice, failure = failure, landing = landing}

define timer(word : Int, deadline : Real) : Timer !{} =
    return {word = word, deadline = deadline}

define idle() : Timer !{} =
    let infinity <- M.inf()
    return {word = -1, deadline = infinity}

define initial(p : Params, gaze : Real, viewed : Int) : State !{} =
    let off <- idle()
    let lexical <- timer(0, p.visual_delay)
    let flight : Flight = {active = false, destination = gaze, deadline = off.deadline}
    return {time = 0.0, gaze = gaze, viewed = viewed, onset = 0.0, phase = Attention, lexical = lexical, integration = off, labile = off, committed = off, flight = flight, repairing_through = -1, finished = false, recorded = D.Nil}

define record_fixation(s : State) : D.List[Fixation] !{} =
    let fix : Fixation = {word = s.viewed, location = s.gaze, onset = s.onset, duration = s.time - s.onset}
    return D.Cons(fix, s.recorded)

define closest(words : D.List[Word], gaze : Real, ordinal : Int, best : Int, distance : Real) : Int !{} =
    case words
        D.Nil =>
            return best
        D.Cons(word, rest) =>
            let gap = abs(word.center - gaze)
            let upcoming = ordinal + 1
            let nearest = min(gap, distance)
            let winner = select(gap < distance, ordinal, best)
            closest(rest, gaze, upcoming, winner, nearest)

define start_motor(p : Params, s : State, target : Int, multiplier : Real) : Timer !{} =
    let extra = select(target < s.viewed, p.regression_delay, 0.0)
    return {word = target, deadline = s.time + p.labile_mean * multiplier + extra}

define recover(
    p : Params, s : State, failed : Word, ordinal : Int, draws : Noise,
) : State !{} =
    let target = select(draws.choice < failed.return_to_source || ordinal == 0, ordinal, ordinal - 1)
    let off <- idle()
    let lexical <- timer(target, s.time + p.attention_mean * draws.lexical)
    let labile <- start_motor(p, s, target, draws.motor)
    return ((((((s \ phase) \ lexical) \ labile) \ integration) \ repairing_through) ++ {phase = Attention, lexical = lexical, labile = labile, integration = off, repairing_through = max(ordinal, s.repairing_through)})

define lexical_event(
    p : Params, words : D.List[Word], count : Int, s : State, draws : Noise,
) : State !{} =
    let entry <- D.nth[Word](words, s.lexical.word)
    case entry
        D.None =>
            return s
        D.Some(word) =>
            let ordinal = s.lexical.word
            let upcoming = ordinal + 1
            let predicted = select(s.integration.word < 0, word.predictability, 0.0)
            case s.phase
                Attention =>
                    let mean <- familiarity_mean(p, word, s.gaze, predicted)
                    let duration = select(draws.choice < predicted, 0.0, mean * draws.lexical)
                    let lexical <- timer(ordinal, s.time + duration)
                    return (((s \ phase) \ lexical) ++ {phase = Familiarity, lexical = lexical})
                Familiarity =>
                    let mean <- access_mean(p, word, predicted)
                    let lexical <- timer(ordinal, s.time + mean * draws.lexical)
                    if upcoming < count then
                        let labile <- start_motor(p, s, upcoming, draws.motor)
                        return ((((s \ phase) \ lexical) \ labile) ++ {phase = Access, lexical = lexical, labile = labile})
                    else
                        return (((s \ phase) \ lexical) ++ {phase = Access, lexical = lexical})
                Access =>
                    let previous <- D.nth[Word](words, s.integration.word)
                    case previous
                        D.Some(failed) =>
                            recover(p, s, failed, s.integration.word, draws)
                        D.None =>
                            let integration <- timer(ordinal, s.time + word.integration_mean * draws.integration)
                            if upcoming < count then
                                let lexical <- timer(upcoming, s.time + p.attention_mean * draws.lexical)
                                return ((((s \ phase) \ lexical) \ integration) ++ {phase = Attention, lexical = lexical, integration = integration})
                            else
                                let off <- idle()
                                return (((s \ lexical) \ integration) ++ {lexical = off, integration = integration})

define integration_event(
    p : Params, words : D.List[Word], count : Int, s : State, draws : Noise,
) : State !{} =
    let ordinal = s.integration.word
    let entry <- D.nth[Word](words, ordinal)
    case entry
        D.None =>
            return s
        D.Some(word) =>
            if ordinal > s.repairing_through && draws.failure < word.rapid_failure then
                let result <- recover(p, s, word, ordinal, draws)
                return result
            else
                let off <- idle()
                return (((s \ integration) \ finished) ++ {integration = off, finished = ordinal + 1 == count})

define launch_event(p : Params, words : D.List[Word], s : State, draws : Noise) : State !{} =
    let target <- D.nth[Word](words, s.committed.word)
    case target
        D.None =>
            return s
        D.Some(word) =>
            let off <- idle()
            let landing_point <- landing(p, s.gaze, word.center, max(1.0, s.time - s.onset), draws.landing)
            let recorded <- record_fixation(s)
            return ((((s \ committed) \ recorded) \ flight) ++ {committed = off, recorded = recorded, flight = {active = true, destination = landing_point, deadline = s.time + p.flight_time}})

define landing_event(p : Params, words : D.List[Word], s : State, draws : Noise) : State !{} =
    let off <- idle()
    let gaze = s.flight.destination
    let viewed <- closest(words, gaze, 0, 0, off.deadline)
    let now = (((((s \ gaze) \ viewed) \ onset) \ flight) ++ {gaze = gaze, viewed = viewed, onset = s.time, flight = {active = false, destination = gaze, deadline = off.deadline}})
    let actual <- D.nth[Word](words, viewed)
    case actual
        D.None =>
            return now
        D.Some(word) =>
            let chance = min(1.0, abs(word.center - gaze) * p.refixation_slope)
            if draws.choice < chance then
                let labile <- start_motor(p, now, viewed, draws.motor)
                return ((now \ labile) ++ {labile = labile})
            else
                return now

define next_event(p : Params, words : D.List[Word], count : Int, s : State, draws : Noise) : State !{} =
    let integration = s.integration.deadline
    let lexical = s.lexical.deadline
    let launch = s.committed.deadline
    let landing_time = s.flight.deadline
    let labile = max(s.labile.deadline, s.time)
    let motor_free = s.committed.word < 0 && not s.flight.active
    let next_motor = min(launch, landing_time)
    let next_language = min(integration, lexical)
    if next_motor <= next_language then
        if launch <= landing_time then
            let result <- launch_event(p, words, ((s \ time) ++ {time = launch}), draws)
            return result
        else
            let result <- landing_event(p, words, ((s \ time) ++ {time = landing_time}), draws)
            return result
    else
        if motor_free && labile <= next_language then
            let off <- idle()
            let committed <- timer(s.labile.word, labile + p.committed_mean * draws.motor)
            return ((((s \ time) \ labile) \ committed) ++ {time = labile, labile = off, committed = committed})
        else
            if integration <= lexical then
                let result <- integration_event(p, words, count, ((s \ time) ++ {time = integration}), draws)
                return result
            else
                lexical_event(p, words, count, ((s \ time) ++ {time = lexical}), draws)
```

## Running the simulation

`simulate` takes the parameters, a nonempty list of words, the initial gaze position, and a maximum number of events. Its result lists the fixations in order of time, without the duration of saccades, and states whether the simulation was completed, reached the maximum, or received invalid input. If it reached the maximum, the fixation in progress is omitted. The function draws random numbers through the `Random` effect and can be used within a larger probabilistic program.

```qvr
define finite_letters(letters : D.List[Real]) : Bool !{} =
    case letters
        D.Nil =>
            return true
        D.Cons(letter, rest) =>
            let valid <- M.finite(letter)
            if valid then
                let result <- finite_letters(rest)
                return result
            else
                return false

define valid_words(p : Params, words : D.List[Word]) : Bool !{} =
    case words
        D.Nil =>
            return true
        D.Cons(word, rest) =>
            let finite <- M.finite(word.center + word.log_frequency + word.integration_mean)
            let letters <- D.length[Real](word.letters)
            let valid_letters <- finite_letters(word.letters)
            let mean <- lexical_mean(p, word.log_frequency, word.predictability)
            let valid = finite && letters > 0 && valid_letters && mean > 0.0 && word.integration_mean > 0.0 && word.predictability >= 0.0 && word.predictability <= 1.0 && word.rapid_failure >= 0.0 && word.rapid_failure <= 1.0 && word.return_to_source >= 0.0 && word.return_to_source <= 1.0
            if valid then
                let result <- valid_words(p, rest)
                return result
            else
                return false

define valid_params(p : Params) : Bool !{} =
    let finite <- M.finite(p.alpha1 + p.alpha2 + p.alpha3 + p.acuity + p.delta + p.visual_delay + p.attention_mean + p.labile_mean + p.committed_mean + p.flight_time + p.regression_delay + p.preferred_length + p.bias_intercept + p.bias_divisor + p.error_intercept + p.error_slope + p.refixation_slope)
    return finite && p.alpha1 > 0.0 && p.alpha2 >= 0.0 && p.alpha3 >= 0.0 && p.acuity >= 1.0 && p.delta > 0.0 && p.visual_delay >= 0.0 && p.attention_mean > 0.0 && p.labile_mean > 0.0 && p.committed_mean > 0.0 && p.flight_time > 0.0 && p.regression_delay >= 0.0 && p.preferred_length >= 0.0 && p.bias_divisor > 0.0 && p.error_intercept >= 0.0 && p.error_slope >= 0.0 && p.refixation_slope >= 0.0

define finish(s : State) : Scanpath !{} =
    if s.finished then
        let rear <- completed_fixations(s)
        let fixations <- D.reverse[Fixation](rear)
        return {fixations = fixations, end_time = s.time, status = Completed}
    else
        let fixations <- D.reverse[Fixation](s.recorded)
        return {fixations = fixations, end_time = s.time, status = EventLimit}
where
    define completed_fixations(state : State) : D.List[Fixation] !{} =
        if state.flight.active then
            return state.recorded
        else
            record_fixation(state)

define advance(p : Params, words : D.List[Word], count : Int, s : State, events : Int) : Scanpath !{random} =
    if s.finished || events == 0 then
        let result <- finish(s)
        return result
    else
        let packet <- draw_noise()
        let next <- next_event(p, words, count, s, packet)
        let remaining = events - 1
        advance(p, words, count, next, remaining)

define simulate(p : Params, words : D.List[Word], initial_gaze : Real, events : Int) : Scanpath !{random} =
    let count <- D.length[Word](words)
    let params_ok <- valid_params(p)
    let words_ok <- valid_words(p, words)
    let gaze_ok <- M.finite(initial_gaze)
    if events < 0 || count == 0 || not params_ok || not words_ok || not gaze_ok then
        return {fixations = D.Nil, end_time = 0.0, status = InvalidInput}
    else
        let off <- idle()
        let viewed <- closest(words, initial_gaze, 0, 0, off.deadline)
        let s <- initial(p, initial_gaze, viewed)
        advance(p, words, count, s, events)
```

## Using the result

The [measures of `reading.fixations`](../fixations.qvr.md) can be computed from the result by assigning each word to a region. The sequence gives the landing positions but not which saccades were intended or cancelled, which a likelihood for observed data would need to sum over.

To combine a simulated scanpath with other recordings, each fixation can be represented as a `Held` interval of a timed stream in [`timecourse`](https://github.com/quivers-dev/timeseries/blob/main/packages/timecourse/timecourse.qvr.md), on a clock of 0.001 seconds per unit.

## Examples

The examples replace the random draws with fixed values, so that every duration equals its mean. For a one-letter word at the gaze with $\log f = 0$ and $p = 0$, $L_1$ takes 98 ms and $L_2$ 24.5 ms. After 50 ms of visual delay, the first saccade is launched at $50 + 98 + 125 + 25 = 298$ ms, and the next fixation begins 25 ms later.

The remaining examples check that a failure of integration replaces a program in $M_1$ but not one in $M_2$, that a guessed word is skipped unless the preceding word is still being integrated, and that recognizing a word before the preceding one is integrated leads to a regression.

```qvr
define fixture_word(center : Real, predicted : Real, failure : Real) : Word !{} =
    return {center = center, letters = D.Cons(center, D.Nil), log_frequency = 0.0, predictability = predicted, integration_mean = 25.0, rapid_failure = failure, return_to_source = 1.0}

define unit_draws() : Noise !{} =
    return {lexical = 1.0, integration = 1.0, motor = 1.0, choice = 0.5, failure = 0.5, landing = 0.0}

define lexical_fixture() : Bool !{} =
    let p <- default_params()
    let w <- fixture_word(0.0, 0.0, 0.0)
    let centered <- familiarity_mean(p, w, 0.0, 0.0)
    let eccentric <- familiarity_mean(p, w, 2.0, 0.0)
    let access <- access_mean(p, w, 0.0)
    let shape <- gamma_shape()
    let hit <- landing(p, 0.0, 7.0, 298.0, 0.0)
    return centered == 98.0 && abs(eccentric - 129.605) < 1e-10 && access == 24.5 && abs(shape * 0.22 * 0.22 - 1.0) < 1e-12 && hit == 7.0

define fixed_noise(p : Params, words : D.List[Word], count : Int, s : State, draws : Noise, budget : Int) : Scanpath !{} =
    if budget == 0 || s.finished then
        let result <- finish(s)
        return result
    else
        let next <- next_event(p, words, count, s, draws)
        let remaining = budget - 1
        fixed_noise(p, words, count, next, draws, remaining)

define default_fixture() : Bool !{} =
    let p <- default_params()
    let first <- fixture_word(0.0, 0.0, 0.0)
    let second <- fixture_word(7.0, 0.0, 0.0)
    let words = D.Cons(first, D.Cons(second, D.Nil))
    let draws <- unit_draws()
    let s <- initial(p, 0.0, 0)
    let path <- fixed_noise(p, words, 2, s, draws, 40)
    case (path.status, path.fixations)
        (Completed, D.Cons(a, D.Cons(b, D.Nil))) =>
            return a.word == 0 && a.onset == 0.0 && a.duration == 298.0 && b.word == 1 && b.onset == 323.0 && b.location == 7.0 && b.duration > 0.0
        _ =>
            return false

define failure_fixture() : Bool !{} =
    let p <- default_params()
    let first <- fixture_word(0.0, 0.0, 1.0)
    let second <- fixture_word(7.0, 0.0, 0.0)
    let words = D.Cons(first, D.Cons(second, D.Nil))
    let draws <- unit_draws()
    let s <- initial(p, 0.0, 0)
    let lexical <- timer(1, 222.5)
    let integration <- timer(0, 197.5)
    let labile <- timer(1, 273.0)
    let early <- next_event(p, words, 2, (((((s \ time) \ lexical) \ integration) \ labile) ++ {time = 172.5, lexical = lexical, integration = integration, labile = labile}), draws)
    let off <- idle()
    let committed <- timer(1, 298.0)
    let late_integration <- timer(0, 290.0)
    let late_lexical <- timer(1, 300.0)
    let late <- next_event(p, words, 2, ((((((s \ time) \ lexical) \ integration) \ labile) \ committed) ++ {time = 273.0, lexical = late_lexical, integration = late_integration, labile = off, committed = committed}), draws)
    return early.time == 197.5 && early.labile.word == 0 && early.labile.deadline == 322.5 && early.lexical.word == 0 && early.committed.word == -1 && late.time == 290.0 && late.labile.word == 0 && late.committed.word == 1 && late.committed.deadline == 298.0 && late.lexical.word == 0

define skip_fixture() : Bool !{} =
    let p <- default_params()
    let first <- fixture_word(0.0, 0.0, 0.0)
    let second <- fixture_word(7.0, 1.0, 0.0)
    let third <- fixture_word(14.0, 0.0, 0.0)
    let words = D.Cons(first, D.Cons(second, D.Cons(third, D.Nil)))
    let draws <- unit_draws()
    let s <- initial(p, 0.0, 0)
    let lexical <- timer(1, 222.5)
    let labile <- timer(1, 273.0)
    let arriving = (((s \ time) \ lexical) \ labile) ++ {time = 197.5, lexical = lexical, labile = labile}
    let guessed <- next_event(p, words, 3, arriving, draws)
    let skipped <- next_event(p, words, 3, guessed, draws)
    let integration <- timer(0, 240.0)
    let blocked = (arriving \ integration) ++ {integration = integration}
    let unguessed <- next_event(p, words, 3, blocked, draws)
    return guessed.lexical.deadline == 222.5 && skipped.labile.word == 2 && skipped.time == 222.5 && unguessed.lexical.deadline > 240.0

define stalled_fixture() : Bool !{} =
    let p <- default_params()
    let first <- fixture_word(0.0, 0.0, 0.0)
    let second <- fixture_word(7.0, 0.0, 0.0)
    let words = D.Cons(first, D.Cons(second, D.Nil))
    let draws <- unit_draws()
    let s <- initial(p, 7.0, 1)
    let lexical <- timer(1, 230.0)
    let integration <- timer(0, 240.0)
    let waiting = (((s \ phase) \ lexical) \ integration) ++ {phase = Access, lexical = lexical, integration = integration}
    let regressed <- next_event(p, words, 2, waiting, draws)
    return regressed.time == 230.0 && regressed.lexical.word == 0 && regressed.integration.word == -1 && regressed.labile.deadline == 385.0

test "lexical stages use different acuity terms and gamma scaling" [numbers=float64] =
    expect lexical_fixture()

test "independent lexical and motor clocks produce the expected two fixations" [numbers=float64] =
    expect default_fixture()

test "integration failure cancels a labile command and preserves a committed command" [numbers=float64] =
    expect failure_fixture()

test "integration gates the prediction that permits a labile skip" [numbers=float64] =
    expect skip_fixture()

test "a successor identified before integration initiates a regression" [numbers=float64] =
    expect stalled_fixture()
```

## References

- Reichle, E. D., Warren, T., & McConnell, K. (2009). Using E-Z Reader to model the effects of higher level language processing on eye movements during reading. *Psychonomic Bulletin & Review*, 16(1), 1–21. [doi:10.3758/PBR.16.1.1](https://doi.org/10.3758/PBR.16.1.1)
