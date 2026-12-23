# Population

Most experiments measure several participants to support a claim about the population from which they were drawn. `population` gives [QVR](https://quivers.dev/reference/qvr/) programs three computations for that second level of analysis: a precision-weighted summary of participant estimates under a random-effects model, the likelihood of the population frequencies of several models given each participant's log evidences, and the Benjamini–Hochberg step-up rule for a family of tests.

Each module is a [literate program](https://quivers.dev/reference/qvr/literate-modules/) whose tests `qvr test` runs.

## Getting started

The package requires Quivers 0.97 or later with its `layers` extra, and it depends on its sibling [`observation`](https://github.com/quivers-dev/timeseries/tree/main/packages/observation). In a checkout of this workspace, set the `population` dependency of your project to the path of this package and run `qvr lock`. `qvr add population` resolves the package from the index only once a workspace release that contains it has been published.

A module then imports the root, `import population as P`, or a single submodule such as `import population.thresholds as T`. The [first worked example](src/population/examples/step_up.qvr.md) is a runnable test that applies the step-up rule to two $p$-values.

Install Quivers with the `layers` extra using Python 3.14 or later, and run `qvr add` from the directory that contains your project's `qvr.toml`. The block below gives the two commands.

```sh
python -m pip install 'quivers[layers]>=0.97'
qvr add population
```

## Interface

Every exported function is pure, with the empty effect row `!{}`. The functions of `population.summary` take arrays of estimates, variances and design matrices and return a record of reals or a log density. They assume, and do not check, that each total variance $v_i + \tau^2$ is positive, that the marginal covariance is positive definite and that the fixed-effects design has full column rank.

`marginal` and `score` in `population.frequencies` return a `Result` whose error is a `Problem` of `observation`: `InvalidParameters` for a log frequency or log evidence that is $+\infty$ or not a number, and `NoAlternatives` when every model is excluded. `benjamini_hochberg` returns one Boolean per test in the order of its input, and it expects at least one $p$-value with all of them in $[0, 1]$.

The package also exports the programs whose weights these functions return. `random_effects`, `pooled_law` and `fixed_law` observe estimates under the Gaussian laws of `population.summary`, and `cohort` marginalizes each participant's model in `population.frequencies`. A client reads the weight of one of these programs by handling its score effect, as the modules do with `weigh` of `std.weights`.

The client supplies the between-participant variance, the covariance model, the model frequencies (or a prior over them) and the level of the test. The package estimates none of these.

The table lists the public modules with their exports and the quantity that each computes.

| Module | Provides | Mathematical content |
|---|---|---|
| [`population`](src/population.qvr.md) | re-exports the three modules below | none of its own |
| [`population.summary`](src/population/summary.qvr.md) | `Summary`, `summary`, `subject_mean`, `marginal_covariance`, `FixedFit`, `fit_fixed`, `fixed_law`, `random_effects`, `pooled_law`, `pooled_log_density` | random-effects models, partial pooling, and the restricted likelihood |
| [`population.frequencies`](src/population/frequencies.qvr.md) | `marginal`, `score`, `cohort` | $\sum_s \log \sum_m r_m e^{\ell_{sm}}$ |
| [`population.thresholds`](src/population/thresholds.qvr.md) | `benjamini_hochberg` | control of the false discovery rate |

[`observation`](https://github.com/quivers-dev/timeseries/tree/main/packages/observation) provides the mixture likelihood that `population.frequencies` applies to each participant. The estimates and log evidences can come from any model, including those of [`eeg`](https://github.com/quivers-dev/timeseries/tree/main/packages/eeg), [`meg`](https://github.com/quivers-dev/timeseries/tree/main/packages/meg), [`fmri`](https://github.com/quivers-dev/timeseries/tree/main/packages/fmri), and [`reading`](https://github.com/aaronstevenwhite/process-models/tree/main/packages/reading).

## Examples

- [Selecting hypotheses by a step-up rule](src/population/examples/step_up.qvr.md) applies the rule to two $p$-values at level 0.05. The value 0.01 is at most the first ranked bound, 0.025, and is selected. The value 0.20 exceeds the second bound, 0.05, and is not.

## Checks

Run `qvr ci source --member population` at the workspace root to stage the sibling dependency and run this package's tests. With a lockfile in this package directory, `qvr test --no-cache src` runs the same tests.

The tests evaluate each function on fixed inputs in `float64` and compare the result with a value worked by hand. The absolute tolerance is $10^{-12}$ for the pooled summary and the frequency scores and $10^{-14}$ for the generalized least-squares fit, the restricted log density and the marginal covariance. A further test compares `fit_fixed` with the dense generalized least-squares formulas, computed with explicit inverses, to within $10^{-12}$.

Three properties of `population.summary` compare the weights of its programs with `subject_mean`, `summary` and the Gaussian posterior of an effect, to within $10^{-10}$ relative to one plus the magnitude of the reference. One property of `population.frequencies` checks, at five shifts between $-700$ and $700$, that adding a constant to the log frequencies changes the score by less than $10^{-12}$, and one test checks the problem returned for five inputs that are refused.

The step-up tests check the decisions for eight fixed inputs. One has every rejected value within its own bound, one has a value that is rejected only because a larger value meets its bound, one has a tie, one has no rejection, three have a $p$-value that lies on its bound, and one has a largest value four units in the last place above its bound. Two properties check that raising the level withdraws no rejection (36 assignments) and that reversing the order of the tests reverses the decisions (9 assignments).

## Versions

The package is at version 0.1.0, its initial development version, and supports Quivers 0.97 or later. No workspace release that contains it has been published. The [changelog](CHANGELOG.md) records the changes in each version.

## License

The package is distributed under the MIT License. The [license file](LICENSE) names Aaron Steven White as the copyright holder, and the package contains no separately licensed material.
