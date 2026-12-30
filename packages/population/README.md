# Population

Most experiments measure several participants to support a claim about the population from which they were drawn. `population` gives [QVR](https://quivers.dev/reference/qvr/) programs three computations for that second level of analysis: a precision-weighted summary of participant estimates under a random-effects model, the likelihood of the population frequencies of several models given each participant's log evidences, and the Benjamini–Hochberg step-up rule for a family of tests.

Each module is a [literate program](https://quivers.dev/reference/qvr/literate-modules/) whose tests `qvr test` runs.

## Getting started

The package requires Quivers 0.99 or later with its `layers` extra, installed under Python 3.14 or later, and it depends on its sibling [`observation`](../observation/README.md). The block below installs Quivers and adds the package to a project. Run `qvr add` from the directory that contains your project's `qvr.toml`.

```sh
python -m pip install 'quivers[layers]>=0.99'
qvr add population
```

`qvr add population` resolves the package from the index only once a workspace release that contains it has been published. In a checkout of this workspace, set the `population` dependency of your project to the path of this package and run `qvr lock`.

A module then imports the root, `import population as P`, or a single submodule such as `import population.thresholds as T`. The [first worked example](src/population/examples/step_up.qvr.md) is a runnable test that applies the step-up rule to two $p$-values.

## Interface

The package exports functions, four programs, and the types `Summary`, `FixedFit`, and `LogFrequencies`. Every exported function has the empty effect row `!{}`. The functions of `population.summary` take arrays of estimates, variances and design matrices, and they return a real, an array of reals or a record of them. They assume, and do not check, that each total variance $v_i + \tau^2$ is positive, that the marginal covariance is positive definite and that the fixed-effects design has full column rank.

`marginal` and `score` in `population.frequencies` return a `Result` whose error is a `Problem` of `observation`: `InvalidParameters` for a log frequency or log evidence that is $+\infty$ or not a number, and `NoAlternatives` when every model is excluded. `benjamini_hochberg` returns one Boolean per test in the order of its input, and it expects at least one $p$-value with all of them in $[0, 1]$.

The programs state the models that the functions score. `random_effects`, `pooled_law` and `fixed_law` observe estimates under the Gaussian laws of `population.summary`, and `cohort` marginalizes each participant's model in `population.frequencies`. `cohort` returns the log frequencies that it received, as a `LogFrequencies[Models]`, which is a vector of reals with one entry for each model. A client reads the weight of a program by handling its `score` effect with `weigh` of `std.weights`, as the functions `pooled_log_density`, `fit_fixed` and `score` do for `pooled_law`, `fixed_law` and `cohort`.

The client provides the between-participant variance, the covariance model, the model frequencies (or a prior over them) and the level of the test. The package estimates none of these.

The table lists the public modules with their exports and the quantity that each computes.

| Module | Provides | Mathematical content |
|---|---|---|
| [`population`](src/population.qvr.md) | re-exports the three modules below | none of its own |
| [`population.summary`](src/population/summary.qvr.md) | `Summary`, `summary`, `subject_mean`, `marginal_covariance`, `FixedFit`, `fixed_law`, `fit_fixed`, `random_effects`, `pooled_law`, `pooled_log_density` | random-effects models, partial pooling, and the restricted likelihood |
| [`population.frequencies`](src/population/frequencies.qvr.md) | `marginal`, `LogFrequencies`, `cohort`, `score` | $\sum_s \log \sum_m r_m e^{\ell_{sm}}$ |
| [`population.thresholds`](src/population/thresholds.qvr.md) | `benjamini_hochberg` | control of the false discovery rate |

[`observation`](../observation/README.md) provides the mixture likelihood that `population.frequencies` applies to each participant. The estimates and log evidences can come from any model, including those of [`eeg`](../eeg/README.md), [`meg`](../meg/README.md), [`fmri`](../fmri/README.md), and `reading` in the Process models workspace.

## Examples

- [Selecting hypotheses by a step-up rule](src/population/examples/step_up.qvr.md) applies the rule to two $p$-values at level 0.05. The value 0.01 is at most the first ranked bound, 0.025, and is selected. The value 0.20 exceeds the second bound, 0.05, and is not.

## Checks

Run `qvr ci source --member population` at the workspace root to stage the sibling dependency and run this package's tests. With a lockfile in this package directory, `qvr test --no-cache src` runs the same tests.

The tests evaluate each function on fixed inputs in `float64` and compare the result with a value worked by hand. The absolute tolerance is $10^{-12}$ for the pooled summary, the pooled log density and the frequency scores, and it is $10^{-14}$ for the generalized least-squares fit, the restricted log density and the marginal covariance. A further test compares `fit_fixed` with the dense generalized least-squares formulas, computed with explicit inverses, to within $10^{-12}$, relative for the residual quadratic form and the restricted log density.

Three properties relate the programs of `population.summary` to its functions on listed parameter values, to within $10^{-10}$ relative to one plus the magnitude of the reference. In the first, the joint density of the hierarchy is equal at the same distance to either side of `subject_mean` and no greater there than at `subject_mean`. In the second, the pooled density peaks at the `summary` estimate with the `summary` variance as its inverse curvature, and in the third, the joint density over the Gaussian posterior density of an effect is the pooled density.

One property of `population.frequencies` checks, at five shifts between $-700$ and $700$, that adding a constant to the log frequencies changes the score by less than $10^{-12}$, and one test checks the problem returned for five inputs that are refused.

The step-up tests check the decisions for eight fixed inputs in the module and a ninth in the example. Of the eight, one has every rejected value within its own bound, one has a value that is rejected only because a larger value meets its bound, one has a tie, one has no rejection, three have a $p$-value that lies on its bound, and one has a largest value four units in the last place above its bound. Two properties check that raising the level withdraws no rejection (36 assignments) and that reversing the order of the tests reverses the decisions (9 assignments).

## Versions

The package is at version 0.1.0, its initial development version, and supports Quivers 0.99 or later. No workspace release that contains it has been published. The [changelog](CHANGELOG.md) records the changes in each version.

## License

The package is distributed under the MIT License. The [license file](LICENSE) names Aaron Steven White as the copyright holder, and the package contains no separately licensed material.
