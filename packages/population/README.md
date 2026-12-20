# Population

Most experiments measure several people to learn about people in general. `population` provides [QVR](https://quivers.dev/reference/qvr/) programs with models for the step from one to the other: combining estimates of different precision, estimating how many people each of several models describes, and controlling the rate of false discoveries over many tests.

Each module is a [literate program](https://quivers.dev/reference/qvr/literate-modules/) whose examples `qvr test` checks.

## Getting started

Use Quivers >=0.91 with its `layers` extra. In a local project, set the `population` dependency to the path of this package before running `qvr lock`. Import `population` in a QVR module. The [first worked example](src/population/examples/step_up.qvr.md) contains a runnable QVR test.

## Interface

| Module | Provides | Mathematical content |
|---|---|---|
| [`population`](src/population.qvr.md) | re-exports the three modules below | |
| [`population.summary`](src/population/summary.qvr.md) | `summary`, `subject_mean`, `marginal_covariance`, `fit_fixed` | random-effects models, partial pooling, and the restricted likelihood |
| [`population.frequencies`](src/population/frequencies.qvr.md) | `marginal`, `score` | $\sum_s \log \sum_m r_m e^{\ell_{sm}}$ |
| [`population.thresholds`](src/population/thresholds.qvr.md) | `benjamini_hochberg` | control of the false discovery rate |

### Add to a QVR project

Install Quivers with the `layers` extra using Python 3.14 or later, and run `qvr add` from the directory containing your project's `qvr.toml`.

```sh
python -m pip install 'quivers[layers]>=0.90'
qvr add population
```

### Related packages

[`observation`](https://github.com/quivers-dev/timeseries/tree/main/packages/observation) provides the mixture likelihood that `population.frequencies` uses. The estimates can come from any model, including those of [`eeg`](https://github.com/quivers-dev/timeseries/tree/main/packages/eeg), [`meg`](https://github.com/quivers-dev/timeseries/tree/main/packages/meg), [`fmri`](https://github.com/quivers-dev/timeseries/tree/main/packages/fmri), and [`reading`](https://github.com/aaronstevenwhite/process-models/tree/main/packages/reading).

[MIT license](LICENSE) · [References](README.md) · [Changelog](CHANGELOG.md)

## Examples

- [Selecting hypotheses by a step-up rule](src/population/examples/step_up.qvr.md) At level 0.05, a probability of 0.01 passes the first ranked threshold for two hypotheses. The probability of 0.20 exceeds the second.

## Checks

Run `qvr ci source --member population` at the workspace root to stage dependencies and check this package. With a lockfile in this package, `qvr test --no-cache src` runs the literate checks.

## Versions

The manifest identifies version 0.1.0. See the [changelog](CHANGELOG.md) for changes and migration notes.

## License

[Package license](LICENSE).
