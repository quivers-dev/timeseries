# Population

Most experiments measure several people to learn about people in general. `population` provides [QVR](https://quivers.dev/reference/qvr/) programs with models for the step from one to the other: combining estimates of different precision, estimating how many people each of several models describes, and controlling the rate of false discoveries over many tests.

Each module is a [literate program](https://quivers.dev/reference/qvr/literate-modules/) whose examples `qvr test` checks.

## Add to a QVR project

Install Quivers with the `layers` extra using Python 3.14 or later, and run `qvr add` from the directory containing your project's `qvr.toml`.

```sh
python -m pip install 'quivers[layers]>=0.90'
qvr add population
```

## What the package provides

| Module | Provides | Mathematical content |
|---|---|---|
| [`population`](population.qvr.md) | re-exports the three modules below | |
| [`population.summary`](population/summary.qvr.md) | `summary`, `subject_mean`, `marginal_covariance`, `fit_fixed` | random-effects models, partial pooling, and the restricted likelihood |
| [`population.frequencies`](population/frequencies.qvr.md) | `marginal`, `score` | $\sum_s \log \sum_m r_m e^{\ell_{sm}}$ |
| [`population.thresholds`](population/thresholds.qvr.md) | `benjamini_hochberg` | control of the false discovery rate |

## Related packages

[`observation`](https://github.com/quivers-dev/timeseries/tree/main/packages/observation) provides the mixture likelihood that `population.frequencies` uses. The estimates can come from any model, including those of [`eeg`](https://github.com/quivers-dev/timeseries/tree/main/packages/eeg), [`meg`](https://github.com/quivers-dev/timeseries/tree/main/packages/meg), [`fmri`](https://github.com/quivers-dev/timeseries/tree/main/packages/fmri), and [`reading`](https://github.com/aaronstevenwhite/process-models/tree/main/packages/reading).

[MIT license](LICENSE) · [References](REFERENCES.md) · [Changelog](CHANGELOG.md)
