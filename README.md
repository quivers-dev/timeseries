# Time Series

Experiments on the mind and brain measure events, signals, and responses that unfold in time, often on several clocks at once: a stimulus has one, the scanner another, and the participant's responses a third. This workspace provides [QVR](https://quivers.dev/reference/qvr/) packages for models that relate them. Each can be installed separately.

The packages are [literate programs](https://quivers.dev/reference/qvr/literate-modules/). Each module states its definitions mathematically, gives the source of each, and includes examples that `qvr test` checks.

## Packages

### Time and signals

| Package | What it models |
|---|---|
| [`clocks`](packages/clocks) | clocks, the mappings between them, and grids of sampling times |
| [`timecourse`](packages/timecourse) | streams of timed events and values, and what is available at each time |
| [`convolution`](packages/convolution) | responses to events, as combinations of basis functions |
| [`observation`](packages/observation) | noise, including serial correlation, mixtures, and missing samples |

### Behavior

| Package | What it models |
|---|---|
| [`chronometry`](packages/chronometry) | choices, response times, and durations |
| [`reading`](packages/reading) | eye movements and self-paced reading |

### The brain

| Package | What it models |
|---|---|
| [`neurodynamics`](packages/neurodynamics) | neural activity as a dynamical system or a sequence of states |
| [`electrophysiology`](packages/electrophysiology) | what EEG and MEG share: sources, sensors, and the mapping between them |
| [`eeg`](packages/eeg) | electric potentials at the scalp |
| [`meg`](packages/meg) | magnetic fields outside the head |
| [`fmri`](packages/fmri) | blood flow, oxygenation, and the signal measured by the scanner |
| [`spatial`](packages/spatial) | locations in the brain and priors under which neighbors are similar |
| [`patterns`](packages/patterns) | patterns of activity across channels and the relations among them |

### Groups of people

| Package | What it models |
|---|---|
| [`population`](packages/population) | variation across participants and corrections for multiple tests |

## Use a package

Install Quivers with the `layers` extra using Python 3.14 or later, and run `qvr add` with the name of a package from the directory containing your project's `qvr.toml`.

```sh
python -m pip install 'quivers[layers]>=0.90'
qvr add fmri
```

Projects that used `timecourse` or `response_models` 0.1 can follow the [migration guide](MIGRATION.md). The [release guide](RELEASING.md) describes how versions are checked and published.

[MIT license](LICENSE)
