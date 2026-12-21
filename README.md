# Time Series

Experiments on the mind and brain measure events, signals and responses that unfold in time, often on several clocks at once: a stimulus has one, the scanner another, and the participant's responses a third. This workspace provides [QVR](https://quivers.dev/reference/qvr/) packages for models that relate them, and each package can be installed separately.

The packages are [literate programs](https://quivers.dev/reference/qvr/literate-modules/). Each module states its definitions mathematically, cites the source of each, and includes tests that `qvr test` runs.

## Getting started

The collection is a suite for modeling timed behavioral and neural measurements. It covers calibrated clocks, streams of events, intervals and samples, response kernels, selected noise and serial models, laws for choices and durations, selected measurement models for EEG, MEG and fMRI, and summaries over participants. It does not provide forecasting, model diagnostics, seasonal or multivariate model families, fitting tools, the reading of instrument file formats, or preprocessing pipelines.

Use Python 3.14 and Quivers 0.92.0 with its `layers` extra. In a checkout, run `qvr ci layout` at the workspace root to list the members, and run `qvr ci source --member duration_support` to build and test the linked client [Checking what can be scored](examples/duration_support/src/duration_support.qvr.md). The expected result is that the client's one test passes, with zero accepted as a clock coordinate and refused as a duration.

## Packages

The table lists the members in dependency order, each with its purpose and the siblings on which it depends directly. `timecourse` has an optional integration, in that its modules `timecourse.layers` and `timecourse.sessions` read [Layers](https://layers.pub) records through the `layers` extra of Quivers.

| Member | Purpose | Direct siblings |
| --- | --- | --- |
| [`clocks`](packages/clocks/README.md) | Typed metric and ordinal clocks, each tied to one run, so that readings from different time bases cannot be mixed. | None |
| [`electrophysiology`](packages/electrophysiology/README.md) | The linear measurement model shared by electric and magnetic brain recordings: forward projection, noise scoring, and joint preprocessing. | None |
| [`eeg`](packages/eeg/README.md) | Re-exports electrode forward operators, spherical spline montages, and the measurement model that EEG shares with magnetic recordings. | `electrophysiology` |
| [`meg`](packages/meg/README.md) | Re-exports coil responses, magnetic lead fields, signal-space separation, and the measurement model that MEG shares with EEG. | `electrophysiology` |
| [`observation`](packages/observation/README.md) | Log-space mixtures over unobserved discrete alternatives for a whole response, and the problem type that likelihoods in the workspace report. | None |
| [`chronometry`](packages/chronometry/README.md) | Defines records of exact, censored, and missing response latencies, their censoring codes, and the interface every latency law implements. | `observation` |
| [`patterns`](packages/patterns/README.md) | Distances between condition patterns, pattern component likelihoods, intersubject correlations, and a check that two designs can be told apart. | None |
| [`population`](packages/population/README.md) | Second-level models of how participants vary: precision-weighted summaries, model frequencies, and control of the false discovery rate. | `observation` |
| [`spatial`](packages/spatial/README.md) | Supports of voxels, surface vertices, or parcels with weighted neighbors, and Gaussian Markov priors under which neighbors have similar values. | None |
| [`timecourse`](packages/timecourse/README.md) | Timed streams whose type records point, interval, or sampled support, with evidence cuts that keep predictors from anticipating their input. | `clocks` |
| [`convolution`](packages/convolution/README.md) | Response kernels with their integrals for linear event models: the basis type and its check, piecewise linear and FIR kernels, Erlang densities, and composition. | `clocks`, `timecourse` |
| [`fmri`](packages/fmri/README.md) | Hemodynamic, acquisition, and noise models that turn neural activity into a BOLD series, plus the usual regression tools. | `convolution`, `observation` |

## Examples

- [Checking what can be scored](examples/duration_support/src/duration_support.qvr.md) asks whether a number that a clock can read is also a valid duration. It uses `chronometry` and `clocks` from `examples/duration_support`, and `qvr ci source --member duration_support` runs it.

## Development

The members are in `packages/` and the external client is in `examples/`. `qvr-workspace.toml` lists the members in dependency order, and `.github/qvr-ci.toml` registers the client and names the two systems, Linux and macOS, on which the checks run.

Run `qvr ci layout` at the workspace root to check the layout, and `qvr ci source --member MEMBER` for each member and for the registered client. The source check stages sibling dependencies by path and runs the literate tests. Reusable libraries resolve their dependencies afresh, and so `qvr.lock` is not tracked. `observation` also has a host-side check in `packages/observation/checks`, which its README describes.

### Packages

The four tables below group the members by what they model.

#### Time and signals

| Package | What it models |
|---|---|
| [`clocks`](packages/clocks/README.md) | clocks, the mappings between them, and grids of sampling times |
| [`timecourse`](packages/timecourse/README.md) | streams of timed events and values, and what is available at each time |
| [`convolution`](packages/convolution/README.md) | responses to events, as combinations of basis functions |
| [`observation`](packages/observation/README.md) | noise, including serial correlation, mixtures, and missing samples |

#### Behavior

| Package | What it models |
|---|---|
| [`chronometry`](packages/chronometry/README.md) | choices, response times, and durations |

#### The brain

| Package | What it models |
|---|---|
| [`electrophysiology`](packages/electrophysiology/README.md) | what EEG and MEG share: sources, sensors, and the mapping between them |
| [`eeg`](packages/eeg/README.md) | electric potentials at the scalp |
| [`meg`](packages/meg/README.md) | magnetic fields outside the head |
| [`fmri`](packages/fmri/README.md) | blood flow, oxygenation, and the signal measured by the scanner |
| [`spatial`](packages/spatial/README.md) | locations in the brain and priors under which neighbors are similar |
| [`patterns`](packages/patterns/README.md) | patterns of activity across channels and the relations among them |

#### Groups of people

| Package | What it models |
|---|---|
| [`population`](packages/population/README.md) | variation across participants and corrections for multiple tests |

The [Process models](https://github.com/aaronstevenwhite/process-models) workspace builds models of particular processes on these packages, among them accumulator models of choice, models of eye movements in reading, and models of interacting brain regions.

### Use a package

Install Quivers with the `layers` extra using Python 3.14 or later, and run `qvr add` with the name of a package from the directory that contains the project's `qvr.toml`. The commands below add `fmri`.

```sh
python -m pip install 'quivers[layers]>=0.90'
qvr add fmri
```

[Releases](#releases) describes how versions are checked and published.

## Releases

The versioning unit is the member. A workspace release records its Git commit and the selected version of each member. Set member versions in their `qvr.toml` files and the workspace version in `.github/qvr-ci.toml`, which gives 0.1.0 for the initial release. No lockfile is part of a release, since members resolve their dependencies afresh.

### What needs to be available first?

The workspace must be in the public `quivers-dev/timeseries` repository that `.github/qvr-ci.toml` names, since consumers fetch member sources at the published Git commit. The Quivers version that the setup action pins must be available on PyPI.

### What runs before a release?

On pull requests and pushes to `main`, the layout job checks the member manifests. The source job builds each member against its path-linked siblings and runs its literate checks on Linux and macOS. The setup action names the released Quivers version.

### What happens when I publish a GitHub release?

1. Set each changed member's version and changelog, raise dependency minimums where required, and set the workspace version in `.github/qvr-ci.toml`.
2. Merge to `main` and wait for the layout job and every member's source job to pass on the merge commit.
3. Tag that commit `vMAJOR.MINOR.PATCH` and publish a stable GitHub release. For the initial release, save the notes as `release-notes.md` and use these commands.

   ```sh
   git tag -a v0.1.0 -m "timeseries 0.1.0"
   git push origin v0.1.0
   gh release create v0.1.0 --verify-tag --title "timeseries 0.1.0" --notes-file release-notes.md
   ```

4. The verified-tag job writes a publication plan, and the publisher then writes the member records before the workspace record. Publication starts without an approval step, so publish the GitHub release only when the members are ready.
5. The public verification job installs the published workspace and its members in a fresh consumer.

A publication resumed after an interruption reuses records that already match the plan's source and versions.

### Which credential does GitHub need?

Set `QVR_ATPROTO_APP_PASSWORD` as a secret in the `package-index` environment using a dedicated app password for `quivers.dev`. Configure the environment to permit only version tags. Only the publishing step receives the password. The Quivers reference explains [package publication and grants](https://quivers.dev/reference/qvr/packages/#publish-and-grant-a-name).

### How do I record where the packages come from?

[Provenance claims](https://quivers.dev/reference/qvr/packages/#splits-and-merges) record which published packages the members come from. They name published releases, so write them after the release is verified. `derive` drafts a claim and lists the symbols that it cannot pair, and those must be paired or dropped by hand before the claim is published. The two commands below draft the claims for the members that come from `response_models` and for `clocks`, which comes from `timecourse`.

```sh
qvr provenance derive --from @aaronstevenwhite.io/response_models@0.1.0 \
  --to @quivers.dev/convolution@0.1.0 --to @quivers.dev/observation@0.1.0 \
  --to @quivers.dev/chronometry@0.1.0 \
  --to @quivers.dev/electrophysiology@0.1.0 --to @quivers.dev/eeg@0.1.0 \
  --to @quivers.dev/meg@0.1.0 --to @quivers.dev/fmri@0.1.0 --draft response-models.json
qvr provenance derive --from @aaronstevenwhite.io/timecourse@0.1.0 \
  --to @quivers.dev/clocks@0.1.0 --draft clocks.json
```

Publish each completed draft with `qvr provenance publish FILE`. The account that published the sources then runs the `qvr provenance endorse` command that `publish` prints.

The workspace claim rests on these two claims and on the succession of `timecourse`. Pass the URI of each with `--witness`, and name each member that has no source with `--new`. Check the result with `--dry-run` before writing it, as in the command below.

```sh
qvr provenance workspace --kind factored --from @aaronstevenwhite.io/parser_linking@0.1.0 \
  --to @quivers.dev/timeseries@0.1.0 --witness URI --new REL --dry-run
```

See the [workspace changelog](CHANGELOG.md) for changes shared by its members.

## License

The workspace is distributed under the MIT License. The [license file](LICENSE) names Julian Grove and Aaron Steven White as the copyright holders, and each member README links the license of that member.
