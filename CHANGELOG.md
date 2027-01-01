# Changelog

All notable changes to this workspace are recorded here. The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and each package keeps its own changelog under [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.1.0] - 2027-01-01

### Added

- The workspace has twelve members: [`clocks`](packages/clocks/CHANGELOG.md), [`electrophysiology`](packages/electrophysiology/CHANGELOG.md), [`eeg`](packages/eeg/CHANGELOG.md), [`meg`](packages/meg/CHANGELOG.md), [`observation`](packages/observation/CHANGELOG.md), [`chronometry`](packages/chronometry/CHANGELOG.md), [`patterns`](packages/patterns/CHANGELOG.md), [`population`](packages/population/CHANGELOG.md), [`spatial`](packages/spatial/CHANGELOG.md), [`timecourse`](packages/timecourse/CHANGELOG.md), [`convolution`](packages/convolution/CHANGELOG.md) and [`fmri`](packages/fmri/CHANGELOG.md). `timecourse` is at 0.2.0, and every other member is at 0.1.0, its first release. Each link leads to the member's changelog, which records its interface.
- Every member requires Quivers 0.100 or later, and each manifest names a sibling dependency by publisher, workspace and member, as in `@did:plc:f5ikyd5ukm7tugfwrqb5mbpq/timeseries/clocks`.
- [`clocks`](packages/clocks/CHANGELOG.md) defines the signature `Timeline` of ordered times and the functor `Order`, which counts the failures of its law. Packages of other workspaces depend on `clocks` for both.
- The external client [`duration_support`](examples/duration_support/src/duration_support.qvr.md) under `examples/` imports `chronometry` and `clocks` by path.

### Changed

- **Breaking.** `timecourse` 0.2.0 changes the stream and mark types of 0.1.0, and its clock definitions and affine calibration are in `clocks`. A client of `timecourse` 0.1.0 adds `clocks` as a dependency and follows the migration notes in the [`timecourse` changelog](packages/timecourse/CHANGELOG.md). See [Lineage](#lineage).

## Lineage

- Pending, unreleased. Factored workspace derivation of `@quivers.dev/timeseries` 0.1.0 from `@aaronstevenwhite.io/parser_linking` 0.1.0. The claim cites the two package derivations and the succession below as witnesses, and it names `eeg`, `meg`, `patterns`, `population` and `spatial` as members with no source package. It is written once the first release of this workspace is verified, and no record exists yet.
- Pending, unreleased. Package derivation that splits `@aaronstevenwhite.io/parser_linking/response_models` 0.1.0 among `@quivers.dev/timeseries/convolution`, `observation`, `chronometry`, `electrophysiology` and `fmri`, each at 0.1.0. The fixation likelihood of `response_models` continues in `@aaronstevenwhite.io/process_models/reading` of the [Process models](https://github.com/aaronstevenwhite/process-models) workspace under a separate pending claim. The claim is written once the first release of this workspace is verified, and no record exists yet. Each of the five changelogs has the corresponding entry.
- Pending, unreleased. Package derivation of `@quivers.dev/timeseries/clocks` 0.1.0 from `@aaronstevenwhite.io/parser_linking/timecourse` 0.1.0, whose clock record, problems, finiteness check and affine calibration `clocks` holds. The claim is written once the first release of this workspace is verified, and no record exists yet. See the [`clocks`](packages/clocks/CHANGELOG.md#lineage) and [`timecourse`](packages/timecourse/CHANGELOG.md#lineage) entries.
- Pending, unreleased. Succession of `timecourse`, which moves from `@aaronstevenwhite.io/parser_linking/timecourse` to `@quivers.dev/timeseries/timecourse`. The last release under the first account is 0.1.0, republished by `quivers.dev` with identical content, and the first release that only `quivers.dev` publishes is 0.2.0. No record exists yet. See the [`timecourse`](packages/timecourse/CHANGELOG.md#lineage) entry.
