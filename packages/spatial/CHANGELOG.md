# Changelog

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.1.0] - Unreleased

### Added

- `spatial.support` defines volume, surface, and parcel supports with weighted neighbor edges, validates the edges, and averages measurements over regions.
- `spatial.priors` constructs the weighted graph Laplacian, the intrinsic and proper conditional autoregressive precisions, and a mass-weighted precision from a shifted graph Laplacian.
