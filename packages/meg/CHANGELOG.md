# Changelog

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.1.0] - Unreleased

### Added

- Pair a precomputed lead field with a map from raw sensors to channels, and project source currents with or without that map.
- Compute the field of a current dipole in an unbounded medium and outside a spherically symmetric conductor, and assemble lead fields for coils given by points, normals, and weights.
- Separate internal and external signal spaces by a joint fit of two harmonic bases, and reject waveforms that the internal part shares with a reference.
