---
title: "Spatial models"
description: "Supports of voxels, surface vertices, or parcels with weighted neighbors, and Gaussian Markov priors under which neighbors have similar values."
---

Measurements at nearby locations in the brain tend to be similar, and a model can use this to estimate a map from noisy data. This package describes a set of locations and which of them are neighbors, and it constructs priors under which neighbors have similar values.

[`spatial.support`](spatial/support.qvr.md) represents the locations and averages over regions, and [`spatial.priors`](spatial/priors.qvr.md) gives the precision matrices of three priors.

```qvr
export import spatial.support
export import spatial.priors
```
