---
title: "Spatial models"
description: "Supports of voxels, surface vertices, or parcels with weighted neighbors, and Gaussian Markov priors under which neighbors have similar values."
---

Measurements at nearby locations in the brain tend to be similar, and a model can use this fact when it estimates a map from noisy data. One way to do so is a Gaussian prior whose precision matrix couples each location only to its neighbors, which [Rue and Held (2005)](https://doi.org/10.1201/9780203492024) term a Gaussian Markov random field. This package represents a set of locations together with their neighbor relation, and it constructs the precision matrices of three such priors.

[`spatial.support`](spatial/support.qvr.md) defines the locations, their weighted edges and the averages over regions. [`spatial.priors`](spatial/priors.qvr.md) defines the graph Laplacian and the three precisions. This module re-exports both and defines nothing of its own.

```qvr
export import spatial.support
export import spatial.priors
```

## Package references

- Lindgren, F., Rue, H., & Lindström, J. (2011). An explicit link between Gaussian fields and Gaussian Markov random fields: The stochastic partial differential equation approach. *Journal of the Royal Statistical Society Series B: Statistical Methodology*, 73(4), 423–498. [doi:10.1111/j.1467-9868.2011.00777.x](https://doi.org/10.1111/j.1467-9868.2011.00777.x)
  Cited in [`spatial.priors`](spatial/priors.qvr.md).
- Rue, H., & Held, L. (2005). *Gaussian Markov random fields: Theory and applications*. Chapman and Hall/CRC. [doi:10.1201/9780203492024](https://doi.org/10.1201/9780203492024)
  Cited in [`spatial.priors`](spatial/priors.qvr.md).

### Software

- PyMC's [`ICAR`](https://www.pymc.io/projects/docs/en/stable/api/distributions/generated/pymc.ICAR.html) distribution uses the same quadratic form as `spatial.priors.icar_precision`, with unit weights.
