---
title: "Population models"
description: "Second-level models of how participants vary: precision-weighted summaries, model frequencies, and control of the false discovery rate."
---

An analysis of each participant gives an estimate, or a comparison of models, for that participant. A claim about people in general requires a further model, of how participants vary. This package provides models for that second step, along with a correction for testing many hypotheses.

- [`population.summary`](population/summary.qvr.md) combines estimates that differ in precision.
- [`population.frequencies`](population/frequencies.qvr.md) allows participants to differ in which model describes them.
- [`population.thresholds`](population/thresholds.qvr.md) controls the false discovery rate over a set of tests.

```qvr
export import population.summary
export import population.frequencies
export import population.thresholds
```

## Package references

- Benjamini, Y., & Hochberg, Y. (1995). Controlling the false discovery rate: A practical and powerful approach to multiple testing. *Journal of the Royal Statistical Society Series B: Statistical Methodology*, 57(1), 289–300. [doi:10.1111/j.2517-6161.1995.tb02031.x](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x)
  Cited in [`population.thresholds`](population/thresholds.qvr.md).
- Benjamini, Y., & Yekutieli, D. (2001). The control of the false discovery rate in multiple testing under dependency. *The Annals of Statistics*, 29(4), 1165–1188. [doi:10.1214/aos/1013699998](https://doi.org/10.1214/aos/1013699998)
  Cited in [`population.thresholds`](population/thresholds.qvr.md).
