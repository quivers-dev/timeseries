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
