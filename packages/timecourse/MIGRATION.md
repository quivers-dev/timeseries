# Migration from timecourse 0.1.0

This guide maps the symbols of `timecourse` 0.1.0, [released with
parser-linking](https://github.com/aaronstevenwhite/parser-linking/tree/v0.1.0/packages/timecourse),
to those of `timecourse` 0.2.0 and `clocks` 0.1.0. The edits follow from one
change: the clock on which an entry lies and the clock on which its evidence
becomes available are now type arguments. To convert a program,

1. declare a family for each metric domain and one for each evidence domain;
2. construct each clock from a `clocks.Run` and a number of seconds per unit;
3. replace each mark's integer `available` position `k` with
   `clocks.Tick[V](k)`, which makes the mark a `Mark[A, V]`; and
4. construct each `Stream[P, C, s]` from its clock, extent, and entries, with
   `P` set to `Mark[A, V]` if the payload carries evidence.

`through` then takes a `Tick[V]`, and `admissible` takes a
`clocks.grids.Placement[V, C]`.

| 0.1.0 symbol | 0.2.0 or clocks 0.1.0 symbol | Change |
|---|---|---|
| `Support`, `Point`, `Interval`, `Sampled` | Same names in `timecourse` | Unchanged |
| `Clock` | `clocks.Clock[C](Metric)`, `clocks.metric`, and `clocks.Run` | The record is superseded by a nominal domain, a run, and a number of seconds per unit. |
| `Mark[A]` | `timecourse.Mark[A, V]` | `available` is a `clocks.Tick[V]`. |
| `Timed[A](s)`, `Event`, `Held`, `Sample` | `timecourse.Timed[P](s)` and the same constructors | The payload is `P`, which may be a mark. |
| `Stream[A, s]` | `timecourse.Stream[P, C, s]` | Use `Stream(clock, extent, entries)` or the exported accessors. |
| `Problem` | `timecourse.Problem` and `clocks.Problem` | Stream validation can wrap a clock failure in `TimeProblem`. |
| `WrongClock` | `clocks.WrongRun` | The domain is typed and run compatibility is checked at runtime. |
| `InvalidClockMap` | `clocks.InvalidClockMap` | The constructor belongs to the clock problems. |
| `InvalidTime` | `timecourse.InvalidTime` and `clocks.InvalidTime` | Choose the constructor according to the operation's result type. |
| `InvalidInterval`, `NonIncreasingSamples`, `MissingAnchor`, `InvalidAllocation` | Same names in `timecourse` | The `Problem` family also includes extent and evidence failures. |
| `same_clock` | `clocks.same_run` | Compares runs across domains. `clocks.same_metric` also checks the units of clocks in one domain. |
| `finite` | `clocks.finite` | The finite-value check is unchanged. |
| `validate`, `convert` | Same names in `timecourse` | Validation checks the extent. Conversion takes a `clocks.maps.ClockMap` and maps the extent. |
| `through`, `map_values` | Same names in `timecourse` | Evidence cuts use `Tick[V]`. Use `map_payload` to transform arbitrary payloads. |
| `Affine` | `clocks.maps.ClockMap` and `clocks.maps.affine` | Use the checked affine constructor with source and target clocks. |
| `hold` | `timecourse.series.hold` | Pass an end time, or call `held` to use the declared extent. |
| `alignment.Anchor`, `alignment.Allocated` | Same names in `timecourse.alignment` | Unchanged |
| `alignment.place`, `alignment.amplitudes` | Same names in `timecourse.alignment` | Provide the metric and evidence domains as type arguments where necessary. |
| `layers.Problem`, `layers.Projection` | Same names in `timecourse.layers` | Unchanged |
| `layers.equally` | `timecourse.layers.equally` | The arguments, result, and behavior are unchanged. The implementation calls `clocks.finite`. |

See [clock placement](../clocks/clocks/grids.qvr.md) for mapping evidence
ticks and [timecourse](timecourse.qvr.md) for checked stream examples.
