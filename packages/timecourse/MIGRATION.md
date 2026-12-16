# Migration from timecourse 0.1.0

The source of this concordance is the `timecourse` package in parser-linking
commit `0bd7cb77621116ded5a517a7471ad67082e7e4b9`. With the 0.2.0 API,
declare one nominal family for each metric domain and one for each evidence
domain. Construct a clock using a `clocks.Run` and seconds per unit. A
prefix report at position `k` becomes a `Mark[A, V]` whose `available` field
is `clocks.Tick[V](k)`.

Construct `Stream[P, C, s]` with the clock, extent, and list of timed
entries. If the payload bears evidence, set `P` to `Mark[A, V]`. Pass the
appropriate `Tick[V]` to `through` and use `clocks.grids.Placement[V, C]`
for `admissible`.

| 0.1.0 symbol | 0.2.0 or clocks 0.1.0 symbol | Change |
|---|---|---|
| `Support`, `Point`, `Interval`, `Sampled` | Same names in `timecourse` | Unchanged |
| `Clock` | `clocks.Clock[C](Scale)` and `clocks.Run` | The record is superseded by a nominal domain, run, and scale. |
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
