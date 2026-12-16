# Reading

The package represents text regions, display contingencies, and the sequence
of fixations made while reading. The [fixation measures](reading/fixations.qvr.md)
derive first-pass and total durations from the recorded path. For a model of
the path itself, the [sequence scores](reading/sequences.qvr.md) combine a
choice among offered locations with a duration likelihood. The
[self-paced module](reading/selfpaced.qvr.md) derives a reveal clock from
the available durations.

Use [spillover and reader effects](reading/links.qvr.md) for segment-bound
lag predictors and marginal predictions for a new reader.

[SWIFT](reading/swift.qvr.md) gives the character processing field, target
selection and landing densities. It samples timed jumps and scores a
complete latent path through a terminal observation time.

The [E-Z Reader example](reading/examples/ez_reader.qvr.md) keeps the competing
lexical, integration, and motor events of one scanpath model together. Run its
five fixtures to check how those events affect fixation locations and times.

Install with `qvr add reading`.
