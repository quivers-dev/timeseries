# Convolution

`convolution` evaluates lag bases against point events, held values, and recorded filters. It uses `clocks` for metric time and `timecourse` for typed streams and conditioning histories.

- [Lag bases and their integrals](convolution.qvr.md)
- [Encoding events and intervals](convolution/encode.qvr.md)
- [History-dependent amplitudes](convolution/adaptation.qvr.md)
- [Conditioning predictions](convolution/filters.qvr.md)
- [Linear responses over a named state axis](convolution/linear.qvr.md)

Run the closed-form tests with `qvr test packages/convolution` from the workspace root.
