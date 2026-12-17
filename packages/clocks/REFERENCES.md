# References

- Siegel, A. F. (1982). Robust regression using repeated medians. *Biometrika*, 69(1), 242–244. [doi:10.1093/biomet/69.1.242](https://doi.org/10.1093/biomet/69.1.242)
  Cited in [`clocks.sync`](clocks/sync.qvr.md).

## Specifications

- *Extensible Data Format (XDF)*. Defines collection times and signed offsets in `ClockOffset` chunks, with the offset added to the stream's timestamps. [XDF format specification](https://github.com/sccn/xdf/wiki/Specifications#clockoffset-chunk)
  Cited in [`clocks.sync`](clocks/sync.qvr.md).
- *Layers acquisition lexicon*. Defines an offset in nanoseconds and a drift in parts per billion for each stream, relative to the session's clock. [Layers acquisition stream](https://docs.layers.pub/lexicons/acquisition/#stream)
  Cited in [`clocks.sync`](clocks/sync.qvr.md).
