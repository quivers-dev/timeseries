# References

- The Extensible Data Format (XDF) specification defines collection times
  and signed offsets in `ClockOffset` chunks. The offset is added to the
  stream's timestamp. [XDF format specification](https://github.com/sccn/xdf/wiki/Specifications#clockoffset-chunk)
- The Layers acquisition lexicon defines per-stream offsets in nanoseconds
  and drift in parts per billion relative to the session master.
  [Layers acquisition stream](https://docs.layers.pub/lexicons/acquisition/#stream)
