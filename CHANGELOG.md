# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- Ported the remaining functionality of the sibling C++ `lds-gen-cpp` project:
  - `SphereGen::dim`, `pop_batch`, and `pop_batch_into` for batched sphere
    generation, matching the C++ `pop_batch` overloads.
  - `SphereWrapper`, adapting `Sphere` to the `SphereGen` interface.
  - `Sphere3::pop_array` for heap-free 4D point generation.
  - Public `sphere_n::linspace`, `sphere_n::simple_interp`, and
    `sphere_n::get_tp` helpers, plus public `X`, `NEG_COSINE`, `SINE`, and `F2`
    tables and `TABLE_SIZE` / `PI` / `HALF_PI` constants.
  - `dummy(index)` prime-table helper and `MAX_REVERSE_BITS`, `MAPPING_FACTOR`,
    and `ilds::DEFAULT_SCALE` constants.
  - `lds_rs::logger` with file logging (`log_to_file`) and optional `log` /
    `tracing` forwarding.
  - An `ldsgen` command-line binary mirroring the C++ standalone tool.
- Batch-generation benchmarks in `examples/bench_all.rs`.
