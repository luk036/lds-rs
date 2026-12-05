# 🤏 lds-rs - Low-Discrepancy Sequence Generator in Rust

[![Crates.io](https://img.shields.io/crates/v/lds-rs.svg)](https://crates.io/crates/lds-rs)
[![Docs.rs](https://docs.rs/lds-rs/badge.svg)](https://docs.rs/lds-rs)
[![CI](https://github.com/luk036/lds-rs/workflows/CI/badge.svg)](https://github.com/luk036/lds-rs/actions)
[![codecov](https://codecov.io/gh/luk036/lds-rs/branch/master/graph/badge.svg?token=wu6Alzj2TF)](https://codecov.io/gh/luk036/lds-rs)


## Overview

This library provides a set of low-discrepancy sequence generators that create sequences of numbers that are more evenly distributed than random numbers. These sequences are particularly useful in various fields such as computer graphics, numerical integration, and Monte Carlo simulations.

All sequence generators are thread-safe, using atomic operations for internal state management, making them safe to use in concurrent environments.

## Features

- **van der Corput sequence**: Base implementation for 1D sequences
- **Halton sequence**: 2D and N-dimensional sequences using different bases
- **Geometric sequences**:
  - `Circle`: Points on the unit circle
  - `Disk`: Points in the unit disk
  - `Sphere`: Points on the unit sphere
  - `Sphere3Hopf`: Points on the 3-sphere using Hopf fibration
- **N-dimensional spheres**:
  - `Sphere3`: Points on 3-sphere (4D)
  - `SphereN`: Points on n-sphere for arbitrary dimensions
  - `SphereWrapper`: Adapts `Sphere` to the `SphereGen` interface
- **Batch generation**: `SphereGen::pop_batch` / `pop_batch_into` generate many
  points into a flat row-major buffer, and `SphereGen::dim` reports the point size
- **Integer sequences**: Integer versions of van der Corput and Halton sequences
- **Thread-safe**: All generators use atomic operations for safe concurrent access
- **Prime table**: First 1000 prime numbers for use as sequence bases, exposed via
  `PRIME_TABLE` and `dummy(index)`
- **CLI and logging**: An `ldsgen` binary plus file/`log`/`tracing` logging helpers

## Installation

Add this to your `Cargo.toml`:

```toml
[dependencies]
lds-rs = "0.1.0"
```

## Usage

### Basic van der Corput Sequence

```rust
use lds_rs::VdCorput;

let mut vgen = VdCorput::new(2);
vgen.reseed(0);
println!("First value: {}", vgen.pop()); // 0.5
println!("Second value: {}", vgen.pop()); // 0.25
```

### 2D Halton Sequence

```rust
use lds_rs::Halton;

let mut hgen = Halton::new([2, 3]);
hgen.reseed(0);
let point = hgen.pop();
println!("Point: {:?}", point); // [0.5, 0.3333333333333333]
```

### Points on a Sphere

```rust
use lds_rs::Sphere;

let mut sgen = Sphere::new([2, 3]);
sgen.reseed(0);
let point = sgen.pop();
println!("Sphere point: {:?}", point); // Point on unit sphere
```

### N-Dimensional Spheres

```rust
use lds_rs::sphere_n::{Sphere3, SphereN, SphereGen};

// 3-sphere (4D)
let mut sgen3 = Sphere3::new(&[2, 3, 5]);
sgen3.reseed(0);
let point3 = sgen3.pop();
println!("3-sphere point: {:?}", point3); // 4D point on unit 3-sphere

// n-sphere (5D)
let mut sgen_n = SphereN::new(&[2, 3, 5, 7]);
sgen_n.reseed(0);
let point_n = sgen_n.pop();
println!("n-sphere point: {:?}", point_n); // 5D point on unit 4-sphere
```

The sphere generators use thread-safe lazy initialization and caching for optimal performance in concurrent environments.

### Batch Generation

`SphereGen` exposes a fixed-stride batch API equivalent to the C++ `pop_batch`
overloads:

```rust
use lds_rs::sphere_n::{Sphere3, SphereGen};

let mut sgen = Sphere3::new(&[2, 3, 5]);
sgen.reseed(0);

// Allocate a fresh row-major buffer: n * dim() values.
let points = sgen.pop_batch(10);
assert_eq!(points.len(), 10 * sgen.dim());

// Or fill a caller-provided buffer (avoids an allocation).
let mut buffer = vec![0.0; 10 * Sphere3::dim()];
sgen.pop_batch_into(10, &mut buffer);
```

`Sphere3` also provides `pop_array()`, which returns `[f64; 4]` without a heap
allocation.

### Integer Sequences

```rust
use lds_rs::ilds::{VdCorput, Halton};

// Integer van der Corput
let mut ivdc = VdCorput::new(2, 10);
ivdc.reseed(0);
println!("Integer value: {}", ivdc.pop()); // 512

// Integer Halton
let mut ihalton = Halton::new([2, 3], [11, 7]);
ihalton.reseed(0);
let int_point = ihalton.pop();
println!("Integer point: {:?}", int_point); // [1024, 729]
```

### Thread-safe Usage

Generators are `Send + Sync`, so they can be moved into threads:

```rust
use std::thread;
use lds_rs::Halton;

let mut handles = vec![];

for _ in 0..4 {
    let handle = thread::spawn(move || {
        // Each thread has its own generator
        let mut halton = Halton::new([2, 3]);
        halton.reseed(0);
        let point = halton.pop();
        println!("Thread point: {:?}", point);
    });
    handles.push(handle);
}

for handle in handles {
    handle.join().unwrap();
}
```

## API Reference

### Core Types

- `VdCorput`: van der Corput sequence generator (thread-safe)
- `Halton`: 2D Halton sequence generator (thread-safe)
- `Circle`: Unit circle sequence generator (thread-safe)
- `Disk`: Unit disk sequence generator (thread-safe)
- `Sphere`: Unit sphere sequence generator (thread-safe)
- `Sphere3Hopf`: 3-sphere sequence generator using Hopf coordinates (thread-safe)
- `HaltonN`: N-dimensional Halton sequence generator (thread-safe)

### N-Dimensional Sphere Types (in `sphere_n` module)

- `sphere_n::SphereGen`: Thread-safe trait for sphere generators (`pop`, `reseed`,
  `dim`, `pop_batch`, `pop_batch_into`)
- `sphere_n::Sphere3`: Thread-safe 3-sphere (4D) sequence generator
- `sphere_n::SphereN`: Thread-safe N-sphere sequence generator for arbitrary dimensions
- `sphere_n::SphereWrapper`: Adapts `Sphere` to the `SphereGen` interface
- `sphere_n::linspace`, `sphere_n::simple_interp`, `sphere_n::get_tp`: Interpolation
  helpers shared with the C++ implementation
- `sphere_n::X`, `NEG_COSINE`, `SINE`, `F2`: Precomputed sphere mapping tables

### Integer Types (in `ilds` module)

- `ilds::VdCorput`: Integer van der Corput sequence generator (thread-safe)
- `ilds::Halton`: Integer 2D Halton sequence generator (thread-safe)

### Constants

- `TWO_PI`: Constant for 2π
- `MAX_DIGITS` / `MAX_REVERSE_BITS`: Maximum number of reversed digits (64)
- `MAPPING_FACTOR`: Factor for mapping `[0, 1]` onto `[-1, 1]`
- `PRIME_TABLE`: First 1000 prime numbers
- `sphere_n::TABLE_SIZE`: Number of interpolation points (300)
- `sphere_n::PI` / `sphere_n::HALF_PI`: Shared π constants
- `ilds::DEFAULT_SCALE`: Default integer van der Corput scale (10)

## Command-line Tool

The crate ships an `ldsgen` binary mirroring the C++ `LdsGen` standalone target:

```bash
cargo run --bin ldsgen -- --sequence vdc --count 5 --base 2
cargo run --bin ldsgen -- --sequence sphere --count 3
cargo run --bin ldsgen -- --help
```

Supported sequences are `vdc`, `halton`, `circle`, `disk`, and `sphere`. Pass
`--logger` to append progress messages to `ldsgen.log`.

## Logging

`lds_rs::logger` provides the same file-based logging as the C++ helper:

```rust
use lds_rs::logger::log_to_file;

log_to_file("generated 1000 points").unwrap();
```

With the `env_logger` feature, `logger::log_with_log` forwards to the `log`
facade; with the `tracing` feature, `logger::log_with_tracing` forwards to
`tracing`.

## Examples

See the [examples](examples/) directory for more usage examples.

## Testing

Run the tests with:

```bash
cargo test
```

## 📜 License

Licensed under the [MIT license](LICENSE-MIT) (see http://opensource.org/licenses/MIT).

## 🤝 Contribution

Contributions are welcome! See [CONTRIBUTING.md](CONTRIBUTING.md).
