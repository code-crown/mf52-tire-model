# mf52-tire-model

![Language](https://img.shields.io/badge/Language-C99-blue)
![License](https://img.shields.io/badge/License-MIT-green)

A lightweight C library implementing the transient slip dynamics of the Magic Formula 5.2 (MF5.2) tire model.

> [!NOTE]
> This project is a work in progress. It currently provides transient longitudinal and lateral tire dynamics only; steady-state force and moment calculations are not implemented yet.

## Features

- Effective rolling radius calculation
- Load- and camber-dependent relaxation lengths
- Transient longitudinal tire deformation
- Transient lateral tire deformation
- Longitudinal slip and slip-angle calculation
- C99 implementation with a small public API
- Cross-platform shared-library build for Linux, macOS, and Windows

## Getting Started

### Prerequisites

- C99-compatible compiler
- `make` or `mingw32-make`
- An ODE solver submodule for building the example programs

Clone the repository with submodules:

```sh
git clone --recurse-submodules https://github.com/code-crown/mf52-tire-model.git
cd mf52-tire-model
```

If you already cloned the repository, initialize the submodule with:

```sh
git submodule update --init --recursive
```

### Build

Build the shared library:

```sh
make
```

The Makefile builds `bin/libmf52.so` on Linux, `bin/libmf52.dylib` on macOS, or `bin/libmf52.dll` on Windows.

Remove generated build artifacts:

```sh
make clean
```

## Examples

The repository includes examples that simulate all four wheels using a Michelin 225/45 R18 parameter set.

Build and run the slip example:

```sh
make slip
./bin/slip
```

Build and run the simulation example:

```sh
make sim
./bin/sim
```

The example programs use the `ode-solver` submodule and are linked against `libmf52`.

## Usage

```c
#include "mf52.h"

param p = { 0 };  /* Set all tire parameters before use */

double s[2] = { 0.0, 0.0 };  /* Deformation states: u, nu */
double ds[2];                /* State derivatives */

/* w = { Fz, Vx, Vy, gamma, omega } */
double w[5] = { 4000.0, 20.0, 0.5, 0.0, 65.0 };

/* Pass deformation_dyn to an ODE solver */
deformation_dyn(0.0, s, ds, w, &p);

slip_states slip = calc_slipstates(s, w, &p);
```

## API

The public declarations are available in [`src/mf52.h`](src/mf52.h).

| Type | Description |
|:---|:---|
| `param` | Tire dimensions, vertical behavior, relaxation-length coefficients, and scaling factors |
| `relax_len` | Longitudinal and lateral relaxation lengths |
| `slip_states` | Calculated longitudinal slip and slip angle |

| Function | Description |
|:---|:---|
| `deformation_dyn` | Computes derivatives of the longitudinal and lateral deformation states |
| `calc_slipstates` | Computes transient longitudinal slip and slip angle from the deformation states |

## Project Structure

```text
src/
├── mf52.h  Public types and function declarations
└── mf52.c  MF5.2 transient slip implementation

examples/
├── slip.c  Four-wheel slip-state example
├── sim.c   Four-wheel simulation example
└── external/
    └── ode-solver/  ODE solver submodule

Makefile    Shared-library and example build rules
```

## Roadmap

- [x] Effective rolling radius
- [x] Load- and camber-dependent relaxation lengths
- [x] Transient slip states
- [ ] Steady-state longitudinal force
- [ ] Steady-state lateral force
- [ ] Aligning moment
- [ ] Combined slip

## Contributing

Issues and pull requests are welcome. Please keep changes focused and include example coverage for new tire-model behavior where practical.

## License

Distributed under the MIT License. See [`LICENSE`](LICENSE) for details.
