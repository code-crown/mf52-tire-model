# mf52-tire-model

![Language](https://img.shields.io/badge/Language-C99-blue)
![License](https://img.shields.io/badge/License-MIT-green)

A lightweight C library for the Magic Formula 5.2 (MF5.2) tire model.

> [!NOTE]
> This project is a work in progress. Currently, only the transient slip part is available.

<br>

## Features

- Effective rolling radius
- Load- and camber-dependent relaxation lengths
- Transient tire deformation in longitudinal and lateral direction
- Transient slip ratio and slip angle

<br>

## Getting Started

### Prerequisites

- C99 compiler (the Makefile uses `gcc`)
- `make`

### Build

```sh
git clone https://github.com/code-crown/mf52-tire-model.git
cd mf52-tire-model
make
```

The shared library is written to `bin/` (`.so`, `.dylib` or `.dll`, depending on the platform).

<br>

## Usage

```c
#include "mf52.h"

param p = { 0 };  /* Set all tire parameters before use */

double s[2] = { 0.0, 0.0 };  /* Deformation states: u, v */
double ds[2];                /* State derivatives */

/* Inputs: Fz, Vx, Vy, gamma, omega */
double w[5] = { 4000.0, 20.0, 0.5, 0.0, 65.0 };

/* Pass this function to your ODE solver */
deformation_dyn(0.0, s, ds, w, &p);

slip_states slip = calc_slipstates(s, w, &p);
```

<br>

## API

| Function | Description |
|:---|:---|
| `deformation_dyn` | Computes the derivatives of the deformation states |
| `calc_slipstates` | Computes slip ratio and slip angle from the deformation states |

<br>

## Roadmap

- [x] Transient slip
- [ ] Steady-state forces and moments
- [ ] Combined slip

<br>

## Contributing

Issues and pull requests are welcome.

<br>

## License

Distributed under the MIT License. See [LICENSE](LICENSE) for details.