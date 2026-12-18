<div align="center">

# mf52-tire-model

**A lightweight C implementation of the Magic Formula 5.2 tire model**

Transient slip, combined-slip forces and torques, and a reader for `.tir` files.

![Language](https://img.shields.io/badge/C99-257de0?style=flat-square)
![License](https://img.shields.io/badge/License-MIT-257de0?style=flat-square)
![Platforms](https://img.shields.io/badge/Linux%20%7C%20macOS%20%7C%20Windows-59636e?style=flat-square)

[Quick start](#quick-start) &nbsp;&middot;&nbsp;
[Model](#model) &nbsp;&middot;&nbsp;
[API](#api) &nbsp;&middot;&nbsp;
[Validation](#validation) &nbsp;&middot;&nbsp;
[Roadmap](#roadmap)

<br>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/characteristics-dark.svg">
  <img src="docs/characteristics-light.svg" alt="Longitudinal force, lateral force and aligning torque over slip at three wheel loads" width="100%">
</picture>

<sub>Pure-slip characteristics of the included 225/45 R18 parameter set, zero camber, computed with this library.</sub>

</div>

## Overview

The Magic Formula describes how a tire turns slip into force. This library takes the motion of a single wheel and returns the forces and torques acting in its contact patch.

- **Complete steady-state output:** $F_x$, $F_y$, $M_x$, $M_y$ and $M_z$ under combined slip
- **Transient behavior:** first-order tire deformation with load- and camber-dependent relaxation lengths
- **One call or many:** use `calc_tire` for everything, or call each force and torque function on its own
- **Parameter files:** read MF5.2 `.tir` files in CarMaker format with `read_tir`
- **Small and solver-independent:** plain C99, no dependencies beyond the standard library

## Quick start

```sh
git clone --recurse-submodules https://github.com/code-crown/mf52-tire-model.git
cd mf52-tire-model
make
```

This builds the shared library in `bin/`. You need a C99 compiler and `make` (or `mingw32-make`).

The following program simulates one tire for half a second:

```c
#include <stdio.h>
#include "mf52.h"
#include "tirreader.h"

int main(void) {
    mf52_param p;
    if (read_tir("examples/tires/MF52_22545R18.tir", &p) < 0) return 1;

    double w[5] = { 4000.0, 20.0, 0.5, 0.0, 61.5 };  // fz, vx, vy, gamma, omega
    double s[2] = { 0.0, 0.0 };                      // tire deformation u, nu
    double ds[2];
    double dt = 0.001;

    // explicit Euler for brevity, any ODE solver works
    for (int i = 0; i < 500; i++) {
        deformation_dyn(i * dt, s, ds, w, &p);
        s[0] += dt * ds[0];
        s[1] += dt * ds[1];
    }

    slip_states sst  = calc_slipstates(s, w, &p);
    tire_output tire = calc_tire(w, sst, &p);

    printf("Fx = %.1f N, Fy = %.1f N, Mz = %.1f Nm\n", tire.fx, tire.fy, tire.mz);
    return 0;
}
```

## Model

```mermaid
flowchart LR
    W["Wheel state<br>Fz, Vx, Vy, camber, omega"] --> D["Tire deformation<br>u, nu"]
    D --> S["Slip states<br>kappa, alpha"]
    S --> P["Pure slip<br>Fx0, Fy0"]
    P --> C["Combined slip<br>Fx, Fy"]
    C --> M["Torques<br>Mx, My, Mz"]
```

At its core is the Magic Formula, which shapes every force curve with only four factors:

$$
Y(x) = D \sin\left( C \arctan\left( Bx - E \left( Bx - \arctan(Bx) \right) \right) \right)
$$

| Factor | Meaning | Effect on the curve |
|:---:|:---|:---|
| $B$ | Stiffness | Slope at the origin, together with $C$ and $D$ |
| $C$ | Shape | Overall form of the curve |
| $D$ | Peak | Maximum force |
| $E$ | Curvature | Behavior around the peak |

### Inputs

| Index | Symbol | Description | Unit |
|:---:|:---:|:---|:---:|
| `w[0]` | $F_z$ | Vertical wheel load | N |
| `w[1]` | $V_x$ | Longitudinal velocity | m/s |
| `w[2]` | $V_y$ | Lateral velocity | m/s |
| `w[3]` | $\gamma$ | Camber angle | rad |
| `w[4]` | $\Omega$ | Wheel angular velocity | rad/s |

All quantities use SI units and the TYDEX W-axis system. Load, slip and camber are limited to the valid range given in the `.tir` file.

## API

All declarations are in [`src/mf52.h`](src/mf52.h), the file reader is the header-only [`src/tirreader.h`](src/tirreader.h).

**Complete tire**

| Function | Returns |
|:---|:---|
| `calc_tire` | $F_x$, $F_y$, $M_x$, $M_y$ and $M_z$ under combined slip |

**Transient slip**

| Function | Returns |
|:---|:---|
| `deformation_dyn` | Derivatives of the tire deformation, to be passed to an ODE solver |
| `calc_slipstates` | Longitudinal slip $\kappa$ and slip angle $\alpha$ |

**Individual forces and torques**

| Function | Returns | Slip condition |
|:---|:---:|:---:|
| `calc_pure_long_force` | $F_{x0}$ | pure |
| `calc_pure_lat_force` | $F_{y0}$ | pure |
| `calc_pure_aligning_trq` | $M_{z0}$ | pure |
| `calc_combined_long_force` | $F_x$ | combined |
| `calc_combined_lat_force` | $F_y$ | combined |
| `calc_combined_aligning_trq` | $M_z$ | combined |
| `calc_overturning_moment` | $M_x$ | both |
| `calc_rolling_resistance` | $M_y$ | both |

**Parameters**

| Function | Returns |
|:---|:---|
| `read_tir` | Number of parameters read, or a negative value on error |

## Example

[`examples/sim.c`](examples/sim.c) simulates all four wheels of a vehicle through a lane change and writes the results to `examples/out/output.csv`.

```sh
make sim
./bin/sim
```

> [!NOTE]
> The measurement file used by this example is not part of the repository. To run it, provide your own recording in the column layout defined in [`examples/include/csvio.h`](examples/include/csvio.h).

## Validation

The equations were checked against the MF-Tyre 5.2 equation manual. Comparison with vehicle data is still in progress.

| Quantity | Status |
|:---|:---|
| $F_y$ | Plausible in a lane change, front axle overestimated with the current input data |
| $F_x$ and combined slip | Not validated yet, requires measured wheel speeds |
| $M_x$, $M_y$, $M_z$ | Not validated yet, no reference data |

## Project structure

```text
mf52-tire-model
├── src
│   ├── mf52.h            Public types and functions
│   ├── mf52.c            Tire model
│   └── tirreader.h       Reader for .tir files
├── examples
│   ├── sim.c             Four-wheel simulation
│   ├── include           CSV input
│   ├── tires             Example parameter set
│   └── external          ODE solver (submodule)
├── docs                  Figures
└── Makefile
```

## Roadmap

- [x] Effective rolling radius and relaxation lengths
- [x] Transient slip states
- [x] Forces and aligning torque under pure slip
- [x] Forces and aligning torque under combined slip
- [x] Overturning and rolling resistance torque
- [ ] Gyroscopic couple
- [ ] Comparison with an established MF5.2 implementation
- [ ] Validation with measured wheel loads and wheel speeds

## Contributing

Issues and pull requests are welcome. Please keep changes focused and include an example for new tire-model behavior where practical.

## License

Released under the [MIT License](LICENSE).
