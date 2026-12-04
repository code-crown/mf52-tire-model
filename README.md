# mf52-tire-model

![language](https://img.shields.io/badge/language-C99-blue)
![license](https://img.shields.io/badge/license-MIT-green)

a lightweight C library for the magic formula 5.2 (MF5.2) tire model.

> [!note]
> this project is a work in progress. currently, only the transient slip part is available.

<br>

## features

- effective rolling radius
- load- and camber-dependent relaxation lengths
- transient tire deformation in longitudinal and lateral direction
- transient slip ratio and slip angle

<br>

## getting started

### prerequisites

- C99 compiler (the makefile uses `gcc`)
- `make`

### build

```sh
git clone https://github.com/code-crown/mf52-tire-model.git
cd mf52-tire-model
make
```

the shared library is written to `bin/` (`.so`, `.dylib` or `.dll`, depending on the platform).

<br>

## usage

```c
#include "mf52.h"

param p = { 0 };  /* set all tire parameters before use */

double s[2] = { 0.0, 0.0 };  /* deformation states: u, v */
double ds[2];                /* state derivatives */

/* inputs: fz, vx, vy, gamma, omega */
double w[5] = { 4000.0, 20.0, 0.5, 0.0, 65.0 };

/* pass this function to your ode solver */
deformation_dyn(0.0, s, ds, w, &p);

slip_states slip = calc_slipstates(s, w, &p);
```

<br>

## api

| function | description |
|:---|:---|
| `deformation_dyn` | computes the derivatives of the deformation states |
| `calc_slipstates` | computes slip ratio and slip angle from the deformation states |

<br>

## roadmap

- [x] transient slip
- [ ] steady-state forces and moments
- [ ] combined slip

<br>

## contributing

issues and pull requests are welcome.

<br>

## license

distributed under the mit license. see [license](LICENSE) for details.