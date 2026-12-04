# mf52-tire-model

A lightweight C library implementing the Magic Formula 5.2 (MF5.2) tire model
for vehicle dynamics simulation.

> **Status:** work in progress. The goal is a complete MF5.2 implementation;
> currently only the transient slip part is available.

## Features

- [x] Effective rolling radius
- [x] Load- and camber-dependent relaxation lengths
- [x] Transient tire deformation (ODE) for longitudinal and lateral direction
- [x] Transient slip ratio and slip angle
- [ ] Steady-state forces and moments (Fx, Fy, Mx, My, Mz)
- [ ] Combined slip

## Build

Requires a C99 compiler and `make`.

```sh
make
```

This builds the shared library `bin/libmf52.so` (`.dylib` on macOS, `.dll` on Windows).

## Usage

| Function | Purpose |
|---|---|
| `deformation_dyn` | Derivatives of the tire deformation states, for use with an ODE solver |
| `calc_slipstates` | Slip ratio and slip angle from the current deformation states |

State vector `s`: `[u, v]` (longitudinal and lateral deformation)

Input vector `w`: `[Fz, Vx, Vy, gamma, omega]` (vertical load, wheel velocities,
camber angle, wheel angular velocity)

## License

MIT, see [LICENSE](LICENSE).
