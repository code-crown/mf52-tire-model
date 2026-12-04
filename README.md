<div align="center">

# mf52-tire-model

**A lightweight C library for the Magic Formula 5.2 tire model**

![Language](https://img.shields.io/badge/language-C99-blue)
![License](https://img.shields.io/badge/license-MIT-green)
![Status](https://img.shields.io/badge/status-work_in_progress-orange)

[Features](#features) • [Build](#build) • [Usage](#usage) • [License](#license)

</div>

<br>

> [!NOTE]
> The goal is a complete MF5.2 implementation.
> Currently, only the transient slip part is available.

<br>

## Features

| Feature | Status |
|:---|:---:|
| Effective rolling radius | Available |
| Load- and camber-dependent relaxation lengths | Available |
| Transient tire deformation (longitudinal and lateral) | Available |
| Transient slip ratio and slip angle | Available |
| Steady-state forces and moments | Planned |
| Combined slip | Planned |

<br>

---

## Build

**Requirements:** a C99 compiler and `make`

```sh
git clone https://github.com/code-crown/mf52-tire-model.git
cd mf52-tire-model
make
```

The shared library is written to `bin/`:

| Platform | Output |
|:---|:---|
| Linux | `libmf52.so` |
| macOS | `libmf52.dylib` |
| Windows | `libmf52.dll` |

<br>

---

## Usage

```c
#include "mf52.h"
```

### Functions

| Function | Purpose |
|:---|:---|
| `deformation_dyn` | Derivatives of the deformation states, for use with an ODE solver |
| `calc_slipstates` | Slip ratio and slip angle from the current deformation states |

### State vector `s`

| Index | Symbol | Description |
|:---:|:---:|:---|
| 0 | `u` | Longitudinal deformation |
| 1 | `v` | Lateral deformation |

### Input vector `w`

| Index | Symbol | Description |
|:---:|:---:|:---|
| 0 | `Fz` | Vertical load |
| 1 | `Vx` | Longitudinal wheel velocity |
| 2 | `Vy` | Lateral wheel velocity |
| 3 | `gamma` | Camber angle |
| 4 | `omega` | Wheel angular velocity |

<br>

---

## License

Released under the [MIT License](LICENSE).