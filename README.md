# NextGenPB Lite
-----------  
Copyright (C) 2021-2025 Vincenzo Di Florio

Copyright (C) 2019-2025 Carlo de Falco

Copyright (C) 2020-2021 Martina Politi

This software is distributed under the terms
the terms of the GNU/GPL licence v3

# Overview
----------

**NextGenPB Lite** is a pip-installable, single-node build of **NextGenPB**, a high-performance solver for the linearized Poisson–Boltzmann equation (PBE) built on an adaptive octree mesh.
Compared to the full HPC build, **NextGenPB Lite** removes **MUMPS**, **Octave**, and **MPI**, using the **LIS** iterative solver and VTK (`.vtu`) output exclusively.

The equation solved is:


$$
-\mathrm{div} \left( \varepsilon_0 \varepsilon_r \nabla \varphi \right) + \kappa^2 \varphi = \rho^f
$$

on a rectangular domain.

# Installation
--------------

### Option 1: Pixi (No `sudo` / `apt` Required)

All C/C++ build and runtime dependencies (`cmake`, `ninja`, `cgal-cpp`, `libboost-devel`, `gmp`, `mpfr`, `tbb-devel`, `zlib`, compilers) are declared in [pyproject.toml](./pyproject.toml) from `conda-forge`:

```bash
pixi install
pixi run ngpb-lite --prmfile data/options.prm --pqrfile data/UNITSPHERE.pqr
```

To run the test suite inside Pixi:

```bash
pixi run -e dev test
```

### Option 2: System Packages + `pip install`

#### System Prerequisites (Ubuntu / Debian)

Building from source outside Pixi requires a C/C++17 toolchain, CMake, zlib, and NanoShaper's C++ dependencies (CGAL, Boost, GMP, MPFR, TBB):

```bash
sudo apt-get install -y \
  build-essential cmake zlib1g-dev \
  libcgal-dev libboost-thread-dev libboost-system-dev libboost-filesystem-dev \
  libgmp-dev libmpfr-dev libtbb-dev
```

`p4est` (built with `--disable-mpi`), `LIS` (built without MPI), and `NanoShaper` are downloaded and compiled automatically during `pip install`.

#### Pip Install

```bash
pip install .
```

# Usage
-------

### Command-Line Interface (`ngpb-lite`)

```bash
ngpb-lite --prmfile data/options.prm --pqrfile data/UNITSPHERE.pqr
```

### Python API

```python
from nextgenpb_lite import PBOptions, run

options = PBOptions(
    scale=2.0,
    ionic_strength=0.145,
    calc_energy=2,
    potential_map=1,
)
result = run("data/UNITSPHERE.pqr", options=options, omp_num_threads=1)
print("Polarization energy [kT]:", result.polarization_energy)
print("Direct ionic energy [kT]:", result.direct_ionic_energy)
print("Generated files:", result.output_files)
```

To solve the same structure with several sets of charges, prepare it once:

```python
from nextgenpb_lite import prepare

with prepare("data/UNITSPHERE.pqr", options=options) as system:
    for charges in ([1.0], [-1.0]):
        print(system.solve(charges).polarization_energy)
```

With `PBOptions(linear_solver="mixed")`, `system.solve_many(charge_sets)` solves all of them together, which
is faster than one by one. This solver iterates in single precision, but the residual is computed in double
precision and always ends below `tolerance`. The default solver is LIS, set up with `solver_options`.

`system.reload(options)` prepares it again after a change in the options or in the file with the molecule. It
is faster than a new `prepare`, as the surface is kept if the atoms and the surface parameters are the same.

# Documentation & Tutorials
---

Comprehensive installation instructions, examples, and usage guides are available here:

[NextGenPB Tutorial and Guide](https://vdiflorio.github.io/nextgenpb_tutorial/)

---

# Citation

If you use **NextGenPB** in your research, please cite the following article:

>Di Florio, V., Ansalone, P., Siryk, S. V., Decherchi, S., De Falco, C., & Rocchia, W. (2025). NextGenPB: An analytically-enabled super resolution tool for solving the Poisson-Boltzmann Equation featuring local (de) refinement. Computer Physics Communications, 109816.
