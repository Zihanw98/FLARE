# FLARE

FLARE is a C++17 finite-volume hydrodynamics framework. A simulation combines the
framework in `src/` with a problem directory containing initial conditions,
compile-time settings, and a runtime parameter file. Cartesian problems support
one, two, or three dimensions; spherical geometry currently supports one dimension.

## Download

Clone the repository and enter its root directory:

```sh
git clone https://github.com/Zihanw98/FLARE.git
cd FLARE
```

If you use SSH authentication, the repository URL is
`git@github.com:Zihanw98/FLARE.git`. Access to the repository is required.
Choose a checkout path without spaces; the current Makefile assumes this.

## Requirements

- Git to obtain the source.
- GNU Make and a C++17 compiler with `std::filesystem` support. The default build
  uses GCC-compatible flags, including link-time optimization (`-flto`).
- Python 3, NumPy, Matplotlib, and Pillow only for the optional GIF visualization.
- Doxygen only for generating the HTML documentation.

The JSON headers used by the framework are included in `third_party/`; no separate
JSON library installation is needed. Python is not required to build or run FLARE.

## Run the KH_2D example

`tests/KH_2D` models a periodic Kelvin–Helmholtz double shear layer. The supplied
configuration uses a 200 × 200 Cartesian mesh on `[0, 1] × [0, 1]`, two ghost cells
per side, `gamma = 1.4`, PLM reconstruction with the MC limiter, the exact Riemann
solver, and RK2 time integration. It evolves to `t_end = 3.0` in code time units.

### Build and run inside the testcase directory

Starting from the repository root, enter the KH_2D testcase and run:

```sh
cd tests/KH_2D
make -j4
./flare
```

The testcase Makefile selects the local `user_config.h` and `user_problem.cpp`
automatically, so no `PROBLEM_DIR` argument is needed. It builds `./flare` and keeps
intermediate files in `.build/`. Running `./flare` without arguments reads the
local `parameters.txt` and writes output relative to this testcase directory.
The KH_2D Makefile uses a relative path to the framework, so this also works after
cloning the repository to a different location.

To select the smaller configuration while still in `tests/KH_2D`, run:

```sh
./flare -par parameters_fast.txt
```

Return to the repository root with `cd ../..` before using the commands below.

### Build and run from the repository root

Alternatively, build and run without entering the testcase directory:

```sh
make -j4 PROBLEM_DIR=tests/KH_2D
make PROBLEM_DIR=tests/KH_2D run
```

The first command builds `tests/KH_2D/flare` and keeps intermediate files in
`tests/KH_2D/.build/`. The `-j4` option runs four compilation jobs; it does not set
the number of simulation threads. The second command enters the problem directory
and runs `./flare -par parameters.txt` there.

Some other problem Makefiles contain an absolute include path from the machine
on which they were generated. The root commands above work independently of those
local paths.

For a smaller run, the repository also supplies a 96 × 96 configuration ending at
`t_end = 2.0`:

```sh
make PROBLEM_DIR=tests/KH_2D CONFIG=tests/KH_2D/parameters_fast.txt run
```

Without `-par`, FLARE reads `parameters.txt` in the current working directory.
Relative output paths are also resolved from the working directory. Repeated runs
with the same output directory and suffix overwrite matching snapshot files; use a
new `output_directory` or `output_suffix` to preserve an earlier run.

### Files to edit

| File | Purpose | Rebuild after editing? |
| --- | --- | --- |
| `tests/KH_2D/parameters.txt` | Mesh size, time limit, numerical methods, boundaries, and output settings. | No; restart the simulation. |
| `tests/KH_2D/user_config.h` | Compile-time dimensions and component counts: `HD_NDIM = 2`, `HD_NCOMP = 0`, `HD_NUSER = 0`. | Yes. |
| `tests/KH_2D/user_problem.cpp` | Initial density, pressure, shear velocities, and perturbation. | Yes. |

Parameter files contain one `name = value` assignment per line, with `#` comments.
For example, reduce `nxa` and `nya` for a smaller grid, or reduce `t_end` for a
shorter run. Keep `nxg = 2` and `nyg = 2` when using PLM. Changing a runtime
parameter does not change the compile-time dimensionality.

The [configuration reference](docs/configuration.dox) lists every current runtime
parameter and the three compile-time settings, including types, defaults,
requirements, and descriptions.

### Output and visualization

The standard KH_2D run writes CSV snapshots to
`tests/KH_2D/output/mode4_mc_rk2/`, named
`kh_mode4_00000000.csv`, `kh_mode4_00000001.csv`, and so on. The fast configuration
uses the prefix `kh_test` in the same directory. With `step_every = 100`, snapshots
are saved every 100 completed steps, plus the initial state, first step, final
time, and step limit. Reaching `maxsteps` before `t_end` is an error.

CSV files contain comment metadata followed by cell data, including coordinates,
density, velocity, pressure, and an `is_ghost` flag. Terminal diagnostics report
progress during the run.

To create a GIF after the standard run, execute from the repository root:

```sh
python3 -m pip install -r tests/KH_2D/requirements.txt
python3 animate.py tests/KH_2D/output/mode4_mc_rk2 kh_mode4 \
  --output tests/KH_2D/kh2d.gif
```

Use `kh_test` instead of `kh_mode4` to visualize the fast run. Run
`python3 animate.py --help` for plotting options. MP4 output additionally requires
FFmpeg; the GIF command above uses Pillow.

## Build options

Select another problem by changing `PROBLEM_DIR`. Each problem must provide its own
`user_config.h` and C++ implementation of `hd_user::make_user_hooks()`.
The framework's `src/user/user_config.h` is a template, not a build fallback.

Useful commands, run from the repository root:

```sh
# Show the resolved source, configuration, executable, and build paths.
make PROBLEM_DIR=tests/KH_2D show-config

# Select a compiler explicitly.
make -j4 PROBLEM_DIR=tests/KH_2D CXX=g++

# Remove this problem's build products; simulation outputs are retained.
make PROBLEM_DIR=tests/KH_2D clean
```

`CXXFLAGS`, `LDFLAGS`, `BUILD_DIR`, and `TARGET` can also be overridden on the make
command line. If your compiler does not support the default LTO flags, set both
`CXXFLAGS` and `LDFLAGS` appropriately.

## Documentation

Generate the documentation from the repository root:

```sh
doxygen Doxyfile
```

Open `build/docs/html/index.html` in a browser. **Configuration Parameters** is
linked from the documentation home page and its navigation sidebar. The page uses
the columns **Parameter**, **Type**, **Default value**, **Required?**, and
**Description**. Its source is [docs/configuration.dox](docs/configuration.dox).

Framework validation scripts and test drivers are documented in
[unit_test/README.md](unit_test/README.md). Runnable simulation cases live under
`tests/`.
