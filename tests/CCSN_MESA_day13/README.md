# Thermal bomb on the radius-fixed profile013 mesh

This example reads
`Research/mesa_snec_profiles/mesa_detailed/profile013_radius_fixed.data` through the
framework MESA initializer. The default path is relative to the problem directory.
The file is also byte-identical to `profile013_radius_fixed.data` currently stored
at the FLARE repository root. The `day13` label refers here to the user's selected
profile013 file: its own header reports `time_seconds=69427.929964800016`, not
thirteen elapsed days, and its 4,147 data rows supersede the stale `num_zones=3563`
header value.

Execution order:

1. The optional unit hook selects the same solar code units as `CCSN_Simple`:
   M=GM_sun/G, L=6.957e10 cm, t=sqrt(L³/GM_sun).
2. The framework reads/reverses MESA rows, converts cgs density/pressure/velocity,
   clips with `mesa_radius_inner` and builds the spherical geometry.
3. The user initializer fills only the empty exterior padding cells, saves the
   pre-bomb state, and adds 1.6e51 erg to the first active shell. It never calls
   `build_mesh` or constructs a polytrope; all active faces remain unchanged.
4. Reflecting inner and zero-gradient, no-inflow outer boundaries are filled,
   then RK2/PLM evolves with central gravity and envelope self-gravity.

Parameters and units:

- `mesa_radius_inner=0.20711213012337312` is a native face at enclosed MESA mass
  4.001260592007234 M_sun, approximately the requested 4 M_sun cut. The same mass
  is used for the fixed central gravitational source.
- The reader's MESA solar-radius convention is 6.96e10 cm; this differs from the
  6.957e10 cm code length unit. The cut is about 1.441e10 cm.
- Retain 2,599 native shells, including their density, total pressure and radial
  velocity. The atmosphere extends from about 1.09146e14 cm to 1.25226e14 cm
  (`mesa_radius_outer=1800`), using the framework's 100 padding cells.
- Exterior density is **1e-15 g/cm³**, converted to code units; initial velocity
  is zero. A positive pressure is set with T=1e4 K and mean molecular weight 0.62.
- The shell-integrated envelope mass is about 8.21586 code masses. It need not
  exactly equal the difference of the MESA mass column: this reader preserves
  supplied radii and densities rather than remapping to the mass coordinate.

Run from this directory:

```sh
make -j4 test
```

The default run ends at **0.1 physical seconds after injection**, an early explosion
test, not shock breakout. The initial cell-centred acoustic CFL minimum is in
the interior near r = 2.46916e11 cm: dr = 962.77 cm and sound speed = 3.33338e7
cm/s give 0.2*dr/(cs+abs(v)) = 5.78 microseconds. The ~70.5 cm surface shell
has a lower sound speed and is not this minimum. Interface wave speeds make
the actual global steps roughly 5 microseconds. At that step size, simulating
days would require billions of steps. No shell coarsening or radial remeshing
is used.

`output/initial_envelope.csv` records the grid and state before injection;
`output/model.json` records unit conversions and bomb parameters. `check.py`
independently checks every retained face and MESA row, the energy increment,
positive states, mass conservation, and reaching the configured end time. It
writes `output/check.json`.

For the extended **1 physical second** run, use `parameters_long.txt`. It keeps
the same initial state, native grid, energy injection and explicit RK2 method,
but writes snapshots every 20,000 steps instead of 2,000, into `output_long/`.
The initial, first and final steps are also saved. The framework currently has
no checkpoint/restart reader, so this reruns from the original initial state;
the original `output/` remains available. To keep the text log equally sparse,
run the following in Bash from this directory:

```sh
set -o pipefail
stdbuf -oL ./flare -par parameters_long.txt 2>&1 |
  awk '/csv =|Loaded parameters|MESA CCSN|Error/ {print; fflush()}' > run_long.log
python3 check.py --parameters parameters_long.txt
```

This filters the saved log only; the numerical code still performs its usual
per-step diagnostics. Check `output_long/check.json` for completion and the
validation results after the run finishes.

The legacy configurations above use the Newtonian ideal gas used by `CCSN_Simple`:
MESA total pressure is converted using the configured gamma=5/3; MESA `gamma1`,
specific internal energy, composition and radiation EOS are not evolved. The
single-shell injection is very concentrated (~0.00778 M_sun), so any high speeds
must be interpreted within those model limitations.

`parameters_lts.txt` selects the separate experimental `lts_euler` integrator
with PCM, CFL=0.2 and output in `output_lts_euler/`. It preserves the native
mesh and advances the same 0.1 physical seconds. It uses two time levels only
(macro step at most twice the minimum hydro step), integrated interface flux
correction and whole-step retries. All source rates, including self-gravity,
are frozen over each macro step with additional source-change limits. This is
a first-order method; compare against Euler/PCM at smaller CFL, not just the
default RK2/PLM run. See `../../docs/lts_euler.md` for scope and validation.

```sh
make -j4
./flare -par parameters_lts.txt
python3 check.py --parameters parameters_lts.txt
```

`parameters_lts_plm.txt` uses the same two-level integrator with PLM/MC and two
ghost layers, writing to `output_lts_plm/`. Slow stencil states are predicted to
the fine-stage time before PLM slopes are reconstructed. Time integration and
the frozen-source treatment remain first order. `reconstructor=PLM_corrected`
is also supported, using the existing shared positivity slope correction.

```sh
./flare -par parameters_lts_plm.txt
python3 check.py --parameters parameters_lts_plm.txt
```

`parameters_million.txt` selects a separate run with CFL=0.4, RK2, a cap of
1,000,000 steps and snapshots every 1,000 steps in `output_million_cfl04/`.
It starts from the original initial state. Its distant `t_end=1` ceiling is in
code units (about 1592.86 physical seconds), so the intended endpoint is the
step cap. The framework saves the final snapshot and then reports
`Maximum number of steps reached before t_end` with exit code 1; for this run,
that specific termination is expected only if step 1,000,000 was saved.
Validate its outputs with
`python3 check.py --parameters parameters_million.txt --expect-steps 1000000`.

## Saha equilibrium run

`parameters_saha.txt` enables `Ionized_Radiative` and `saha_enabled=true` with
global RK2. `parameters_saha_lts_rk2.txt` uses the same physical setup with two
LTS RK2 levels and a snapshot after each synchronized step. Both retain all
2,599 original stellar shells, the 100 atmosphere shells, the 4.00126-solar-mass
inner cut, gravity, and the 1.6e51 erg bomb. The target is 0.1 seconds after
injection. Native narrow shells and the nested Saha/temperature solves make
this a costly test; starting it does not imply the target time has been reached.

Build the separate 27-component executable from the repository root:

```bash
make -j4 PROBLEM_DIR=tests/CCSN_MESA_day13 CPPFLAGS=-DHD_NCOMP=27 \
  BUILD_DIR=tests/CCSN_MESA_day13/.build_saha \
  TARGET=tests/CCSN_MESA_day13/.build_saha/flare
cd tests/CCSN_MESA_day13
mkdir -p output_saha_lts_rk2
stdbuf -oL .build_saha/flare -par parameters_saha_lts_rk2.txt \
  --performance-file output_saha_lts_rk2/performance.json > run_saha_lts_rk2.log 2>&1
```

`composition_saha.txt` retains every isotope from the MESA profile; `h1+prot`
is loaded as one hydrogen isotope. The table includes H-/H I/H II and all
three charge states of each helium isotope. **The current species table has
only neutral entries for heavier isotopes**, so this test does not model metal
ionization or its electron contribution. No abundances are discarded or
renormalized. The atmosphere copies the surface isotope proportions and is
equilibrated at its prescribed density and pressure. Its legacy 1e4 K / 0.62
pressure prescription does not fix the final Saha/radiation temperature.

Initialization preserves MESA density, pressure and velocity. RhoP derives T
and internal energy from this EoS; it does not preserve MESA's own temperature
or energy. The radiation term is an equilibrium EoS term, with no radiative
diffusion, boundary luminosity or light-curve calculation in this test.

The global switch is assigned before initialization. Thermodynamic refreshes
allow Saha; reconstructed face conversions and Exact/HLL fluxes pass
`allow_saha=false` to preserve their supplied charge fractions. The local flag
cannot override a disabled global switch. Default compilation still uses
`HD_NCOMP=0` for the legacy configurations.

From the repository root, plot only completed snapshots listed in the log:

```bash
python3 unit_test/plot_ccsn_saha.py tests/CCSN_MESA_day13/output_saha_lts_rk2 \
  --log tests/CCSN_MESA_day13/run_saha_lts_rk2.log
```

`output_saha_lts_rk2/diagnostics/` receives `outer_hydrogen.png`, its PDF,
`hydrogen_history.csv` and `hydrogen_summary.json`. The latter reports actual
elapsed physical time and whether the target was reached. The selection is
the fixed Eulerian region `0.8 R_surface <= r < R_surface`, excluding the
atmosphere. Fractions are relative to all hydrogen, including H-; temporal
means use hydrogen-mass weights. The diagnostic also checks nonnegative
thermal energy `u - u_ion - a T^4` and EoS energy closure. The legacy `check.py`
contains ideal-gas energy references and should not be used for this EoS.
