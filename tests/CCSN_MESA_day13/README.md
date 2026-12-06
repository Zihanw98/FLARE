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

### Isolated 10000-second Saha run (2026-12-05)

`saha_10000s_20261205T125515Z/` contains the dedicated executable, input copies,
configuration and provenance manifest. It starts from the original MESA state;
the framework has no checkpoint reader. The physical target of 10000 seconds
corresponds to `t_end=6.278021692280701` in code units. The native mesh, Saha,
two LTS levels and CFL=0.2 are retained; snapshots are requested every 100 steps.
Initially each synchronization advances only about 1.1e-5 physical seconds,
so this target is not practical if that step size persists.

The supervisor in `unit_test/supervise_ccsn_saha.py` writes `progress.json`
every ten seconds and validates each completed snapshot. `run.log` contains
startup, snapshot and sampled step diagnostics; `speed_history.jsonl` records
measured speed. A five-minute thread monitor checks progress, errors, thermal
energy and outer-envelope hydrogen/temperature changes. Normal progress stays
quiet; meaningful changes, failures and completion trigger a notification.
Completion requires the final validated snapshot at 10000 seconds and exit 0.

Three older Saha test processes were stopped before this run. Two had shared
`output_saha_lts_rk2/`, so that preserved directory must not be used as the new
run's history. The separate `_smoke/` directory records a successful one-step
test of the supervisor with the same native MESA/Saha setup.

### Merged-grid Saha replacement (2026-12-05)

At the user's request, the native-grid run above was stopped at step 17 and
0.0001879109 physical seconds. Its outputs are preserved. The replacement is
`saha_merged_L8_cfl04_10000s_20261205T131312Z/`: target 10000 physical seconds,
LTS RK2 with eight levels, CFL=0.4, and the same Ionized_Radiative/Saha physics,
species, thermal bomb, gravity, inner cut and atmosphere prescription.

The old merged input contained no isotope columns. The new input uses the
same groups as `profile013_radius_fixed_merged/merged_profile.dat`, with the
existing CFL=1 diagnostic merging threshold of 0.01 seconds. The envelope
has 2573 merged stellar cells plus 100 atmosphere cells. Density and pressure
are volume averages; velocity and all isotope fractions use mass weights.
No abundance normalization is applied. The input provenance records mass,
radial momentum and individual isotope conservation. This is a fresh initial
condition; RhoP computes its Saha state and energy, not a checkpoint remap.

Generate a fresh input from the full original profile (repository root):

```bash
python3 unit_test/prepare_ccsn_saha_merged.py \
  tests/CCSN_MESA_day13/saha_10000s_20261205T125515Z/inputs/profile013_radius_fixed.data \
  tests/CCSN_MESA_day13/composition_saha.txt /absolute/path/to/new_input.data \
  --reference profile013_radius_fixed_merged/merged_profile.dat
```

The separate `_smoke/` directory checks initialization and a short advance to
0.001 physical seconds. Its end-time cap limits the macro step, so its timing
is not a full eight-level benchmark. The existing five-minute monitor follows
the replacement run. An eight-level synchronization can take much longer
than a two-level step; check CPU activity and timestamps before calling it
stalled. `progress.json` reports accepted synchronized steps, not substeps.


### Saha/LTS optimization and optional approximation

The existing EoS and LTS structure is retained; no new solver classes are added.
Temperature and free-electron roots reuse old values as initial guesses, expand
a bracket and try safeguarded Newton steps using analytic equilibrium derivatives.
Brent with bisection fallback remains available when a Newton step is unsuitable.
Isotope groups cache only table topology, and Saha uses local fixed-size arrays
for abundances and weights. Root accuracy and
RhoE energy preservation remain enforced; the lower-endpoint bracket tolerance
is 5e-9 to match the previous 1e-8 midpoint bracket accuracy.

For an enabled ionized Saha EoS, LTS reconstruction and its built-in geometric
source use the already refreshed stage. Unchanged accepted cells copied into a
stage keep their thermodynamic caches; predicted cells and ghosts are refreshed.
Other EoS paths retain their previous conversion order.

```text
lts_saha_frozen_predictor = false
```

This new switch defaults to false. Setting it true freezes the predicted charge
fractions only while recovering LTS stage pressure/temperature from rho/energy.
Accepted cell updates still solve full Saha equilibrium. A failed frozen solve
or negative gas thermal energy falls back to equilibrium. No global old-electron
flag is added to Cell. This approximation affects intermediate pressure/fluxes;
its accuracy must be checked at the physical times of interest.

Performance reports now include EoS Saha solves, temperature trials, Saha charge
residuals and frozen-predictor/fallback counts. All comparisons must use equal
physical end times; LTS macro-step counts cannot be compared directly to global
RK2 step counts. The standalone benchmark helper lives in `unit_test/`.


Historical optimized run: `saha_optimized_L8_cfl04_10000s_20261205T135133Z/` (launched 2026-12-05
13:53 UTC), target 10000 physical seconds, LTS 8 levels, CFL=0.4,
`lts_saha_frozen_predictor=true`. This run was subsequently stopped and replaced.
Its binary, source archive/diff, input
hashes and preflight comparisons are retained in the run directory.

Final-binary validation is in `saha_optimized_validation/summary.json`:

| Physical interval | Configuration | Wall time |
| --- | --- | ---: |
| 0–0.001 s | Preserved old exact binary | 28.31 s |
| 0–0.001 s | Optimized exact binary | 3.65 s |
| 0–1 s | Optimized exact LTS | 127.53 s |
| 0–1 s | Optimized frozen-predictor LTS | 61.00 s |

At 1 s the maximum pressure relative difference is 3.00e-7 and the maximum
charge-fraction absolute difference is 1.96e-9; both have positive thermal
energy and internal-energy closure below 2.1e-8. Both runs accepted 7 macro
steps and rejected 4 attempts. The approximate run used 559750 Saha solves
versus 31753771 in the exact run; no frozen predictor required fallback.
This early comparison does not certify the approximation through late recombination.

The earlier `saha_optimized_benchmark/summary.json` uses the first optimized
binary before tightening lower-endpoint bracket accuracy. At 0.1 s it measured
16.00 s for LTS, 7.57 s for frozen LTS, and 248.98 s for global RK2. The same-CFL
LTS/RK2 shock-region pressure difference is about 7.4%; these are equal-time
cost comparisons, not equal-error convergence comparisons.

The shared `animate.py --hplus` option adds a hydrogen ionization map and radial
profile alongside density, velocity and pressure. It plots
`X(HII)/(X(H-)+X(HI)+X(HII))`, including H- when present, with a fixed [0,1]
scale; it does not plot the HII mass fraction of the entire mixture.
Combine it with `--plot spherical --cgs --log --log-x --log-map-radius` and
`--radial-grid RUN/output/initial_envelope.csv` for this stretched spherical
grid. When rendering an active run, select only snapshots whose completed
writes are recorded in `RUN/run.log`. Playback frames have equal duration,
while the displayed time is the actual snapshot time in seconds.


### Additional conservative thin-shell merge

The optional case-only compile flag `HD_CCSN_MERGE_THIN_SHELLS=1` merges
three audited groups of the 2673-cell Saha model: original zero-based active
intervals `[90,94)`, `[590,596)`, `[596,601)`. The default is zero. It removes
12 cells, leaving 2561 stellar cells and 100 atmosphere cells. The first
thermal-bomb cell and the main H/He interface at original face 596 are retained.
The helper checks the original count and face positions before applying this
specific plan; it is not a general remeshing policy for other input models.

`thin_shell_merge.h` volume-averages conserved density, momentum, total energy
and species densities after initial EoS recovery and before the thermal bomb.
It recovers internal energy from the merged total energy and momentum, then
refreshes Saha/EoS only in merged cells. Isotope masses are conserved, while
individual charge-state fractions re-equilibrate. It never averages pressure
as a substitute for energy. Unmerged cells are copied exactly. The report
`output/shell_merge.json` records mass/energy conservation and the groups.
Hydrodynamic energy conservation does not imply identical discrete gravitational
potential energy or identical spatial resolution.

Build the case with both `-DHD_NCOMP=27` and
`-DHD_CCSN_MERGE_THIN_SHELLS=1`; retain LTS eight levels, CFL=0.4 and the
chosen frozen-predictor setting. The separate comparison script and conservation
check are documented in `unit_test/README.md`. Paired early/late comparisons are
in `snec_grid_optimization_20261206T000815Z/`: at 218.7847--219.7847 physical
seconds, 32.52 to 5.87 wall seconds, 60 to 7 accepted macro steps. This late
comparison conservatively remaps a completed snapshot before the timing window;
it does not establish agreement between two full evolutions from zero to
10000 seconds. The local maximum pressure difference is 1.12%; the hydrogen
ionization fraction maximum absolute difference is 5.04e-8.

The replacement 10000-second run prepared on 2026-12-06 is
`saha_shellmerge_L8_cfl04_10000s_20261206T002345Z/`: 2661 active cells, eight LTS levels, CFL=0.4,
Exact and `lts_saha_frozen_predictor=true`. It starts from the original merged
MESA input plus the conservative case remap and the same thermal bomb.
This historical run stopped at 3493.923829 s after retries were exhausted;
its accumulated composition-closure error motivated the roundoff correction
below. Frozen source, inputs, binary hashes and the complete branch patch are
retained alongside it.

### Completed 100000-second run

`saha_closure_L8_cfl04_100000s_20261206T024327Z/` completed normally on
2026-12-06 at exactly 100000 physical seconds and step 249040. It used 2661
active cells, eight LTS levels, CFL=0.4, Exact, 27 species, Saha and the frozen
predictor. Output was written every 100 simulation steps, plus the initial,
first and final states. Wall time was 53282.59 s (14 h 48 min), or 0.53283 wall
seconds per physical second averaged over the full run. Its ten-minute monitor
was removed after verified completion.

Saha now closes each isotope total in its largest population after convergence.
LTS corrects only composition errors within a floating-point roundoff budget,
capped at 1e-10 of density; larger errors still reject the stage. Failed steps
retain the original cause and cell/stage information. The correction does not
change density, momentum or either energy slot. Final minimum gas thermal
energy density was 8.01952e-5 erg/cm^3, maximum composition-sum error was
4.44089e-16, and relative internal-energy closure residual was 2.33982e-8.
The accumulated committed composition correction was 1.14557e-10 in code mass
units, about 1.39434e-11 of the initial active-domain mass.

The local run directory contains `progress.json`, `verification.json`, frozen
source/input hashes, and the complete outputs. These generated archives stay
local under the repository ignore rules. The rendering and SNEC comparison
scripts are in `unit_test/`; their commands are documented in its README.
The resulting five-field movie covers 0--100000 s. The existing SNEC Data_pA
comparison uses the same profile013 source, but different mass cuts, bomb
deposition and radiation physics; it is not a controlled solver benchmark.
