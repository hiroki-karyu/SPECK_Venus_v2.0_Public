# SPECK_Venus v2.0

**S**imulator of **P**article **E**volution, **C**omposition, and **K**inetics (SPECK) for Venusian aerosols.

SPECK is a one-dimensional (vertical column) model of the clouds and hazes of Venus, written in
Fortran 90. It follows gases (H2SO4, H2O, S8) and particles of many sizes through

- **nucleation** (new particles form from vapour: homogeneous, heterogeneous, ion-induced),
- **condensation / evaporation**,
- **coagulation** (particles collide and merge),
- **vertical transport** (eddy diffusion, sedimentation, vertical wind),
- a simple **chemical production** of H2SO4 and S8.

This page explains how to run the model for the first time, how to change the settings, and how
to read the results. No knowledge of the source code is needed for that.

---

## 1. Quick start

You need `gfortran` (version 9 or newer), `make`, `csh`, and — only for the tests — `python3`.
On macOS, `gfortran` can be installed with Homebrew (`brew install gcc`); `make`, `csh` and
`python3` are already there.

```bash
make                 # 1. compile  -> creates SPECK.exe
make test            # 2. (optional) check that the model works on your machine, about 1 minute
cd shell
./Run_SPECK          # 3. run the standard simulation
```

Step 3 takes a few minutes. When it has finished, the results are in a new directory

```
output/output_<PROJ>_SCN<n>_TT<simulated time>/
```

Open the file `LOG` in that directory: the last line should read `job ended at ...`, and there
should be one line `OUTPUT: <time>` for every output time.

> **If `./Run_SPECK` says "Permission denied"**: run `chmod +x Run_SPECK` once.
>
> **If you change any `.f90` file**: run `make` again before the next simulation.

---

## 2. What is in this repository

| Path | Content |
|---|---|
| `*.f90` | the model (see section 9 for what each file does) |
| `Makefile` | how to compile |
| `shell/Run_SPECK` | the script that sets up and starts a simulation — **all settings are in this file** |
| `shell/ParamStudy/` | tables for running many simulations with different settings |
| `data/Venus/` | input profiles (temperature, pressure, production rates, ion production) |
| `output/` | results; created by `Run_SPECK`, one directory per simulation |
| `regress/` | automatic tests |
| `TODO.md` | known open issues (in Japanese) |

---

## 3. Changing the settings

Open `shell/Run_SPECK` in a text editor. It has two parts.

**(a) The most common settings**, at the top:

| Line | Meaning |
|---|---|
| `setenv PROJ check` | a name for your experiment; it becomes part of the output directory name |
| `setenv SIMTIME 1.0e7` | how long to simulate (seconds of model time) |
| `setenv INTV 1.0e5` | how often results are written (seconds) |
| `setenv DTIME 1.0e3` | time step (seconds) |
| `setenv NBIN 45`, `setenv VRAT 2.0` | number of particle size bins, and volume ratio between neighbouring bins |
| `setenv CA 0.0` | contact angle for heterogeneous nucleation (degrees) |
| `setenv IONFLAG 0` | 1 switches ion-induced nucleation on |
| `setenv FAC 1.0` | scale factor of the meteoric smoke (condensation nuclei) influx |
| `setenv SCN 1` | scenario: 1 default, 2 no H2SO4 homogeneous nucleation, 3 no S8 vapour |

**(b) The full list of model parameters**, further down, between `cat << END_OF_DATA` and
`END_OF_DATA`. This block is written to the file `config.nml`, which the model reads. Every
parameter has its own line and a short comment, for example

```
sigma_S8 = 31.5d-3,      ! surface tension of sulfur (N m-1)
```

Change the number, save, and run `./Run_SPECK` again. Section 8 lists all parameters.

Things to know:

- Numbers are written the Fortran way: `1.0d3` or `1.0e3` means 1000.
- `Run_SPECK` writes `config.nml` itself each time. Editing a `config.nml` by hand has no effect
  on the next run; always edit `Run_SPECK`.
- If the output directory already exists, the old one is renamed to `<name>.bak` (and an older
  `.bak` is deleted). Change `PROJ` if you want to keep several results.
- The exact `config.nml` that was used is saved in the output directory, so you can always check
  later how a result was produced.

---

## 4. Running many simulations at once (parameter study)

To compare several settings, write a small table: **one line per simulation, one column per
parameter you want to vary**. An example is `shell/ParamStudy/example_study.txt`:

```
name       CA     sigma_S8   MSP_flux_fac
base       0.0    31.5d-3    1.0
CA30       30.0   -          -
sigma72    -      72.0d-3    -
noMSP      -      -          0.0
```

- The first line starts with `name`, followed by parameter names exactly as they appear in the
  parameter block of `Run_SPECK`.
- Each following line is one simulation: a name of your choice and one value per parameter.
- `-` means "keep the standard value from `Run_SPECK`".
- Lines starting with `#` are comments.

Run all of them, or only some:

```bash
cd shell
./Run_SPECK ParamStudy/example_study.txt
./Run_SPECK ParamStudy/example_study.txt CA30 noMSP
```

Each simulation writes to `output/output_<PROJ>_<name>/`. Up to four run at the same time (change
`NPAR` in `Run_SPECK` to match the number of processor cores you want to use).

A value must not contain blanks: write several numbers as `4.0d-6,3.0d-5,3.8d-6`.
If a parameter name in the table is not found in `Run_SPECK`, that simulation is not started and
a message tells you which name is wrong. More details: `shell/ParamStudy/README.md`.

---

## 5. Reading the results

All output files are plain text. Sizes: `Nz` altitude levels, `Ntyp` particle types, `Nbin` size
bins, `Nspg` gases, `Nspc` condensed species, `Nspd` core species (written in `params.dat`),
and `Nt` output times.

**Indices** (as used in the files, starting from 1):

| | 1 | 2 | 3 |
|---|---|---|---|
| gas | H2SO4 | H2O | S8 |
| condensed species | H2SO4 | H2O | S8 |
| particle type | sulfur particles / bare nuclei | H2SO4–H2O droplets | droplets with a core |

**Files written once**

| File | Content |
|---|---|
| `config.nml` | the settings of this run |
| `params.dat` | array sizes and time settings |
| `alt.dat` | altitude of each level (m) |
| `rad.dat` | lower edge, centre, upper edge of each size bin (micrometre) |
| `Temp.dat`, `Pres.dat`, `Cair.dat`, `Keddy.dat` | temperature (K), pressure (Pa), air number density (m⁻³), eddy diffusion coefficient (m² s⁻¹) |
| `LOG` | messages of the run |

**Files with one block per output time** (the first block is the initial state, time 0)

| File | Shape after reading | Content |
|---|---|---|
| `time.dat` | `(Nt)` | model time (s) |
| `Cgas.dat` | `(Nt, Nz, Nspg)` | gas number density (molecules m⁻³) |
| `Csat.dat` | `(Nt, Nz, Nspc)` | saturation number density (m⁻³) |
| `Caer.dat` | `(Nt, Nz, Ntyp, Nbin)` | particle number density in each bin (m⁻³) |
| `Ccond.dat` | `(Nt, Nz, Ntyp, Nbin, Nspc)` | molecules of each condensed species in the particles of a bin (m⁻³) |
| `Cdry.dat` | `(Nt, Nz, Ntyp, Nbin, Nspd)` | molecules of core material in the particles of a bin (m⁻³) |
| `rad_c.dat` | `(Nt, Nz, Ntyp, Nbin)` | mean particle radius in each bin (m) |
| `Jhom_H2SO4.dat`, `Jhom_S8.dat` | `(Nt-1, Nz)` | homogeneous nucleation rates (m⁻³ s⁻¹) |
| `Jhet.dat` | `(Nt-1, Nz, Nbin)` | heterogeneous nucleation rate (m⁻³ s⁻¹) |
| `budget.dat` | see below | conservation check |

Example in Python (requires `numpy`):

```python
import numpy as np

d = "output/output_check_SCN1_TT1.0e7/"
Nz, Ntyp, Nbin, Nspg, Nspc, Nspd = [int(line.split()[0]) for line in open(d + "params.dat").readlines()[:6]]

time = np.loadtxt(d + "time.dat")                       # (Nt)
alt  = np.loadtxt(d + "alt.dat") / 1e3                  # km
rad  = np.loadtxt(d + "rad.dat")[:, 1]                  # bin-centre radius, micrometre
Nt   = time.size

Cgas = np.loadtxt(d + "Cgas.dat").reshape(Nt, Nz, Nspg)
Caer = np.loadtxt(d + "Caer.dat").reshape(Nt, Nz, Ntyp, Nbin)
Cair = np.loadtxt(d + "Cair.dat")

h2so4_vmr = Cgas[-1, :, 0] / Cair          # H2SO4 mixing ratio profile at the last output
n_total   = Caer[-1].sum(axis=(1, 2))      # total particle number density profile (m-3)
size_dist = Caer[-1, 20, 1, :]             # size distribution of droplets at level 21
```

**`budget.dat`** helps to check that nothing is lost or created by mistake. Each line (one per
output time) contains: the time; the column totals of sulfur atoms, of water (H2O + H2SO4) and of
core material (m⁻²); and then, for each of the six processes — chemistry, meteoric smoke influx,
microphysics, diffusion, advection + sedimentation, boundary condition — how much it changed
those three totals since the previous line. The three numbers for microphysics should be tiny
compared with the totals (relative 10⁻¹³ or smaller).

**`rst_*.dat`** hold the latest state and are used for restarts (next section).

---

## 6. Continuing a simulation (restart)

To start a new run from the end of an earlier one, set in the `&restart` block of `Run_SPECK`:

```
rst_flag = 1,
rst_dir  = '$INITDIR',
rst_keep_time = 0,
```

and set `INITDIR` near the top of the script to the output directory of the earlier run (with a
`/` at the end). With `rst_keep_time = 1` the model time continues from the earlier run and the
result is identical to one uninterrupted simulation; with `0` the time starts again from zero.

---

## 7. Checking the model (tests)

| Command | What it does |
|---|---|
| `make test` | unit tests of individual routines, then three short simulations compared with stored reference results (`regress/ref/`). Takes about a minute. Run it after every change to the code. |
| `make debug` | builds `SPECK_debug.exe`, a slow version that stops with a message at the first invalid operation (array index out of range, division by zero, ...). Useful for finding bugs. |
| `regress/run_regress.sh --debug` | the three test simulations with the debug version |
| `regress/run_regress.sh --update` | replaces the reference results by the current ones — only when you changed the physics on purpose |
| `make clean` | removes everything that was compiled |

---

## 8. All parameters (`config.nml`)

The block in `Run_SPECK` is divided into groups starting with `&name` and ending with `/`.

**`&params` — grid, bins, time**

| Parameter | Meaning |
|---|---|
| `Nz`, `dz`, `zmin` | number of levels, level spacing (m), lowest level (m) |
| `Nbin`, `Vrat`, `rmin` | number of size bins, volume ratio of neighbouring bins, radius of the smallest bin (m) |
| `Ntyp`, `Nspg`, `Nspc`, `Nspd` | number of particle types, gases, condensed species, core species (3, 3, 3, 1) |
| `dtime`, `sim_time`, `intv` | time step, simulated time, output interval (s) |
| `out_dir` | output directory (set by the script) |
| `SCENARIO` | 1 default, 2 no H2SO4 homogeneous nucleation, 3 no S8 vapour |

**`&vars` — atmosphere and mixing**

| Parameter | Meaning |
|---|---|
| `fn_Temp`, `fn_Pres` | temperature (K) and pressure (Pa) profile files |
| `K_min`, `K_mid`, `K_max` | eddy diffusion coefficient (m² s⁻¹) in the lower, middle and upper region |
| `z_conv_top`, `z_mid_2`, `z_mid_3` | altitudes (m) separating these regions |
| `conv_amp`, `h_c_eddy`, `h_w_eddy_low`, `h_w_eddy_mid` | strength (m² s⁻¹), centre altitude and widths (m) of the convective layer |
| `vmr_init` | initial mixing ratios of H2SO4, H2O, S8 |
| `fn_Keddy`, `fn_wair` | optional profile files for the eddy diffusion coefficient and the vertical wind (m s⁻¹) |

**`&chemistry`**: `fn_Sulf_prod_rate` (H2SO4 production rate profile, m⁻³ s⁻¹), `lat_prod`
(latitude used to scale it, degrees), `S8_prod_fac` (sulfur atoms going to S8 per H2SO4 produced).

**`&microphysics`**: `MSP_flux_fac`, `MSP_flux_ref` (scale factor and reference number flux,
m⁻² s⁻¹, of meteoric smoke particles entering at the top), `sigma_S8` (surface tension of sulfur,
N m⁻¹).

**`&coagulation`**: `CoagFlag` (1: particles of different types may merge, 0: only the same
type), `dtime_coag` (time step of coagulation, s).

**`&nucleation`**: `CA` (contact angle, degrees), `flag_homo`, `flag_hetero`, `flag_ion`
(1 = on), `fn_IPR` (ion pair production rate file), `flag_solcyc`, `fn_IPR_min`, `fn_IPR_max`,
`T_solcyc_yr`, `phase_solcyc_yr` (solar-cycle modulation of the ion production).

**`&bcond`**: `lb_gas_VMR` (mixing ratios of H2SO4, H2O, S8 at the lower boundary), `bd_fac_S8`
(scale factor for S8).

**`&restart`**: see section 6.

**`&planet`**: `grav` (m s⁻²), `M_air` (mean molar mass, kg mol⁻¹), `ita_air` (viscosity, Pa s),
`ita_model` (0 constant, 1 temperature dependent).

**Profile files** can have one column (one value per model level, from the bottom up) or two
columns (altitude in km, value). Two-column files are interpolated to the model levels, so they
may cover a wider altitude range or have a different spacing. Lines starting with `#` are ignored.

---

## 9. If you want to read or change the code

Each time step, `main.f90` calls the processes in this order:

```
chemistry -> MSP influx -> microphysics (condensation -> nucleation -> coagulation)
          -> diffusion -> advection/sedimentation -> boundary condition -> output
```

| File | Role |
|---|---|
| `main.f90` | time loop |
| `constants.f90` | physical constants |
| `species.f90` | which index is which gas / species / particle type, and their properties |
| `params.f90` | grid, size bins, planet constants, reading of profile files |
| `vars.f90` | the model state (gas and particle arrays), temperature, pressure, eddy diffusion |
| `particle.f90` | density and mean volume of the particles in a bin |
| `chemistry.f90` | production of H2SO4 and S8 |
| `microphysics.f90` | calls the three microphysical processes |
| `condensation.f90`, `nucleation.f90`, `coagulation.f90` | the three processes |
| `diffusion.f90`, `advection.f90` | vertical transport |
| `bcond.f90` | boundary conditions and meteoric smoke influx |
| `history.f90`, `restart.f90`, `budget.f90` | output, restart, conservation check |

Rules that keep the code easy to extend:

- New source files must be added to `SRCS` in the `Makefile`, in the order in which they depend
  on each other.
- The microphysics routines receive everything they need as arguments and do not know about
  transport; keep it that way so that they can be used in other models.
- After any change: `make test`.

---

## License

GNU General Public License v3 (see `LICENSE`).
