# Parameter studies

A parameter study is one table: one line per run (case), one column per variable
that is varied.

```
# shell/ParamStudy/example_study.txt
name       CA     sigma_S8   MSP_flux_fac
base       0.0    31.5d-3    1.0
CA30       30.0   -          -
sigma72    -      72.0d-3    -
noMSP      -      -          0.0
```

```
cd shell
./Run_SPECK ParamStudy/example_study.txt            # all cases
./Run_SPECK ParamStudy/example_study.txt CA30 noMSP # only these cases
```

For every case `Run_SPECK` writes its standard `config.nml`, replaces the values of the
variables in the table and starts the model. Everything not in the table keeps the
standard setting of `Run_SPECK`.

- **Header**: the first line starts with `name`, followed by variable names exactly as
  they appear in the namelist part of `Run_SPECK` (the group does not matter).
- **Cases**: a name (used for the output directory) and one value per variable.
  `-` keeps the standard value. Lines starting with `#` and empty lines are ignored.
- **Output**: `output/output_<PROJ>_<name>/`; an existing directory is moved to `.bak`.
  The `config.nml` in it is the complete namelist of that run.
- **Parallel runs**: up to `NPAR` (set in `Run_SPECK`) cases run at the same time.
- **Values** are written as in a namelist and must not contain blanks:
  several numbers as `4.0d-6,3.0d-5,3.8d-6`, file names as
  `'/path/to/file.dat'`.
- A variable that is not in the standard namelist of `Run_SPECK` is an error; add a
  line for it there first. `out_dir` cannot be varied.
