"""Reading and analysing SPECK output.

    import speck
    run = speck.load("../output/output_check_SCN1_TT1.0e7")

`run` is an xarray.Dataset with named dimensions

    time (s), alt (m), type (S8, SA, mix), bin, cond (H2SO4, H2O, S8), dry (core), gas

All quantities are in SI units as written by the model (m-3, m, s). Functions here
return xarray objects and do no plotting (see speckplot.py).

Variables of the Dataset
    Caer   (time, alt, type, bin)        particle number concentration of each bin (m-3)
    Ccond  (time, alt, type, bin, cond)  molecules of each condensed species in the bin (m-3)
    Cdry   (time, alt, type, bin, dry)   molecules of the core material in the bin (m-3)
    rad_c  (time, alt, type, bin)        mean particle radius of the bin (m)
    Cgas   (time, alt, gas)              gas number concentration (m-3)
    Csat   (time, alt, cond)             saturation concentration over the particles (m-3)
    Jhom_H2SO4, Jhom_S8 (time, alt)      homogeneous nucleation rates (m-3 s-1)
    Jhet   (time, alt, bin)              heterogeneous nucleation rate (m-3 s-1)
    Temp, Pres, Cair, Keddy (alt)        background atmosphere
Coordinates of the bins: rad (bin-centre radius), rad_l, rad_h (bin edges), all in m.
"""

import os
import re
import warnings

import numpy as np
import xarray as xr

# ---------------------------------------------------------------------------
# Names and material properties. These repeat species.f90 / constants.f90 of
# the model and must be changed together with them.
# ---------------------------------------------------------------------------
GAS_NAMES = ["H2SO4", "H2O", "S8"]
COND_NAMES = ["H2SO4", "H2O", "S8"]
DRY_NAMES = ["core"]
TYPE_NAMES = ["S8", "SA", "mix"]

C_NA = 6.0221408e23      # mol-1
C_KB = 1.380649e-23      # J K-1
MOLAR_MASS = {"H2SO4": 98.0e-3, "H2O": 18.0e-3, "S8": 8 * 32.0e-3, "core": 8 * 32.0e-3}  # kg mol-1
DENSITY = {"H2SO4": 1800.0, "H2O": 1000.0, "S8": 2060.0, "core": 2060.0}                 # kg m-3

CACHE_NAME = "cache.nc"
_HISTORY_FILES = ["time.dat", "Caer.dat", "Ccond.dat", "Cdry.dat", "rad_c.dat", "Cgas.dat",
                  "Csat.dat", "Jhom_H2SO4.dat", "Jhom_S8.dat", "Jhet.dat", "config.nml"]


# ---------------------------------------------------------------------------
# reading
# ---------------------------------------------------------------------------
def _names(names, n, prefix):
    """The first n names, extended with generic ones if the run has more."""
    return (names + [f"{prefix}{i + 1}" for i in range(len(names), n)])[:n]


def read_params(path):
    """params.dat as a dict (Nz, Ntyp, Nbin, Nspg, Nspc, Nspd, dz, Vrat, dtime, ...)."""
    par = {}
    with open(os.path.join(path, "params.dat")) as f:
        for line in f:
            value, _, name = line.partition("#")
            name = name.strip()
            if not name:
                continue
            if name == "Nspw":           # outputs written before the wet -> cond renaming
                name = "Nspc"
            par[name] = int(value) if name.startswith("N") else float(value)
    return par


def read_config(path):
    """config.nml as a flat dict {"group.name": value}.

    Numbers become float/int, quoted text becomes str, comma-separated values a list.
    """
    fn = os.path.join(path, "config.nml")
    cfg = {}
    if not os.path.exists(fn):
        return cfg

    def convert(text):
        text = text.strip()
        if len(text) >= 2 and text[0] in "'\"" and text[-1] == text[0]:
            return text[1:-1]
        try:
            return int(text)
        except ValueError:
            pass
        try:
            return float(re.sub(r"[dD]", "e", text))
        except ValueError:
            return text

    def strip_comment(line):
        quote = None
        for i, ch in enumerate(line):
            if quote:
                if ch == quote:
                    quote = None
            elif ch in "'\"":
                quote = ch
            elif ch == "!":
                return line[:i]
        return line

    group = None
    with open(fn) as f:
        for line in f:
            line = strip_comment(line).strip()
            if not line:
                continue
            if line.startswith("&"):
                group = line[1:].strip()
                continue
            if line == "/":
                group = None
                continue
            for name, value in re.findall(r"(\w+)\s*=\s*((?:'[^']*'|\"[^\"]*\"|[^=])*?)\s*(?=,?\s*\w+\s*=|,?\s*$)", line):
                parts = [p for p in re.split(r",(?=(?:[^']|'[^']*')*$)", value) if p.strip()]
                vals = [convert(p) for p in parts]
                if vals:
                    cfg[f"{group}.{name}"] = vals[0] if len(vals) == 1 else vals
    return cfg


def _read_values(fn):
    """All numbers of a text file as a flat array (fast; line structure is ignored).

    A last line without a line end is dropped: a running model writes its files in
    blocks, so the file may stop in the middle of a number.
    """
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", DeprecationWarning)
        a = np.fromfile(fn, sep=" ")
    size = os.path.getsize(fn)
    if size > 0:
        with open(fn, "rb") as f:
            f.seek(max(0, size - 4096))
            tail = f.read()
        if not tail.endswith(b"\n"):
            n_cut = len(tail.split(b"\n")[-1].split())
            a = a[:max(0, a.size - n_cut)]
    return a


def _output_times(path, par, cfg, nt, time_file):
    """Times of the first nt outputs.

    time.dat is small and stays in the output buffer of a running model for a long
    time, so it can be shorter than the other files (even empty). Missing times are
    rebuilt from the output interval: the model writes every nint(intv/dtime) steps.
    """
    if time_file.size >= nt:
        return time_file[:nt]
    step = max(1, int(round(par["intv"] / par["dtime"]))) * par["dtime"]
    if time_file.size > 0:
        t0 = time_file[0]
    else:
        t0 = 0.0
        # a restart that continues the time of its source starts from that time
        if cfg.get("restart.rst_flag") == 1 and cfg.get("restart.rst_keep_time") == 1:
            fn = os.path.join(str(cfg.get("restart.rst_dir", "")), "rst_time.dat")
            if os.path.exists(fn):
                t0 = float(_read_values(fn)[0])
            else:
                warnings.warn("the start time of this restart run is unknown (time.dat is still empty and "
                              f"{fn} was not found); times are counted from 0")
    return t0 + step * np.arange(nt)


def _read_history(fn, shape, pad_first=False):
    """History file with `shape` values per output time -> array (n, *shape).

    Only complete output times are kept (a run may still be writing). With
    pad_first the file has no record for the initial state; NaN is put there.
    """
    a = _read_values(fn)
    per_time = int(np.prod(shape))
    n = a.size // per_time
    a = a[:n * per_time].reshape((n,) + tuple(shape))
    if pad_first:
        a = np.concatenate([np.full((1,) + tuple(shape), np.nan), a])
    return a


def load(path, cache=True, refresh=False):
    """Read one SPECK output directory into an xarray.Dataset.

    cache   : keep a NetCDF copy (cache.nc) in the output directory and read it the
              next time, as long as no output file is newer than it
    refresh : ignore an existing cache and read the text files again
    """
    path = os.path.abspath(os.path.expanduser(path))
    if not os.path.isdir(path):
        raise FileNotFoundError(f"no such output directory: {path}")
    fc = os.path.join(path, CACHE_NAME)
    if cache and not refresh and os.path.exists(fc):
        newest = max(os.path.getmtime(os.path.join(path, f)) for f in _HISTORY_FILES
                     if os.path.exists(os.path.join(path, f)))
        if os.path.getmtime(fc) >= newest:
            ds = xr.load_dataset(fc)
            ds.attrs["path"] = path
            return ds

    par = read_params(path)
    Nz, Ntyp, Nbin = par["Nz"], par["Ntyp"], par["Nbin"]
    Nspg, Nspc, Nspd = par["Nspg"], par["Nspc"], par["Nspd"]

    def one(name):
        return _read_values(os.path.join(path, name))

    cfg = read_config(path)
    time_file = one("time.dat")
    rad = one("rad.dat").reshape(Nbin, 3) * 1.0e-6     # written in micrometre: lower, centre, upper

    fn_cond = "Ccond.dat" if os.path.exists(os.path.join(path, "Ccond.dat")) else "Cwet.dat"
    hist = lambda name, shape, **kw: _read_history(os.path.join(path, name), shape, **kw)
    raw = dict(
        Caer=hist("Caer.dat", (Nz, Ntyp, Nbin)),
        Ccond=hist(fn_cond, (Nz, Ntyp, Nbin, Nspc)),
        Cdry=hist("Cdry.dat", (Nz, Ntyp, Nbin, Nspd)),
        rad_c=hist("rad_c.dat", (Nz, Ntyp, Nbin)),
        Cgas=hist("Cgas.dat", (Nz, Nspg)),
        Csat=hist("Csat.dat", (Nz, Nspc)),
        # the nucleation rates are not written for the initial state
        Jhom_H2SO4=hist("Jhom_H2SO4.dat", (Nz,), pad_first=True),
        Jhom_S8=hist("Jhom_S8.dat", (Nz,), pad_first=True),
        Jhet=hist("Jhet.dat", (Nz, Nbin), pad_first=True),
    )
    # a run that is still going (or was stopped) may have written some files further than others
    # (time.dat is not part of the count: see _output_times)
    nt = min(a.shape[0] for a in raw.values())
    if nt == 0:
        raise ValueError(f"{path}: no complete output time yet")
    time = _output_times(path, par, cfg, nt, time_file)
    raw = {k: a[:nt] for k, a in raw.items()}
    dims = dict(Caer=("time", "alt", "type", "bin"), Ccond=("time", "alt", "type", "bin", "cond"),
                Cdry=("time", "alt", "type", "bin", "dry"), rad_c=("time", "alt", "type", "bin"),
                Cgas=("time", "alt", "gas"), Csat=("time", "alt", "cond"),
                Jhom_H2SO4=("time", "alt"), Jhom_S8=("time", "alt"), Jhet=("time", "alt", "bin"))

    ds = xr.Dataset(
        data_vars=dict(
            **{k: (dims[k], raw[k]) for k in raw},
            Temp=("alt", one("Temp.dat")),
            Pres=("alt", one("Pres.dat")),
            Cair=("alt", one("Cair.dat")),
            Keddy=("alt", one("Keddy.dat")),
        ),
        coords=dict(
            time=time,
            alt=one("alt.dat"),
            type=_names(TYPE_NAMES, Ntyp, "type"),
            bin=np.arange(1, Nbin + 1),
            cond=_names(COND_NAMES, Nspc, "cond"),
            dry=_names(DRY_NAMES, Nspd, "dry"),
            gas=_names(GAS_NAMES, Nspg, "gas"),
            rad=("bin", rad[:, 1]),
            rad_l=("bin", rad[:, 0]),
            rad_h=("bin", rad[:, 2]),
        ),
    )
    units = dict(Caer="m-3", Ccond="m-3", Cdry="m-3", rad_c="m", Cgas="m-3", Csat="m-3",
                 Jhom_H2SO4="m-3 s-1", Jhom_S8="m-3 s-1", Jhet="m-3 s-1",
                 Temp="K", Pres="Pa", Cair="m-3", Keddy="m2 s-1",
                 time="s", alt="m", rad="m", rad_l="m", rad_h="m")
    for k, u in units.items():
        ds[k].attrs["units"] = u

    ds.attrs.update(par)
    for k, v in cfg.items():
        # (NetCDF attributes: numbers, text, or a list of numbers)
        if isinstance(v, list) and not all(isinstance(x, (int, float)) for x in v):
            v = ", ".join(str(x) for x in v)
        ds.attrs[k] = v
    ds.attrs["name"] = re.sub(r"^output_", "", os.path.basename(path))
    # how far the run has got: the initial state plus one output every nint(intv/dtime) steps
    nout = max(1, int(round(par["intv"] / par["dtime"])))
    ds.attrs["n_times_expected"] = int(round(par["sim_time"] / par["dtime"])) // nout + 1
    ds.attrs["complete"] = int(nt >= ds.attrs["n_times_expected"])     # 1 = the run has finished
    ds.attrs["path"] = path

    if cache:
        try:
            ds.to_netcdf(fc)
        except Exception as e:                      # read-only directory etc.
            warnings.warn(f"cache not written: {e}")
    return ds


def read_budget(path):
    """budget.dat as a Dataset.

    total  (time, quantity)          column totals (m-2)
    change (time, process, quantity) change of the totals since the previous line by each process
    """
    if isinstance(path, xr.Dataset):
        path = path.attrs["path"]
    # line by line: the last line of a running model may be incomplete
    with open(os.path.join(path, "budget.dat")) as f:
        lines = [ln for ln in f if ln.endswith("\n") and ln.strip() and not ln.startswith("#")]
    rows = [ln.split() for ln in lines]
    if not rows:
        raise ValueError(f"{path}: budget.dat has no complete line yet")
    rows = [r for r in rows if len(r) == len(rows[0])]
    a = np.array(rows, dtype=float)
    nq = 3
    nproc = (a.shape[1] - 1 - nq) // nq
    procs = ["chemistry", "MSP influx", "microphysics", "diffusion", "advection", "boundary"]
    return xr.Dataset(
        dict(total=(("time", "quantity"), a[:, 1:1 + nq]),
             change=(("time", "process", "quantity"), a[:, 1 + nq:].reshape(-1, nproc, nq))),
        coords=dict(time=a[:, 0], quantity=["S atoms", "water equivalents", "core"],
                    process=_names(procs, nproc, "process")))


# ---------------------------------------------------------------------------
# selection helpers
# ---------------------------------------------------------------------------
def at_time(run, time=None):
    """One output time: None = the last one, otherwise the nearest to `time` (s)."""
    if "time" not in run.dims:
        return run
    if time is None:
        return run.isel(time=-1)
    return run.sel(time=time, method="nearest")


def last(obj, n=None, seconds=None):
    """The last part of a run (or of any array with a `time` dimension), time kept.

    n       : the last n outputs
    seconds : the outputs of the last `seconds` of model time, i.e. those with
              time >= (last time - seconds)
    Give one of the two; with neither everything is returned.
    """
    if n is not None and seconds is not None:
        raise ValueError("give n or seconds, not both")
    if n is not None:
        if n < 1:
            raise ValueError("n must be at least 1")
        return obj.isel(time=slice(-int(n), None))
    if seconds is not None:
        t = obj.time.values
        return obj.isel(time=t >= t[-1] - seconds)
    return obj


def average(obj, n=None, seconds=None):
    """Time mean over the last n outputs or the last `seconds` (see last()).

    obj is a run (the Dataset of load()) or any result with a `time` dimension.
    The result has no `time` dimension and can be used wherever one output time
    is expected: speck.moment(mean), speck.extinction(mean, ...),
    speckplot.number_profiles(mean), ...

    Two different things can be averaged:

      average(run, n=10)                         the state is averaged first; what is
                                                 computed from it afterwards belongs to
                                                 the mean particle population
      average(speck.effective_radius(run), n=10) the quantity is computed for every
                                                 output and then averaged

    They differ for quantities that are not linear in the state (radii, optics,
    cloud top). In a run, concentrations are averaged directly; the bin radius rad_c
    is averaged so that the particle volume of the bin is kept:
    rad_c = (mean(Caer*rad_c^3)/mean(Caer))^(1/3). Outputs without a value (the
    nucleation rates of the initial state) are skipped.
    """
    part = last(obj, n, seconds)
    nt = part.sizes["time"]
    t = part.time.values
    mean = part.mean("time", keep_attrs=True)
    if isinstance(part, xr.Dataset) and "rad_c" in part and "Caer" in part:
        num = part.Caer.mean("time")
        vol = (part.Caer * part.rad_c ** 3).mean("time")
        with np.errstate(divide="ignore", invalid="ignore"):
            r = (vol / num) ** (1.0 / 3.0)
        mean["rad_c"] = r.where(num > 0, mean.rad_c).assign_attrs(part.rad_c.attrs)
    mean = mean.assign_coords(time=float(t.mean()))
    mean.attrs.update(time_start=float(t[0]), time_end=float(t[-1]), n_times=int(nt))
    return mean


def _select_types(da, types):
    if types is None:
        return da
    if isinstance(types, str):
        types = [types]
    return da.sel(type=list(types))


# ---------------------------------------------------------------------------
# composition
# ---------------------------------------------------------------------------
def _species_array(table, names, dim):
    return xr.DataArray([table[str(n)] for n in names], dims=dim, coords={dim: names})


def component_mass(run):
    """Mass concentration of every component in every bin (kg m-3).

    Returns (time, alt, type, bin, comp); comp = condensed species followed by the
    dry ones (H2SO4, H2O, S8, core).
    """
    mc = run.Ccond * _species_array(MOLAR_MASS, run.cond.values, "cond") / C_NA
    md = run.Cdry * _species_array(MOLAR_MASS, run.dry.values, "dry") / C_NA
    out = xr.concat([mc.rename(cond="comp"), md.rename(dry="comp")], dim="comp")
    out.attrs["units"] = "kg m-3"
    return out


def component_volume(run):
    """Volume concentration of every component in every bin (m3 m-3), from the bulk
    densities of the pure materials. Same layout as component_mass."""
    m = component_mass(run)
    v = m / _species_array(DENSITY, m.comp.values, "comp")
    v.attrs["units"] = "m3 m-3"
    return v


def mass_loading(run, types=None, by_type=False, by_comp=False):
    """Particle mass concentration (kg m-3), summed over the bins.

    by_type / by_comp keep the `type` / `comp` dimension instead of summing over it.
    """
    m = _select_types(component_mass(run), types).sum("bin")
    if not by_type:
        m = m.sum("type")
    if not by_comp:
        m = m.sum("comp")
    m.attrs["units"] = "kg m-3"
    return m


def column(da, run=None):
    """Vertical integral over the model column (levels are dz apart)."""
    dz = float(run.attrs["dz"]) if run is not None else float(np.diff(da.alt.values).mean())
    return da.sum("alt") * dz


def acid_weight_percent(run, types=("SA", "mix")):
    """H2SO4 weight percent of the H2SO4-H2O solution, all bins and the given types
    together: (time, alt). NaN where there is no solution."""
    c = _select_types(run.Ccond, types).sum(["type", "bin"])
    a = c.sel(cond="H2SO4") * MOLAR_MASS["H2SO4"]
    w = c.sel(cond="H2O") * MOLAR_MASS["H2O"]
    out = (100.0 * a / (a + w)).where(a + w > 0)
    out.attrs["units"] = "wt%"
    return out.drop_vars("cond", errors="ignore")


def mixing_ratio(run):
    """Gas volume mixing ratio (time, alt, gas)."""
    return run.Cgas / run.Cair


def saturation_ratio(run):
    """Cgas/Csat of every condensable species (time, alt, cond). Csat is the model's
    saturation concentration over the particles (for H2SO4: over the solution)."""
    g = run.Cgas.rename(gas="cond").assign_coords(cond=run.gas.values).sel(cond=run.cond.values)
    return g / run.Csat


# ---------------------------------------------------------------------------
# size distribution and its moments
# ---------------------------------------------------------------------------
def number_density(run, types=None, rmin=None, rmax=None, by_type=False):
    """Number concentration (m-3) summed over the bins.

    rmin, rmax : only particles whose mean bin radius rad_c is inside [rmin, rmax) (m)
    """
    n = _select_types(run.Caer, types)
    r = _select_types(run.rad_c, types)
    if rmin is not None:
        n = n.where(r >= rmin, 0.0)
    if rmax is not None:
        n = n.where(r < rmax, 0.0)
    n = n.sum("bin")
    if not by_type:
        n = n.sum("type")
    n.attrs["units"] = "m-3"
    return n


def moment(run, k, types=None, rmin=None, rmax=None, by_type=False):
    """k-th moment of the size distribution, M_k = integral r^k n(r) dr (m^k m-3).

    Every bin contributes Caer*rad_c**k, rad_c being the mean radius of the bin given
    by the model. M_0 is the number, 4 pi M_2 the surface area, 4/3 pi M_3 the volume.
    """
    n = _select_types(run.Caer, types)
    r = _select_types(run.rad_c, types)
    if rmin is not None:
        n = n.where(r >= rmin, 0.0)
    if rmax is not None:
        n = n.where(r < rmax, 0.0)
    m = (n * r ** k).sum("bin")
    if not by_type:
        m = m.sum("type")
    m.attrs["units"] = f"m{k} m-3" if k else "m-3"
    return m


def effective_radius(run, **kw):
    """Effective radius M_3/M_2 (m). Keyword arguments as for moment()."""
    m2 = moment(run, 2, **kw)
    out = (moment(run, 3, **kw) / m2).where(m2 > 0)
    out.attrs["units"] = "m"
    return out


def effective_variance(run, **kw):
    """Effective variance M_4 M_2 / M_3^2 - 1 (dimensionless)."""
    m2, m3, m4 = (moment(run, k, **kw) for k in (2, 3, 4))
    return (m4 * m2 / m3 ** 2 - 1.0).where(m3 > 0)


def mean_radius(run, **kw):
    """Number-mean radius M_1/M_0 (m)."""
    m0 = moment(run, 0, **kw)
    out = (moment(run, 1, **kw) / m0).where(m0 > 0)
    out.attrs["units"] = "m"
    return out


def size_distribution(run, types=None, by_type=True, kind="number"):
    """Size distribution on the bin grid.

    kind = "number"  : dN/dlnr (m-3)
           "surface" : dS/dlnr (m2 m-3)
           "volume"  : dV/dlnr (m3 m-3)
    The bin width is ln(rad_h/rad_l); surface and volume use the mean radius rad_c.
    Plot it against the coordinate `rad` (bin-centre radius).
    """
    n = _select_types(run.Caer, types)
    r = _select_types(run.rad_c, types)
    dlnr = np.log(run.rad_h / run.rad_l)
    if kind == "number":
        d, unit = n, "m-3"
    elif kind == "surface":
        d, unit = 4.0 * np.pi * r ** 2 * n, "m2 m-3"
    elif kind == "volume":
        d, unit = 4.0 / 3.0 * np.pi * r ** 3 * n, "m3 m-3"
    else:
        raise ValueError("kind must be 'number', 'surface' or 'volume'")
    d = d / dlnr
    if not by_type:
        d = d.sum("type")
    d.attrs["units"] = unit
    return d


# ---------------------------------------------------------------------------
# optics (Mie theory, PyMieScatt)
# ---------------------------------------------------------------------------
def _mie_homogeneous(m, wl_nm, radius):
    import PyMieScatt as ps
    q = ps.MieQ(complex(m), wl_nm, 2.0e9 * radius)
    return q[0], q[1], q[3]          # Qext, Qsca, g


def _mie_coreshell(m_core, m_shell, wl_nm, r_core, radius):
    """Qext, Qsca, g of a coated sphere, or None if PyMieScatt fails.

    MieQCoreShell overflows (NaN) for a very small core inside a large particle,
    e.g. a 3 nm core in a 10 micrometre drop at 550 nm.
    """
    import PyMieScatt as ps
    with np.errstate(all="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        q = ps.MieQCoreShell(complex(m_core), complex(m_shell), wl_nm, 2.0e9 * r_core, 2.0e9 * radius)
    q = (q[0], q[1], q[3])
    return q if np.all(np.isfinite(q)) else None


def extinction(run, wavelength, refractive_index, core="coreshell", core_species=("core",),
               shell_species=None, time=None, types=None, n_min=1.0e-6):
    """Extinction, scattering and absorption coefficients from Mie theory.

    wavelength       : wavelength (m)
    refractive_index : complex refractive index of every material at that wavelength,
                       e.g. {"H2SO4": 1.44, "H2O": 1.33, "S8": 2.0+0.01j, "core": 2.0+0.01j}
    core             : treatment of the core
                         "ignore"    the core is removed; a sphere of the shell material
                         "mixed"     core and shell mixed uniformly in one sphere
                         "coreshell" core in the centre, the shell as a concentric layer
    core_species     : components forming the core. Default: the model's dry core.
    shell_species    : components forming the shell. Default (None): every component
                       that is not in core_species.
                       Components are "H2SO4", "H2O", "S8" (condensed) and "core" (dry).
                       Any split is possible, e.g.
                         core_species=("core", "S8")                      sulfur inside the acid
                         core_species=("H2SO4", "H2O"), shell_species=("S8", "core")
                                                                          sulfur coating a droplet
                       A component in neither list is left out of the particle (its
                       volume is removed), like the core with core="ignore". It then
                       needs no refractive index.
    time             : output time (s, the nearest is used); None = last; "all" = every time
    types            : particle types to include (default all)
    n_min            : bins with fewer particles than this (m-3) are skipped

    Each bin is one particle size, the mean radius rad_c of the model. The volume
    fractions of the components come from their bulk densities; a mixture gets the
    volume-weighted mean refractive index. Where material is left out the radius is
    reduced so that its volume is taken out.

    Where the core-shell calculation of PyMieScatt fails (a tiny core in a large
    particle) the bin is treated as "mixed"; the number of such bins and the largest
    core volume fraction among them are in the attributes n_fallback and
    max_fallback_core_fraction of the result.

    Returns a Dataset on (alt, type) [and time]:
        ext, sca, abs  coefficients (m-1)
        g_sca          g weighted with the scattering coefficient (divide by sca for g)
    Sum over `type` for the total; see also single_scattering_albedo, optical_depth.
    """
    if core not in ("ignore", "mixed", "coreshell"):
        raise ValueError("core must be 'ignore', 'mixed' or 'coreshell'")
    sel = run if (isinstance(time, str) and time == "all") else at_time(run, time)
    vol = component_volume(sel)
    comps = [str(c) for c in vol.comp.values]
    core_species = [core_species] if isinstance(core_species, str) else list(core_species)
    if shell_species is None:
        shell_species = [c for c in comps if c not in core_species]
    shell_species = [shell_species] if isinstance(shell_species, str) else list(shell_species)
    unknown = [c for c in core_species + shell_species if c not in comps]
    if unknown:
        raise ValueError(f"unknown component {unknown}; the components are {comps}")
    both = [c for c in core_species if c in shell_species]
    if both:
        raise ValueError(f"{both} cannot be in core_species and shell_species at the same time")
    is_core = np.array([c in core_species for c in comps])
    is_shell = np.array([c in shell_species for c in comps])
    # material that takes part in the calculation (the core does not with "ignore")
    used = is_shell if core == "ignore" else (is_core | is_shell)
    missing = [c for c, u in zip(comps, used) if u and c not in refractive_index]
    if missing:
        raise KeyError(f"refractive_index needs a value for {missing}")
    m_comp = np.array([complex(refractive_index.get(c, np.nan)) for c in comps])

    caer = _select_types(sel.Caer, types)
    radc = _select_types(sel.rad_c, types)
    vol = _select_types(vol, types)
    lead = [d for d in ("time", "alt", "type") if d in caer.dims]
    N = caer.transpose(*lead, "bin").values
    R = radc.transpose(*lead, "bin").values
    V = vol.transpose(*lead, "bin", "comp").values

    wl_nm = wavelength * 1.0e9
    out = np.zeros((3,) + N.shape[:-1])          # ext, sca, g*sca
    n_fallback, f_fallback = 0, 0.0
    for idx in zip(*np.nonzero(N > n_min)):
        v_all = V[idx]
        vtot = v_all.sum()
        v_used = v_all[used].sum()
        if vtot <= 0.0 or v_used <= 0.0:
            continue
        # sphere of the material that is used: the rest is taken out of the model radius
        r = R[idx] * (v_used / vtot) ** (1.0 / 3.0)
        v_core = 0.0 if core == "ignore" else v_all[is_core].sum()
        v_shell = v_all[is_shell].sum()
        f_core = v_core / v_used                               # volume fraction of the core
        m_core = (v_all[is_core] @ m_comp[is_core]) / v_core if v_core > 0.0 else None
        m_shell = (v_all[is_shell] @ m_comp[is_shell]) / v_shell if v_shell > 0.0 else None
        m_mix = (v_all[used] @ m_comp[used]) / v_used

        if core != "coreshell":
            q = _mie_homogeneous(m_mix, wl_nm, r)              # "mixed", or shell only with "ignore"
        elif f_core < 1.0e-9:
            q = _mie_homogeneous(m_shell, wl_nm, r)            # no core
        elif f_core > 1.0 - 1.0e-9:
            q = _mie_homogeneous(m_core, wl_nm, r)             # no shell
        else:
            q = _mie_coreshell(m_core, m_shell, wl_nm, r * f_core ** (1.0 / 3.0), r)
            if q is None:
                q = _mie_homogeneous(m_mix, wl_nm, r)
                n_fallback += 1
                f_fallback = max(f_fallback, float(f_core))

        area = np.pi * r * r * N[idx]
        out[0][idx[:-1]] += q[0] * area
        out[1][idx[:-1]] += q[1] * area
        out[2][idx[:-1]] += q[2] * q[1] * area

    coords = {d: caer[d] for d in lead}
    ds = xr.Dataset(dict(ext=(lead, out[0]), sca=(lead, out[1]), g_sca=(lead, out[2])), coords=coords)
    ds["abs"] = ds.ext - ds.sca
    for k in ("ext", "sca", "abs", "g_sca"):
        ds[k].attrs["units"] = "m-1"
    ds.attrs.update(wavelength=wavelength, core=core, core_species=", ".join(core_species),
                    shell_species=", ".join(shell_species),
                    refractive_index=str({k: complex(v) for k, v in refractive_index.items()}),
                    dz=float(run.attrs["dz"]),
                    n_fallback=n_fallback, max_fallback_core_fraction=f_fallback)
    if f_fallback > 1.0e-3:
        warnings.warn(f"core-shell Mie failed for {n_fallback} bins with a core volume fraction up to "
                      f"{f_fallback:.1e}; they were treated as uniformly mixed")
    return ds


def _total(opt, name):
    da = opt[name]
    return da.sum("type") if "type" in da.dims else da


def single_scattering_albedo(opt):
    """sca/ext of all particle types together, from the result of extinction()."""
    ext = _total(opt, "ext")
    return (_total(opt, "sca") / ext).where(ext > 0)


def asymmetry_parameter(opt):
    """Scattering-weighted asymmetry parameter g of all types together."""
    sca = _total(opt, "sca")
    return (_total(opt, "g_sca") / sca).where(sca > 0)


def optical_depth(ext, dz=None):
    """Optical depth from the top of the model down to every level.

    ext : extinction coefficient with an `alt` dimension (m-1), or the Dataset
          returned by extinction() (all particle types are added)
    The levels are layers of thickness dz centred on `alt`. The returned array has
    the dimension `alt_face` (the Nz+1 layer boundaries): tau = 0 at the top
    boundary and the total optical depth at the bottom one.
    """
    if isinstance(ext, xr.Dataset):
        dz = ext.attrs.get("dz", dz)
        ext = _total(ext, "ext")
    alt = ext.alt.values
    if dz is None:
        dz = float(np.diff(alt).mean())
    e = ext.transpose(..., "alt")
    # cumulative sum from the top, then prepend 0 for the top boundary
    cum = np.cumsum(e.values[..., ::-1] * dz, axis=-1)[..., ::-1]
    tau = np.concatenate([cum, np.zeros(cum.shape[:-1] + (1,))], axis=-1)
    faces = np.concatenate([alt - 0.5 * dz, [alt[-1] + 0.5 * dz]])
    dims = [d for d in e.dims if d != "alt"] + ["alt_face"]
    coords = {d: e[d] for d in e.dims if d != "alt"}
    coords["alt_face"] = faces
    out = xr.DataArray(tau, dims=dims, coords=coords, name="tau")
    out.attrs["units"] = "1"
    return out


def total_optical_depth(ext, dz=None):
    """Optical depth of the whole model column: the extinction integrated over all
    levels. ext as for optical_depth(); a `time` dimension is kept, so with
    extinction(..., time="all") this is the time series of the optical depth.
    """
    tau = optical_depth(ext, dz).isel(alt_face=0, drop=True)
    return tau.rename("tau_total")


def cloud_top(ext, tau=1.0, dz=None):
    """Altitude (m) at which the optical depth counted from the top of the model
    reaches `tau` (default 1).

    ext : as for optical_depth(). The extinction is constant inside a layer, so the
    optical depth is linear between the layer boundaries and is interpolated
    linearly. NaN if the whole column is thinner than `tau`.
    """
    t = optical_depth(ext, dz)
    z = t.alt_face.values

    def find(col):                       # col: tau at the faces, decreasing with altitude
        if not col[0] >= tau:
            return np.nan
        # np.interp needs increasing x: go from the top down
        return float(np.interp(tau, col[::-1], z[::-1]))

    out = xr.apply_ufunc(find, t, input_core_dims=[["alt_face"]], vectorize=True)
    out.attrs.update(units="m", tau=tau)
    return out.rename("cloud_top")


# ---------------------------------------------------------------------------
# time scales of the processes
# ---------------------------------------------------------------------------
C_R = 8.31451                                             # J mol-1 K-1 (as in constants.f90)
COLLISION_DIAMETER = {"H2SO4": 4.4e-10, "H2O": 3.11e-10, "S8": 7.6e-10}   # m
ACCOMMODATION = {"H2SO4": 1.0, "H2O": 1.0, "S8": 0.1}                     # mass accommodation coefficient
PLANET_DEFAULTS = {"grav": 8.7, "M_air": 43.44e-3, "ita_air": 1.5e-5,     # Venus/CO2, as in params.f90
                   "ita_model": 0, "ita_T0": 273.0, "ita_S": 222.0}
SIGMA_S8_DEFAULT = 31.5e-3                                # N m-1


def planet_parameters(run):
    """grav, M_air and the viscosity settings of a run (&planet of config.nml, else
    the defaults of the model)."""
    return {k: run.attrs.get(f"planet.{k}", v) for k, v in PLANET_DEFAULTS.items()}


def air_viscosity(Temp, ita_air=1.5e-5, ita_model=0, ita_T0=273.0, ita_S=222.0, **_):
    """Dynamic viscosity (Pa s): constant, or Sutherland's law with ita_model = 1."""
    Temp = np.asarray(Temp, dtype=float)
    if ita_model == 1:
        return ita_air * (Temp / ita_T0) ** 1.5 * (ita_T0 + ita_S) / (Temp + ita_S)
    return np.full_like(Temp, ita_air)


def scale_height(Temp, M_air, grav):
    """Pressure scale height R T/(M g) (m)."""
    return C_R * np.asarray(Temp, dtype=float) / M_air / grav


def _slip(Temp, Pres, M_air, ita, rad):
    """Mean free path of air (Nz) and the Cunningham slip correction (Nz, Nbin)."""
    rho_a = M_air * Pres / (C_R * Temp)
    v_a = np.sqrt(8.0 * C_KB * Temp / np.pi / M_air * C_NA)
    lam = 2.0 * ita / rho_a / v_a
    kn = lam[:, None] / rad[None, :]
    return lam, 1.0 + kn * (1.249 + 0.42 * np.exp(-0.87 / kn))


def eddy_timescale(Temp, Keddy, M_air, grav):
    """Eddy mixing over one scale height, H^2/K (s). Arrays over the levels."""
    return scale_height(Temp, M_air, grav) ** 2 / np.asarray(Keddy, dtype=float)


def fall_speed(Temp, Pres, rad, rho_p, M_air, grav, ita):
    """Sedimentation speed (m s-1, positive downward), Stokes with slip correction.
    Returns (Nz, Nbin) for the radii `rad` (m) and the particle density rho_p."""
    _, G = _slip(Temp, Pres, M_air, ita, rad)
    return 2.0 * rho_p * grav * rad[None, :] ** 2 / ita[:, None] / 9.0 * G


def sedimentation_timescale(Temp, Pres, rad, rho_p, M_air, grav, ita):
    """Fall through one scale height, H/w_sed (s): (Nz, Nbin)."""
    return scale_height(Temp, M_air, grav)[:, None] / fall_speed(Temp, Pres, rad, rho_p, M_air, grav, ita)


def coagulation_kernel(Temp, Pres, rad, rho_p, M_air, grav, ita, gravitational=True):
    """Coagulation kernel (m3 s-1) between the radii `rad`: (Nz, Nbin, Nbin).

    Brownian coagulation with the Fuchs interpolation, plus gravitational
    collection (Pruppacher & Klett 11-85) unless gravitational is False; the same
    formulae as set_kernel in coagulation.f90, with one particle density.
    """
    T = Temp[:, None]
    _, G = _slip(Temp, Pres, M_air, ita, rad)
    r = rad[None, :]
    vol = 4.0 / 3.0 * np.pi * r ** 3
    D = C_KB * T * G / (6.0 * np.pi * r * ita[:, None])
    vp = np.sqrt(8.0 * C_KB * T / np.pi / vol / rho_p)
    lp = 8.0 * D / np.pi / vp
    delta = ((2.0 * r + lp) ** 3 - (4.0 * r ** 2 + lp ** 2) ** 1.5) / (6.0 * r * lp) - 2.0 * r
    ri, rj = r[:, :, None], r[:, None, :]
    r_sum = ri + rj
    D_sum = D[:, :, None] + D[:, None, :]
    alpha = 4.0 * np.pi * r_sum * D_sum
    beta = r_sum / (r_sum + np.sqrt(delta[:, :, None] ** 2 + delta[:, None, :] ** 2))
    gamma = 4.0 * D_sum / (r_sum * np.sqrt(vp[:, :, None] ** 2 + vp[:, None, :] ** 2))
    kernel = alpha / (beta + gamma)
    if gravitational:
        vf = 2.0 * rho_p * grav * r ** 2 / ita[:, None] / 9.0 * G
        p = np.minimum(ri, rj) / np.maximum(ri, rj)
        e_coll = p ** 2 / (2.0 * (1.0 + p) ** 2)
        kernel = kernel + e_coll * np.pi * r_sum ** 2 * np.abs(vf[:, :, None] - vf[:, None, :])
    return kernel


def coagulation_timescale(kernel, number, partners="larger"):
    """Time for a particle of bin i to be taken up by coagulation (s): (Nz, Nbin).

    1/sum_j K_ij N_j, with the number concentration `number` (Nz, Nbin) of all
    particle types together. partners = "larger": only partners at least as large as
    the particle itself (j >= i), i.e. collisions in which it is absorbed; "all":
    every partner. Infinite where there is no partner.
    """
    k = kernel
    if partners == "larger":
        k = np.triu(np.ones(kernel.shape[1:]))[None] * kernel
    elif partners != "all":
        raise ValueError("partners must be 'larger' or 'all'")
    rate = np.einsum("zij,zj->zi", k, number)
    with np.errstate(divide="ignore"):
        return np.where(rate > 0.0, 1.0 / rate, np.inf)


def surface_tension_sulfuric_acid(x, Temp):
    """Surface tension of the H2SO4-H2O solution (N m-1), Vehkamaki et al. (2002);
    x = H2SO4 mole fraction. As SurfTensionSulf in condensation.f90."""
    xw = 98.0 * x / (98.0 * x + 18.0 * (1.0 - x))
    a = 0.1184 - 0.11651 * xw + 0.76582 * xw ** 2 - 2.40909 * xw ** 3 + 2.95434 * xw ** 4 - 1.25852 * xw ** 5
    b = (-0.00015709 + 0.00040102 * xw - 0.00239950 * xw ** 2 + 0.007611235 * xw ** 3
         - 0.00937386 * xw ** 4 + 0.00389722 * xw ** 5)
    return a + Temp * b


def growth_timescale(Temp, Pres, Cgas, Csat, rad, M_air, m_q, d_q, alpha_q, rho_q, sigma):
    """Time scales of growth and evaporation by one condensing species: r/|dr/dt| (s).

    dr/dt = D omega m_q (Cgas - S Csat)/(N_A rho_q r): the diffusion coefficient D
    and the transition-regime correction omega of set_cond_transfer_rate, the Kelvin
    factor S = exp(2 sigma m_q/(r R T rho_q)). Only the volume of the species itself
    is counted (no water taken up with H2SO4) and latent heat is left out.

    Cgas, Csat, sigma : values on the levels (m-3, m-3, N m-1)
    Returns (tau_cond, tau_evap), each (Nz, Nbin); NaN where the particle of that
    size evaporates / grows instead.
    """
    T = Temp[:, None]
    r = rad[None, :]
    rho_a = M_air * Pres / (C_R * Temp)
    diff = 5.0 / 16.0 / C_NA / d_q ** 2 / rho_a * np.sqrt(C_R * Temp * M_air / 2.0 / np.pi * (m_q + M_air) / m_q)
    lam = M_air / np.pi / C_NA / d_q ** 2 / rho_a * np.sqrt(M_air / (M_air + m_q))
    kn = lam[:, None] / r
    omega = 1.0 / (1.0 + ((1.33 + 0.71 / kn) / (1.0 + 1.0 / kn) + 4.0 * (1.0 - alpha_q) / 3.0 / alpha_q) * kn)
    with np.errstate(over="ignore"):
        kelvin = np.exp(2.0 * np.broadcast_to(sigma, Temp.shape)[:, None] * m_q / (r * C_R * T * rho_q))
        drdt = diff[:, None] * omega * m_q * (Cgas[:, None] - kelvin * Csat[:, None]) / (C_NA * rho_q * r)
    with np.errstate(divide="ignore", invalid="ignore"):
        tau = r / np.abs(drdt)
    return np.where(drdt > 0.0, tau, np.nan), np.where(drdt < 0.0, tau, np.nan)


def timescales(run, time=None, rho_p=1800.0, gravitational=True, partners="larger", species=("H2SO4", "S8")):
    """Time scales of transport and microphysics for every level and bin radius.

    run     : a run (the output `time`, s, is used; None = last) or the result of
              average(run, ...)
    rho_p   : particle density for the fall speed and the coagulation kernel (kg m-3)
    gravitational, partners : see coagulation_kernel() and coagulation_timescale()
    species : condensing species for which growth and evaporation are computed

    The radii are the bin centres `rad`. Gravity, molar mass and viscosity are those
    of the run (&planet in config.nml), the molecular parameters those of the model.
    The surface tension is that of the H2SO4-H2O solution at the composition of the
    droplets of each level, and sigma_S8 of the run for sulfur.

    Returns a Dataset:
        eddy           (alt)       H^2/K
        sedimentation  (alt, bin)  H/w_sed
        coagulation    (alt, bin)  1/sum_j K_ij N_j
        cond_<species>, evap_<species> (alt, bin)  r/|dr/dt|
    all in seconds, with H the pressure scale height.
    """
    r = at_time(run, time)
    par = planet_parameters(r)
    T, P, rad = r.Temp.values, r.Pres.values, r.rad.values
    ita = air_viscosity(T, **par)
    M, g = par["M_air"], par["grav"]

    out = xr.Dataset(coords=dict(alt=r.alt, bin=r.bin, rad=r.rad))
    out["eddy"] = ("alt", eddy_timescale(T, r.Keddy.values, M, g))
    out["sedimentation"] = (("alt", "bin"), sedimentation_timescale(T, P, rad, rho_p, M, g, ita))
    kernel = coagulation_kernel(T, P, rad, rho_p, M, g, ita, gravitational=gravitational)
    number = r.Caer.sum("type").transpose("alt", "bin").values
    out["coagulation"] = (("alt", "bin"), coagulation_timescale(kernel, number, partners))

    # composition of the solution for its surface tension (pure acid where there is none)
    c = r.Ccond.sum(["type", "bin"])
    acid, water = c.sel(cond="H2SO4").values, c.sel(cond="H2O").values
    with np.errstate(divide="ignore", invalid="ignore"):
        x = np.where(acid + water > 0.0, acid / (acid + water), 1.0)
    sigma = {"H2SO4": surface_tension_sulfuric_acid(x, T),
             "S8": float(r.attrs.get("microphysics.sigma_S8", SIGMA_S8_DEFAULT))}
    for sp in species:
        if sp not in sigma:
            raise ValueError(f"no growth time scale for {sp} (H2O follows the equilibrium with the solution)")
        tc, te = growth_timescale(T, P, r.Cgas.sel(gas=sp).values, r.Csat.sel(cond=sp).values, rad, M,
                                  MOLAR_MASS[sp], COLLISION_DIAMETER[sp], ACCOMMODATION[sp], DENSITY[sp], sigma[sp])
        out[f"cond_{sp}"] = (("alt", "bin"), tc)
        out[f"evap_{sp}"] = (("alt", "bin"), te)
    for v in out.data_vars:
        out[v].attrs["units"] = "s"
    out.attrs.update(rho_p=rho_p, gravitational=int(gravitational), partners=partners,
                     **{k: r.attrs[k] for k in ("name", "time_start", "time_end", "n_times") if k in r.attrs})
    if "time" in r.coords:
        out = out.assign_coords(time=r.time)
    return out


# ---------------------------------------------------------------------------
# several runs
# ---------------------------------------------------------------------------
def load_runs(paths, labels=None, **kw):
    """Read several output directories: {label: run}, in the given order.

    paths  : list of directories, a {label: directory} dict, or one glob pattern
             such as "../output/output_Exp1_SCN*" (sorted by name)
    labels : names of the cases (default: the directory name without "output_")
    Keyword arguments go to load().
    """
    import glob
    if isinstance(paths, dict):
        labels, paths = list(paths.keys()), list(paths.values())
    elif isinstance(paths, str):
        found = sorted(p for p in glob.glob(os.path.expanduser(paths)) if os.path.isdir(p))
        if not found:
            raise FileNotFoundError(f"no output directory matches {paths}")
        paths = found
    runs = [load(p, **kw) for p in paths]
    if labels is None:
        labels = [r.attrs["name"] for r in runs]
    if len(labels) != len(runs) or len(set(labels)) != len(labels):
        raise ValueError("one distinct label is needed for every run")
    return dict(zip(labels, runs))


def config_table(runs, only_different=True, ignore=("params.out_dir", "restart.rst_dir")):
    """Settings of several runs side by side (pandas DataFrame, one column per run).

    runs           : {label: run}, e.g. from load_runs()
    only_different : keep only the settings that are not the same in all runs
    ignore         : settings left out (paths that differ by construction)
    The rows are the entries of config.nml ("group.name") and of params.dat.
    """
    import pandas as pd
    skip = {"name", "path", "complete", "n_times_expected", "time_start", "time_end", "n_times"} | set(ignore)
    keys = []
    for r in runs.values():
        # (the entries of params.dat repeat those of the &params group)
        keys += [k for k in r.attrs if k not in keys and k not in skip and f"params.{k}" not in r.attrs]

    def text(v):
        return "" if v is None else str(np.asarray(v).tolist()) if isinstance(v, (list, tuple, np.ndarray)) else str(v)

    table = pd.DataFrame({label: [text(r.attrs.get(k)) for k in keys] for label, r in runs.items()}, index=keys)
    if only_different:
        table = table[table.nunique(axis=1) > 1]
    return table


def summary(runs, optics=None):
    """A few numbers of every run (pandas DataFrame, one row per run).

    runs   : {label: run}; each run one state, e.g. average(run, n=10) or
             at_time(run). A run that still has its `time` dimension is taken at
             its last output.
    optics : {label: result of extinction()} to add the optical depth and the
             cloud top (tau = 1)
    """
    import pandas as pd
    rows = {}
    for label, run in runs.items():
        r = at_time(run)
        m = column(mass_loading(r, by_comp=True), r)
        n01 = number_density(r, rmin=0.1e-6)
        reff = effective_radius(r)
        row = {
            "time (days)": float(r.time) / 86400.0 if "time" in r.coords else np.nan,
            "column mass (g m-2)": 1.0e3 * float(m.sum()),
        }
        for c in m.comp.values:
            row[f"  {c} (g m-2)"] = 1.0e3 * float(m.sel(comp=c))
        row["max N, r > 0.1 um (cm-3)"] = 1.0e-6 * float(n01.max())
        row["  at altitude (km)"] = 1.0e-3 * float(n01.alt[int(n01.argmax())])
        row["r_eff at 60 km (um)"] = 1.0e6 * float(reff.sel(alt=60.0e3, method="nearest"))
        if optics is not None and label in optics:
            row["optical depth"] = float(total_optical_depth(optics[label]))
            row["cloud top, tau = 1 (km)"] = 1.0e-3 * float(cloud_top(optics[label]))
        rows[label] = row
    return pd.DataFrame(rows).T
