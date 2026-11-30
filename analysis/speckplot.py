"""Standard plots of SPECK output (matplotlib), built on speck.py.

Every function takes an optional `ax`, draws into it and returns it, so the panels
can be arranged freely in a notebook:

    fig, axs = plt.subplots(1, 3, figsize=(12, 4), sharey=True)
    speckplot.gas_profiles(run, ax=axs[0])
    speckplot.number_profiles(run, ax=axs[1])
    speckplot.mass_profiles(run, ax=axs[2])

Plot units: altitude km, radius micrometre, number cm-3, time Earth days.
Functions with `time=` use the last output when it is None, otherwise the output
nearest to that time (s).
"""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.ticker import LogLocator

import speck

DAY = 86400.0
TYPE_COLORS = {"S8": "tab:orange", "SA": "tab:blue", "mix": "tab:green"}
COMP_COLORS = {"H2SO4": "tab:blue", "H2O": "tab:cyan", "S8": "tab:orange", "core": "tab:gray"}
GAS_COLORS = COMP_COLORS
CMAP = "YlGnBu_r"            # colour map of the two-dimensional plots


def filled_contours(ax, x, y, z, log=True, decades=8, per_decade=2, levels=20, cmap=None, label="",
                    vmax=None, **kw):
    """Filled contours (ax.contourf) of z(y, x) with a colour bar.

    log        : logarithmic levels over `decades` below the maximum, `per_decade`
                 levels in each; smaller values (and zeros) get the lowest colour
    levels     : number of levels (or the levels themselves) when log is False
    vmax       : top of the logarithmic scale (default: the maximum of z); give the
                 same value to several panels to make their colours comparable
    Further keyword arguments go to ax.contourf.
    """
    cmap = cmap or CMAP
    z = np.asarray(z, dtype=float)
    if log:
        if vmax is None:
            vmax = np.nanmax(z)
        if not np.isfinite(vmax) or vmax <= 0.0:
            raise ValueError("nothing positive to plot on a logarithmic scale")
        top = np.ceil(np.log10(vmax) * per_decade) / per_decade
        lev = 10.0 ** (top - np.arange(decades * per_decade, -1, -1) / per_decade)
        z = np.where(np.isnan(z), np.nan, np.clip(z, lev[0], None))
        cf = ax.contourf(x, y, np.clip(z, None, lev[-1]), levels=lev, norm=LogNorm(vmin=lev[0], vmax=lev[-1]),
                         cmap=cmap, **kw)
        cb = ax.figure.colorbar(cf, ax=ax, label=label, ticks=LogLocator(base=10.0, numticks=decades + 2))
    else:
        cf = ax.contourf(x, y, z, levels=levels, cmap=cmap, **kw)
        cb = ax.figure.colorbar(cf, ax=ax, label=label)
    cb.minorticks_off()
    return cf


def panel_grid(n, ncols=None, panel=(5.4, 4.2), **kw):
    """A figure with n panels laid out in a grid: (fig, list of the n axes).

    A single column is used only for one panel; three or more rows always come
    with at least two columns. By default: up to 2 panels side by side, 2 columns
    up to 4 panels, 3 columns up to 9, then 4. Unused cells of the grid are hidden.

    ncols : number of columns, to override the default
    panel : width and height of one panel (inch)
    Keyword arguments (sharex, sharey, ...) go to plt.subplots.
    """
    if ncols is None:
        ncols = n if n <= 2 else 2 if n <= 4 else 3 if n <= 9 else 4
    ncols = max(1, min(ncols, n))
    nrows = -(-n // ncols)
    fig, axs = plt.subplots(nrows, ncols, figsize=(panel[0] * ncols, panel[1] * nrows), squeeze=False, **kw)
    axs = list(axs.flat)
    for ax in axs[n:]:
        ax.set_visible(False)
    return fig, axs[:n]


def _ax(ax):
    return ax if ax is not None else plt.gca()


def run_label(run):
    return run.attrs.get("name", "")


def time_label(run_at_time):
    """Label of one output time, or of the averaging period of speck.average()."""
    a = run_at_time.attrs
    if a.get("n_times", 1) > 1 and "time" not in run_at_time.dims:
        return f"mean of t = {a['time_start'] / DAY:.1f}–{a['time_end'] / DAY:.1f} d ({a['n_times']} outputs)"
    t = float(run_at_time.time)
    return f"t = {t / DAY:.1f} d"


def _alt_axis(ax):
    ax.set_ylabel("altitude (km)")
    ax.grid(alpha=0.3)


def profile(da, ax=None, scale=1.0, logx=True, **kw):
    """One vertical profile: a DataArray with only the `alt` dimension."""
    ax = _ax(ax)
    ax.plot(da.values * scale, da.alt.values * 1.0e-3, **kw)
    if logx:
        ax.set_xscale("log")
    _alt_axis(ax)
    return ax


# ---------------------------------------------------------------------------
# background atmosphere (does not change with time)
# ---------------------------------------------------------------------------
def temperature_profile(run, ax=None, **kw):
    """Temperature (K)."""
    ax = profile(run.Temp, ax, logx=False, **kw)
    ax.set_xlabel("temperature (K)")
    return ax


def pressure_profile(run, ax=None, **kw):
    """Pressure (bar)."""
    ax = profile(run.Pres, ax, 1.0e-5, **kw)
    ax.set_xlabel("pressure (bar)")
    return ax


def keddy_profile(run, ax=None, **kw):
    """Eddy diffusion coefficient (m2 s-1)."""
    ax = profile(run.Keddy, ax, **kw)
    ax.set_xlabel("eddy diffusion coefficient (m$^2$ s$^{-1}$)")
    return ax


def atmosphere(run, axs=None, **kw):
    """Temperature, pressure and eddy diffusion coefficient side by side.

    axs : three axes; a new figure is made when it is None. Returns the axes.
    """
    if axs is None:
        _, axs = plt.subplots(1, 3, figsize=(11, 4.5), sharey=True)
    temperature_profile(run, axs[0], **kw)
    pressure_profile(run, axs[1], **kw)
    keddy_profile(run, axs[2], **kw)
    for ax in axs[1:]:
        ax.set_ylabel("")
    return axs


# ---------------------------------------------------------------------------
# profiles of one output time
# ---------------------------------------------------------------------------
def gas_profiles(run, time=None, ax=None, gases=None, saturation=True, **kw):
    """Gas mixing ratios (ppm); dashed: mixing ratio at saturation over the particles."""
    ax = _ax(ax)
    r = speck.at_time(run, time)
    vmr = speck.mixing_ratio(r)
    for g in (gases or list(r.gas.values)):
        c = GAS_COLORS.get(str(g))
        profile(vmr.sel(gas=g), ax, 1.0e6, color=c, label=str(g), **kw)
        if saturation and g in r.cond.values:
            profile(r.Csat.sel(cond=g) / r.Cair, ax, 1.0e6, color=c, ls="--", lw=1)
    ax.set_xlabel("mixing ratio (ppm)")
    ax.set_xlim(1.0e-6, 1.0e3)
    ax.legend(fontsize=8)
    ax.set_title(time_label(r), fontsize=9)
    return ax


def number_profiles(run, time=None, ax=None, rmin=None, total=True, **kw):
    """Number concentration (cm-3) of each particle type.

    rmin : only particles with a radius above this value (m)
    """
    ax = _ax(ax)
    r = speck.at_time(run, time)
    n = speck.number_density(r, rmin=rmin, by_type=True)
    for t in n.type.values:
        profile(n.sel(type=t), ax, 1.0e-6, color=TYPE_COLORS.get(str(t)), label=str(t), **kw)
    if total:
        profile(n.sum("type"), ax, 1.0e-6, color="k", lw=1, ls=":", label="total")
    ax.set_xlabel("number (cm$^{-3}$)" + (f", r > {rmin * 1e6:g} µm" if rmin else ""))
    ax.set_xlim(1.0e-3, None)
    ax.legend(fontsize=8)
    ax.set_title(time_label(r), fontsize=9)
    return ax


def mass_profiles(run, time=None, ax=None, types=None, **kw):
    """Mass concentration (mg m-3) of each component of the particles."""
    ax = _ax(ax)
    r = speck.at_time(run, time)
    m = speck.mass_loading(r, types=types, by_comp=True)
    for c in m.comp.values:
        profile(m.sel(comp=c), ax, 1.0e6, color=COMP_COLORS.get(str(c)), label=str(c), **kw)
    profile(m.sum("comp"), ax, 1.0e6, color="k", lw=1, ls=":", label="total")
    ax.set_xlabel("mass (mg m$^{-3}$)")
    ax.set_xlim(1.0e-6, None)
    ax.legend(fontsize=8)
    ax.set_title(time_label(r), fontsize=9)
    return ax


def radius_profiles(run, time=None, ax=None, types=None, **kw):
    """Effective radius and number-mean radius (µm)."""
    ax = _ax(ax)
    r = speck.at_time(run, time)
    profile(speck.effective_radius(r, types=types), ax, 1.0e6, label="effective radius", **kw)
    profile(speck.mean_radius(r, types=types), ax, 1.0e6, ls="--", label="mean radius", **kw)
    ax.set_xlabel("radius (µm)")
    ax.legend(fontsize=8)
    ax.set_title(time_label(r), fontsize=9)
    return ax


def nucleation_profiles(run, time=None, ax=None, **kw):
    """Nucleation rates (cm-3 s-1): homogeneous H2SO4 and S8, heterogeneous (all bins)."""
    ax = _ax(ax)
    r = speck.at_time(run, time)
    profile(r.Jhom_H2SO4, ax, 1.0e-6, color=COMP_COLORS["H2SO4"], label="homogeneous H2SO4", **kw)
    profile(r.Jhom_S8, ax, 1.0e-6, color=COMP_COLORS["S8"], label="homogeneous S8", **kw)
    profile(r.Jhet.sum("bin"), ax, 1.0e-6, color="tab:green", label="heterogeneous", **kw)
    ax.set_xlabel("nucleation rate (cm$^{-3}$ s$^{-1}$)")
    ax.set_xlim(1.0e-8, None)
    ax.legend(fontsize=8)
    ax.set_title(time_label(r), fontsize=9)
    return ax


def extinction_profile(opt, ax=None, by_type=True, cloud_top_tau=1.0, **kw):
    """Extinction coefficient (km-1) from speck.extinction(); the horizontal line is
    the cloud top (optical depth `cloud_top_tau` from above; None = no line)."""
    ax = _ax(ax)
    if "time" in opt.dims:
        opt = opt.isel(time=-1)
    if by_type and "type" in opt.dims:
        for t in opt.type.values:
            profile(opt.ext.sel(type=t), ax, 1.0e3, color=TYPE_COLORS.get(str(t)), label=str(t), **kw)
    profile(opt.ext.sum("type") if "type" in opt.dims else opt.ext, ax, 1.0e3, color="k", lw=1, ls=":", label="total")
    if cloud_top_tau is not None:
        zt = float(speck.cloud_top(opt, tau=cloud_top_tau))
        if np.isfinite(zt):
            ax.axhline(zt * 1.0e-3, color="k", lw=0.8)
            ax.annotate(f"τ = {cloud_top_tau:g}: {zt * 1e-3:.1f} km", (0.98, zt * 1.0e-3), xycoords=("axes fraction", "data"),
                        ha="right", va="bottom", fontsize=8)
    ax.set_xlabel(f"extinction (km$^{{-1}}$), λ = {opt.attrs['wavelength'] * 1e6:g} µm")
    ax.set_xlim(1.0e-6, None)
    ax.legend(fontsize=8)
    return ax


# ---------------------------------------------------------------------------
# size distribution
# ---------------------------------------------------------------------------
_KIND = {"number": ("dN/dlnr (cm$^{-3}$)", 1.0e-6),
         "surface": ("dS/dlnr (µm$^2$ cm$^{-3}$)", 1.0e6),
         "volume": ("dV/dlnr (µm$^3$ cm$^{-3}$)", 1.0e12)}


def size_distribution(run, alt, time=None, ax=None, kind="number", types=None, total=True, **kw):
    """Size distribution at one altitude (m; the nearest level is used), by type."""
    ax = _ax(ax)
    r = speck.at_time(run, time).sel(alt=alt, method="nearest")
    d = speck.size_distribution(r, types=types, kind=kind)
    label, scale = _KIND[kind]
    x = r.rad.values * 1.0e6
    for t in d.type.values:
        ax.plot(x, d.sel(type=t).values * scale, color=TYPE_COLORS.get(str(t)), label=str(t), **kw)
    if total:
        ax.plot(x, d.sum("type").values * scale, color="k", lw=1, ls=":", label="total")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("radius (µm)")
    ax.set_ylabel(label)
    top = float(d.sum("type").max()) * scale
    if top > 0:
        ax.set_ylim(top * 1.0e-8, top * 3.0)
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8)
    ax.set_title(f"{float(r.alt) * 1e-3:.0f} km, {time_label(r)}", fontsize=9)
    return ax


def size_distribution_map(run, time=None, ax=None, kind="number", types=None, decades=8, **kw):
    """Size distribution as a function of radius and altitude (all given types added).

    Filled contours; keyword arguments (cmap, per_decade, ...) go to filled_contours.
    """
    ax = _ax(ax)
    r = speck.at_time(run, time)
    d = speck.size_distribution(r, types=types, kind=kind, by_type=False)
    label, scale = _KIND[kind]
    z = d.transpose("alt", "bin").values * scale
    filled_contours(ax, r.rad.values * 1.0e6, r.alt.values * 1.0e-3, z, decades=decades, label=label, **kw)
    ax.set_xscale("log")
    ax.set_xlabel("radius (µm)")
    ax.set_ylabel("altitude (km)")
    ax.set_title(time_label(r), fontsize=9)
    return ax


# ---------------------------------------------------------------------------
# time evolution
# ---------------------------------------------------------------------------
def time_height(da, ax=None, scale=1.0, log=True, decades=8, label="", **kw):
    """Time-altitude section of a DataArray with the dimensions (time, alt).

    Filled contours; keyword arguments (cmap, levels, per_decade, ...) go to filled_contours.
    """
    ax = _ax(ax)
    z = da.transpose("alt", "time").values * scale
    filled_contours(ax, da.time.values / DAY, da.alt.values * 1.0e-3, z, log=log, decades=decades, label=label, **kw)
    ax.set_xlabel("time (Earth days)")
    ax.set_ylabel("altitude (km)")
    return ax


def timeseries(da, ax=None, scale=1.0, logy=False, **kw):
    """Time series of a DataArray with only the `time` dimension."""
    ax = _ax(ax)
    ax.plot(da.time.values / DAY, da.values * scale, **kw)
    if logy:
        ax.set_yscale("log")
    ax.set_xlabel("time (Earth days)")
    ax.grid(alpha=0.3)
    return ax


def budget(run, quantity="S atoms", ax=None):
    """Change of a column total between outputs, split by process (budget.dat).

    quantity: "S atoms", "water equivalents" or "core". Shown relative to the total,
    so the microphysics line is the conservation error (round-off level if all is well).
    """
    ax = _ax(ax)
    b = speck.read_budget(run)
    tot = b.total.sel(quantity=quantity)
    for p in b.process.values:
        y = np.abs(b.change.sel(quantity=quantity, process=p) / tot).values
        ax.plot(b.time.values / DAY, np.where(y > 0, y, np.nan), label=str(p),
                lw=2 if p == "microphysics" else 1)
    ax.set_yscale("log")
    ax.set_xlabel("time (Earth days)")
    ax.set_ylabel(f"|change| / total, {quantity}")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8)
    return ax


# ---------------------------------------------------------------------------
# time scales
# ---------------------------------------------------------------------------
TIMESCALE_STYLE = {
    "eddy": dict(color="k", label="eddy diffusion"),
    "sedimentation": dict(color="tab:orange", label="sedimentation"),
    "coagulation": dict(color="tab:red", label="coagulation"),
    "cond_H2SO4": dict(color="tab:blue", label="condensation (H$_2$SO$_4$)"),
    "evap_H2SO4": dict(color="tab:blue", ls="--", label="evaporation (H$_2$SO$_4$)"),
    "cond_S8": dict(color="tab:olive", label="condensation (S$_8$)"),
    "evap_S8": dict(color="tab:olive", ls="--", label="evaporation (S$_8$)"),
}


def timescales(ts, radius, ax=None, processes=None, marks=True, legend=True, **kw):
    """Time scales of transport and microphysics against altitude for one particle size.

    ts        : result of speck.timescales()
    radius    : particle radius (m); the bin with the nearest centre is used
    processes : names of the variables of `ts` to draw (default: all)
    marks     : thin vertical lines at one day, one month (30 d) and one year
    """
    ax = _ax(ax)
    i = int(np.argmin(np.abs(np.log(ts.rad.values / radius))))
    z = ts.alt.values * 1.0e-3
    for name in (processes or list(ts.data_vars)):
        da = ts[name]
        x = da.values if "bin" not in da.dims else da.isel(bin=i).values
        style = dict(TIMESCALE_STYLE.get(name, dict(label=name)))
        style.update(kw)
        ax.plot(np.where(np.isfinite(x), x, np.nan), z, **style)
    if marks:
        for t, ls in ((DAY, "-"), (30 * DAY, "--"), (365 * DAY, ":")):
            ax.axvline(t, color="gray", lw=0.8, ls=ls, zorder=0)
    ax.set_xscale("log")
    ax.set_xlim(1.0e-2, 1.0e14)
    ax.set_xlabel("time scale (s)")
    _alt_axis(ax)
    r = ts.rad.values[i]
    ax.set_title(f"r = {r * 1e9:.3g} nm" if r < 1.0e-7 else f"r = {r * 1e6:.3g} µm", fontsize=9)
    if legend:
        ax.legend(fontsize=7)
    return ax


# ---------------------------------------------------------------------------
# several runs in one plot
# ---------------------------------------------------------------------------
CASE_COLORS = ["#003a7d", "#9d2c00", "#999933", "#0b81a2", "#7E4794", "#44AA99", "#CC6677", "#DDCC77", "#88CCEE"]
CASE_LINESTYLES = ["-", "--", ":", "-."]


def case_style(i):
    """Colour and line style of the i-th case (0, 1, 2, ...)."""
    return dict(color=CASE_COLORS[i % len(CASE_COLORS)], ls=CASE_LINESTYLES[i % len(CASE_LINESTYLES)])


def compare_profiles(runs, quantity, ax=None, scale=1.0, logx=True, xlabel="", legend=True, **kw):
    """The same vertical profile of several runs in one panel.

    runs     : {label: run}; each run one state (speck.average(run, ...), or a run
               with `time`, of which the last output is used)
    quantity : function giving the profile of one run, a DataArray over `alt`,
               e.g.  lambda r: speck.number_density(r, rmin=0.1e-6)
    """
    ax = _ax(ax)
    for i, (label, run) in enumerate(runs.items()):
        style = case_style(i)
        style.update(kw)
        profile(quantity(speck.at_time(run)), ax, scale, logx, label=label, **style)
    ax.set_xlabel(xlabel)
    if legend:
        ax.legend(fontsize=8)
    return ax


def compare_size_distributions(runs, alt, ax=None, kind="number", types=None, legend=True, **kw):
    """Size distribution (all given particle types added) of several runs at one altitude (m)."""
    ax = _ax(ax)
    label_y, scale = _KIND[kind]
    top = 0.0
    for i, (label, run) in enumerate(runs.items()):
        r = speck.at_time(run).sel(alt=alt, method="nearest")
        d = speck.size_distribution(r, types=types, kind=kind, by_type=False)
        style = case_style(i)
        style.update(kw)
        ax.plot(r.rad.values * 1.0e6, d.values * scale, label=label, **style)
        top = max(top, float(d.max()) * scale)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("radius (µm)")
    ax.set_ylabel(label_y)
    if top > 0:
        ax.set_ylim(top * 1.0e-8, top * 3.0)
    ax.grid(alpha=0.3)
    ax.set_title(f"{float(r.alt) * 1e-3:.0f} km", fontsize=9)
    if legend:
        ax.legend(fontsize=8)
    return ax


def compare_timeseries(runs, quantity, ax=None, scale=1.0, logy=False, ylabel="", legend=True, **kw):
    """The same time series of several runs in one panel.

    runs     : {label: run} with the `time` dimension (not averaged)
    quantity : function giving a DataArray over `time`,
               e.g.  lambda r: speck.column(speck.mass_loading(r), r)
    """
    ax = _ax(ax)
    for i, (label, run) in enumerate(runs.items()):
        style = case_style(i)
        style.update(kw)
        timeseries(quantity(run), ax, scale, logy, label=label, **style)
    ax.set_ylabel(ylabel)
    if legend:
        ax.legend(fontsize=8)
    return ax


def compare_size_distribution_maps(runs, kind="number", types=None, ncols=None, decades=8, panel=(5.4, 4.2), **kw):
    """Size distribution against radius and altitude, one panel per run.

    All given particle types are added (types=None: the total of all particles).
    The panels share one colour scale (the largest value of all runs at the top), so
    the colours can be compared directly. Layout as panel_grid(). Returns (fig, axs).

    runs : {label: run}; each run one state (speck.average(run, ...), or a run with
           `time`, of which the last output is used)
    Further keyword arguments (cmap, per_decade, ...) go to filled_contours.
    """
    _, scale = _KIND[kind]
    states = {label: speck.at_time(run) for label, run in runs.items()}
    vmax = max(float(speck.size_distribution(r, types=types, kind=kind, by_type=False).max()) for r in states.values()) * scale
    fig, axs = panel_grid(len(states), ncols=ncols, panel=panel)
    for ax, (label, r) in zip(axs, states.items()):
        size_distribution_map(r, ax=ax, kind=kind, types=types, decades=decades, vmax=vmax, **kw)
        ax.set_title(f"{label}, {ax.get_title()}", fontsize=9)
    fig.tight_layout()
    return fig, axs
