#!/usr/bin/env python3
"""
site_map_meteo.py -- station position, terrain map and meteorological context of the ELF registration.

 1. reads the station position (lat/lon) from the 64-byte header of a .dat file
 2. terrain map (hillshade + contours + 5/10/15/20 km rings) with the mean wind arrow and a wind rose,
    optional 3D surface
 3. meteorological data (Open-Meteo, hourly) for the days found in DATA_ROOT:
      - one subplot per variable, one thin trace per day (different colours) over the UTC hour of the
        day, bold black = mean of the days   -> meteo_days.png
      - the same data as one continuous time series (+ earthquakes) -> meteo_period.png
 4. optional earthquake list (USGS catalogue): regional + large global events

Needs internet:   pip install numpy requests pillow matplotlib
Run:              python site_map_meteo.py
Elevation: AWS "Terrarium" tiles (global DEM).  Weather: Open-Meteo archive (ERA5), recent days from
the Open-Meteo historical-forecast API.  Earthquakes: USGS FDSN event service.
"""
import io
import math
import os
import re
import sys
import warnings

import numpy as np
import requests
from PIL import Image
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from matplotlib.colors import LightSource
from matplotlib.patches import Circle

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

# =============================================================================
#                              CONFIGURATION
# =============================================================================
# ---- data / position --------------------------------------------------------
DATA_ROOT      = 'egzotakert'     # folder with the YYYYMMDD directories (as in cfg_schumann.py)
HEADER_FILE    = None             # a specific .dat file; None = first .dat found under DATA_ROOT
HEMISPHERE     = (+1, +1)         # (lat sign, lon sign): the header has no hemisphere flags; N/E = +1, +1
LAT_LON_OVERRIDE = None           # e.g. (47.29101, 17.66050) to skip the header
DAYS           = None             # None = all YYYYMMDD folders in DATA_ROOT, or ['20261110', ...]
PERIOD_OVERRIDE = None            # e.g. ('2026-11-10', '2026-11-14') if DATA_ROOT is not available
OUT_DIR        = 'site_map'       # output folder (relative to this script)

# ---- terrain map ------------------------------------------------------------
HALF_KM        = 25               # half-width of the map [km]; must be > the largest ring
ZOOM           = 12               # DEM tile zoom: 12 ~ 26 m/px at 47 N (11: 52 m/px, faster)
RINGS_KM       = (5, 10, 15, 20)
CONTOUR_STEP_M = 20               # thin contours; every 5th one is drawn bold and labelled
VERT_EXAG      = 8                # hillshade vertical exaggeration
LINE_AZIMUTHS_DEG = ()            # dashed lines through the site, e.g. (12.0,) = direction of a power line
MAKE_3D        = True
DEM_CACHE      = 'dem_cache'      # downloaded tiles are kept here (relative to OUT_DIR)

# ---- meteorology ------------------------------------------------------------
# (Open-Meteo variable, label, unit, kind)   kind: 'line' or 'dir' (wind direction, circular mean)
WIND_UNIT      = 'ms'             # 'ms', 'kmh', 'kn', 'mph' (wind speed and gusts)
METEO_VARS = (
    ('wind_speed_10m',       'Wind speed 10 m',      'm/s', 'line'),
    ('wind_gusts_10m',       'Wind gusts 10 m',      'm/s', 'line'),
    ('wind_direction_10m',   'Wind direction (from)', '°',  'dir'),
    ('pressure_msl',         'Pressure (sea level)', 'hPa', 'line'),
    ('temperature_2m',       'Temperature 2 m',      '°C',  'line'),
    ('relative_humidity_2m', 'Relative humidity',    '%',   'line'),
)
ARCHIVE_URL      = 'https://archive-api.open-meteo.com/v1/archive'
HISTFORECAST_URL = 'https://historical-forecast-api.open-meteo.com/v1/forecast'

# ---- earthquakes (USGS catalogue) ---------------------------------------------
SEISMIC              = True
QUAKE_REGIONAL_KM    = 500        # regional events within this radius ...
QUAKE_REGIONAL_MINMAG = 2.0       # ... above this magnitude
QUAKE_GLOBAL_MINMAG  = 5.5        # worldwide events above this magnitude
# =============================================================================

TERRARIUM = 'https://s3.amazonaws.com/elevation-tiles-prod/terrarium/{z}/{x}/{y}.png'
USGS_URL = 'https://earthquake.usgs.gov/fdsnws/event/1/query'
WIND_UNIT_LABEL = {'ms': 'm/s', 'kmh': 'km/h', 'kn': 'kn', 'mph': 'mph'}


# ---------------------------------------------------------------------------
#                           position from the header
# ---------------------------------------------------------------------------
def read_site_from_header(path):
    """Station position from the 64-byte header: bytes 52-55 = latitude (deg, min, sec, 1/100 sec),
    bytes 56-59 = longitude (same layout). Returns (lat, lon) in decimal degrees."""
    with open(path, 'rb') as f:
        h = f.read(64)
    lat = h[52] + h[53] / 60.0 + (h[54] + h[55] / 100.0) / 3600.0
    lon = h[56] + h[57] / 60.0 + (h[58] + h[59] / 100.0) / 3600.0
    if not (0 <= lat <= 90 and 0 <= lon <= 180):
        raise ValueError(f'header position out of range: {lat}, {lon}')
    return HEMISPHERE[0] * lat, HEMISPHERE[1] * lon


def find_days(root):
    if not os.path.isdir(root):
        return []
    days = sorted(d for d in os.listdir(root)
                  if re.fullmatch(r'\d{8}', d) and os.path.isdir(os.path.join(root, d)))
    return [d for d in days if DAYS is None or d in DAYS]


def find_header_file(root, days):
    if HEADER_FILE:
        return HEADER_FILE
    for d in days:
        files = sorted(f for f in os.listdir(os.path.join(root, d)) if f.lower().endswith('.dat'))
        if files:
            return os.path.join(root, d, files[0])
    return None


# ---------------------------------------------------------------------------
#                                 terrain
# ---------------------------------------------------------------------------
def deg2tile(lat, lon, z):
    n = 2 ** z
    x = (lon + 180) / 360 * n
    y = (1 - math.asinh(math.tan(math.radians(lat))) / math.pi) / 2 * n
    return x, y


def fetch_dem(lat, lon, half_km, zoom, cache_dir):
    """Elevation grid (m) of a square box around the site from Terrarium tiles."""
    dlat = half_km / 111.32
    dlon = half_km / (111.32 * math.cos(math.radians(lat)))
    x0, y1 = deg2tile(lat - dlat, lon - dlon, zoom)
    x1, y0 = deg2tile(lat + dlat, lon + dlon, zoom)
    tx0, tx1, ty0, ty1 = int(x0), int(x1), int(y0), int(y1)
    os.makedirs(os.path.join(cache_dir, str(zoom)), exist_ok=True)
    rows = []
    for ty in range(ty0, ty1 + 1):
        row = []
        for tx in range(tx0, tx1 + 1):
            cf = os.path.join(cache_dir, str(zoom), f'{tx}_{ty}.png')
            if os.path.exists(cf):
                content = open(cf, 'rb').read()
            else:
                r = requests.get(TERRARIUM.format(z=zoom, x=tx, y=ty), timeout=30)
                r.raise_for_status()
                content = r.content
                open(cf, 'wb').write(content)
            a = np.asarray(Image.open(io.BytesIO(content)).convert('RGB'), dtype=float)
            row.append(a[..., 0] * 256 + a[..., 1] + a[..., 2] / 256 - 32768)
        rows.append(np.hstack(row))
    dem_full = np.vstack(rows)
    px0 = int(round((x0 - tx0) * 256)); px1 = int(round((x1 - tx0) * 256))
    py0 = int(round((y0 - ty0) * 256)); py1 = int(round((y1 - ty0) * 256))
    return dem_full[py0:py1, px0:px1]


def pixel_size_m(lat, zoom):
    return 156543.03392804097 * math.cos(math.radians(lat)) / 2 ** zoom


# ---------------------------------------------------------------------------
#                               meteorology
# ---------------------------------------------------------------------------
def _get_hourly(url, lat, lon, start, end):
    params = dict(latitude=lat, longitude=lon, start_date=start, end_date=end,
                  hourly=','.join(v[0] for v in METEO_VARS), wind_speed_unit=WIND_UNIT,
                  timezone='UTC')
    r = requests.get(url, params=params, timeout=60)
    j = r.json()
    if r.status_code != 200 or 'hourly' not in j:
        raise RuntimeError(j.get('reason', r.text[:200]) if isinstance(j, dict) else r.text[:200])
    return j['hourly']


def fetch_meteo(lat, lon, start, end):
    """Hourly meteo for [start, end] (ISO dates). ERA5 archive first; gaps (the last days are not in
    ERA5 yet) are filled from the historical-forecast API. Returns dict: time + one array per variable."""
    out, notes = None, []
    for name, url in (('ERA5 archive', ARCHIVE_URL), ('historical-forecast', HISTFORECAST_URL)):
        try:
            h = _get_hourly(url, lat, lon, start, end)
        except Exception as exc:
            print(f'  ! {name}: {exc}')
            continue
        t = np.array(h['time'], dtype='datetime64[m]')
        vals = {v[0]: np.array(h[v[0]], dtype=float) for v in METEO_VARS}      # None -> nan
        if out is None:
            out = dict(time=t, **vals)
            notes.append(name)
        else:                                                                   # fill gaps
            idx = {tt: i for i, tt in enumerate(t)}
            filled = False
            for k in vals:
                for i, tt in enumerate(out['time']):
                    if np.isnan(out[k][i]) and tt in idx and not np.isnan(vals[k][idx[tt]]):
                        out[k][i] = vals[k][idx[tt]]
                        filled = True
            if filled:
                notes.append(name)
        if not any(np.isnan(out[v[0]]).any() for v in METEO_VARS):
            break
    if out is not None:
        out['source'] = ' + '.join(notes)
    return out


def fetch_quakes(lat, lon, start, end):
    """Earthquakes from the USGS catalogue: regional (radius, min. magnitude) and large global events."""
    t1 = str(np.datetime64(end) + np.timedelta64(1, 'D'))
    events = []
    for kind, extra in (('regional', dict(latitude=lat, longitude=lon, maxradiuskm=QUAKE_REGIONAL_KM,
                                           minmagnitude=QUAKE_REGIONAL_MINMAG)),
                        ('global', dict(minmagnitude=QUAKE_GLOBAL_MINMAG))):
        r = requests.get(USGS_URL, timeout=60, params=dict(format='geojson', starttime=start,
                                                           endtime=t1, orderby='time-asc', **extra))
        r.raise_for_status()
        for f in r.json().get('features', []):
            p, g = f['properties'], f['geometry']['coordinates']
            if p.get('mag') is None:
                continue
            events.append(dict(kind=kind, t=np.datetime64(int(p['time']), 'ms').astype('datetime64[m]'),
                               mag=float(p['mag']), place=str(p.get('place', '')), lon=g[0], lat=g[1],
                               depth=g[2] if len(g) > 2 else np.nan))
    return events


# ---------------------------------------------------------------------------
#                                 plotting
# ---------------------------------------------------------------------------
def day_colors(n):
    if n <= 10:
        return [plt.cm.tab10(i) for i in range(n)]
    return [plt.cm.turbo(i / max(n - 1, 1)) for i in range(n)]


def day_label(d):
    return f'{d[:4]}-{d[4:6]}-{d[6:]}'


def wind_vector_mean(met):
    """Mean wind vector (towards which the air moves) and the direction it comes from."""
    if met is None:
        return None
    spd, dirn = met['wind_speed_10m'], met['wind_direction_10m']
    ok = np.isfinite(spd) & np.isfinite(dirn)
    if not ok.any():
        return None
    u = -spd[ok] * np.sin(np.radians(dirn[ok]))
    v = -spd[ok] * np.cos(np.radians(dirn[ok]))
    um, vm = u.mean(), v.mean()
    return um, vm, (math.degrees(math.atan2(-um, -vm)) + 360) % 360


def plot_map(lat, lon, dem, met, days, out_png):
    ny, nx = dem.shape
    xs = np.linspace(-HALF_KM, HALF_KM, nx)
    ys = np.linspace(HALF_KM, -HALF_KM, ny)
    X, Y = np.meshgrid(xs, ys)
    dx = pixel_size_m(lat, ZOOM)
    ext = [-HALF_KM, HALF_KM, -HALF_KM, HALF_KM]

    fig = plt.figure(figsize=(16, 7.5))
    ax = fig.add_subplot(1, 2, 1)
    ls = LightSource(azdeg=315, altdeg=40)
    ax.imshow(ls.hillshade(dem, vert_exag=VERT_EXAG, dx=dx, dy=dx), cmap='gray', extent=ext)
    im = ax.imshow(dem, cmap='terrain', alpha=0.55, extent=ext)
    lo = math.floor(dem.min() / CONTOUR_STEP_M) * CONTOUR_STEP_M
    levels = np.arange(lo, dem.max() + CONTOUR_STEP_M, CONTOUR_STEP_M)
    ax.contour(X, Y, dem, levels=levels, colors='k', linewidths=0.25)
    major = levels[(levels % (5 * CONTOUR_STEP_M)) == 0]
    if len(major):
        cs = ax.contour(X, Y, dem, levels=major, colors='k', linewidths=0.8)
        ax.clabel(cs, fmt='%d m', fontsize=7)

    for r in RINGS_KM:                                       # distance rings
        ax.add_patch(Circle((0, 0), r, fill=False, ec='darkred', lw=1.2, ls='--'))
        a = math.radians(35)
        ax.text(r * math.sin(a), r * math.cos(a), f'{r} km', color='darkred', fontsize=9,
                ha='center', va='center', bbox=dict(fc='w', ec='none', alpha=0.75, pad=1))
    for az in LINE_AZIMUTHS_DEG:                             # e.g. direction of a nearby power line
        a = math.radians(az)
        ax.plot([-HALF_KM * math.sin(a), HALF_KM * math.sin(a)],
                [-HALF_KM * math.cos(a), HALF_KM * math.cos(a)], 'b--', lw=1.5)
        ax.text(0.8 * HALF_KM * math.sin(a), 0.8 * HALF_KM * math.cos(a), f'{az:g}°', color='b',
                fontsize=9, bbox=dict(fc='w', ec='none', alpha=0.75, pad=1))
    ax.plot(0, 0, 'r*', ms=18, mec='k', label='station', zorder=6)

    wm = wind_vector_mean(met)
    if wm is not None:
        um, vm, mean_from = wm
        scale = HALF_KM * 0.5 / max(math.hypot(um, vm), 1e-6)
        ax.annotate('', xy=(um * scale, vm * scale), xytext=(0, 0),
                    arrowprops=dict(arrowstyle='->', lw=3, color='blue'))
        wtxt = (f'blue arrow = mean 10 m wind {day_label(days[0])} … {day_label(days[-1])}\n'
                f'(from {mean_from:.0f}°, vector mean {math.hypot(um, vm):.1f} {WIND_UNIT_LABEL[WIND_UNIT]})')
    else:
        wtxt = 'no wind data'
    ax.set_xlim(-HALF_KM, HALF_KM); ax.set_ylim(-HALF_KM, HALF_KM)
    ax.set_title(f'Terrain (m), station {abs(lat):.5f}° {"N" if lat >= 0 else "S"}, '
                 f'{abs(lon):.5f}° {"E" if lon >= 0 else "W"}\n{wtxt}', fontsize=10)
    ax.set_xlabel('km east'); ax.set_ylabel('km north'); ax.legend(loc='upper right')
    plt.colorbar(im, ax=ax, shrink=0.7, label='elevation (m)')

    axr = fig.add_subplot(1, 2, 2, projection='polar')
    axr.set_theta_zero_location('N'); axr.set_theta_direction(-1)
    if met is not None and np.isfinite(met['wind_direction_10m']).any():
        d = met['wind_direction_10m']; d = d[np.isfinite(d)]
        s = met['wind_speed_10m'][np.isfinite(met['wind_direction_10m'])]
        bins = np.arange(-11.25, 360, 22.5)
        cnt, _ = np.histogram((d + 11.25) % 360 - 11.25, bins=bins)
        axr.bar(np.radians(bins[:-1] + 11.25), cnt / cnt.sum() * 100, width=np.radians(20),
                color='steelblue')
        axr.set_title(f'Wind rose (direction wind comes FROM, % of hours)\nmean speed '
                      f'{np.nanmean(s):.1f} {WIND_UNIT_LABEL[WIND_UNIT]}, n = {len(d)} h', pad=20)
    else:
        axr.set_title('Wind rose: no data', pad=20)
    fig.tight_layout()
    fig.savefig(out_png, dpi=150)
    plt.close(fig)

    if MAKE_3D:
        step = max(1, nx // 150)
        fig3 = plt.figure(figsize=(11, 8))
        a3 = fig3.add_subplot(111, projection='3d')
        a3.plot_surface(X[::step, ::step], Y[::step, ::step], dem[::step, ::step], cmap='terrain',
                        linewidth=0, antialiased=True, rcount=150, ccount=150)
        a3.set_box_aspect((1, 1, 0.15))
        a3.scatter([0], [0], [dem[ny // 2, nx // 2] + 5], c='r', s=80)
        for r in RINGS_KM:
            t = np.linspace(0, 2 * np.pi, 180)
            a3.plot(r * np.sin(t), r * np.cos(t), np.full_like(t, dem.min()), 'r--', lw=0.8)
        a3.set_xlabel('km east'); a3.set_ylabel('km north'); a3.set_zlabel('m')
        a3.set_title('3D terrain (vertical exaggeration applied), rings on the base plane')
        fig3.savefig(out_png.replace('.png', '_3d.png'), dpi=150)
        plt.close(fig3)


def _grid_by_day(met, name, days):
    """days x 24 array (UTC hour of the day) of one variable."""
    day_np = met['time'].astype('datetime64[D]')
    hour = ((met['time'] - day_np).astype('timedelta64[m]').astype(float) / 60.0).astype(int)
    g = np.full((len(days), 24), np.nan)
    for i, d in enumerate(days):
        m = day_np == np.datetime64(f'{d[:4]}-{d[4:6]}-{d[6:]}')
        g[i, hour[m]] = met[name][m]
    return g


def plot_meteo_days(met, days, lat, lon, out_png):
    """One subplot per variable; one thin trace per day over the UTC hour; bold black = mean of days."""
    nv = len(METEO_VARS)
    cols = day_colors(len(days))
    fig, axes = plt.subplots(nv, 1, figsize=(13, 2.3 * nv + 1), sharex=True, squeeze=False)
    axes = axes[:, 0]
    hrs = np.arange(24)
    for ax, (name, label, unit, kind) in zip(axes, METEO_VARS):
        g = _grid_by_day(met, name, days)
        unit_s = WIND_UNIT_LABEL[WIND_UNIT] if name.startswith('wind_s') or name.startswith('wind_g') else unit
        for i, c in enumerate(cols):
            if kind == 'dir':
                ax.scatter(hrs, g[i], s=12, color=c, alpha=0.65, edgecolors='none')
            else:
                ax.plot(hrs, g[i], '-', color=c, lw=1.0, alpha=0.85)
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', RuntimeWarning)
            if kind == 'dir':
                ang = np.radians(g)
                mean = (np.degrees(np.arctan2(np.nanmean(np.sin(ang), axis=0),
                                              np.nanmean(np.cos(ang), axis=0))) + 360) % 360
                ax.plot(hrs, mean, 'o', color='k', ms=7, mec='w', zorder=5,
                        label=f'MEAN of {len(days)} days (vector mean)')
                ax.set_ylim(0, 360)
                ax.set_yticks([0, 90, 180, 270, 360])
                ax.set_yticklabels(['N', 'E', 'S', 'W', 'N'])
            else:
                mean = np.nanmean(g, axis=0)
                ax.plot(hrs, mean, '-', color='w', lw=5.5, zorder=4)
                ax.plot(hrs, mean, 'o-', color='k', lw=2.5, ms=4, zorder=5,
                        label=f'MEAN of {len(days)} days')
        ax.set_ylabel(f'{label}\n({unit_s})')
        ax.grid(True, alpha=0.3)
        ax.legend(loc='upper right', fontsize=8, framealpha=0.9)
    axes[-1].set_xlim(0, 23)
    axes[-1].set_xticks(range(0, 24, 2))
    axes[-1].set_xlabel('Time (UTC hours)')
    axes[0].set_title(f'Meteorological data at {abs(lat):.3f}° N, {abs(lon):.3f}° E — days overlaid '
                      f'({day_label(days[0])} … {day_label(days[-1])}), source: {met.get("source", "?")}',
                      fontsize=10)
    handles = [plt.Line2D([0], [0], color=c, lw=2, label=day_label(d)) for c, d in zip(cols, days)]
    fig.legend(handles=handles, loc='center right', fontsize=9, title='days', bbox_to_anchor=(0.995, 0.5))
    fig.subplots_adjust(left=0.08, right=0.88, top=0.95, bottom=0.06, hspace=0.12)
    fig.savefig(out_png, dpi=130)
    plt.close(fig)


def plot_meteo_period(met, days, quakes, out_png):
    """The same variables as one continuous time series, plus earthquakes (if available)."""
    t0 = np.datetime64(f'{days[0][:4]}-{days[0][4:6]}-{days[0][6:]}')
    t1 = np.datetime64(f'{days[-1][:4]}-{days[-1][4:6]}-{days[-1][6:]}') + np.timedelta64(1, 'D')
    sel = (met['time'] >= t0) & (met['time'] < t1)
    t = met['time'][sel].astype('datetime64[s]').astype(object)
    nv = len(METEO_VARS) + (1 if quakes is not None else 0)
    fig, axes = plt.subplots(nv, 1, figsize=(13, 2.1 * nv + 1), sharex=True, squeeze=False)
    axes = axes[:, 0]
    for ax, (name, label, unit, kind) in zip(axes, METEO_VARS):
        y = met[name][sel]
        unit_s = WIND_UNIT_LABEL[WIND_UNIT] if name.startswith('wind_s') or name.startswith('wind_g') else unit
        if kind == 'dir':
            ax.scatter(t, y, s=8, color='tab:blue', edgecolors='none')
            ax.set_ylim(0, 360); ax.set_yticks([0, 90, 180, 270, 360])
            ax.set_yticklabels(['N', 'E', 'S', 'W', 'N'])
        else:
            ax.plot(t, y, '-', color='k', lw=0.9)
        ax.set_ylabel(f'{label}\n({unit_s})')
        ax.grid(True, alpha=0.3)
    if quakes is not None:
        ax = axes[-1]
        for kind, col in (('regional', 'tab:blue'), ('global', 'tab:red')):
            ev = [e for e in quakes if e['kind'] == kind and t0 <= e['t'] < t1]
            if ev:
                te = [e['t'].astype('datetime64[s]').astype(object) for e in ev]
                mg = [e['mag'] for e in ev]
                ax.vlines(te, 0, mg, color=col, lw=1.2)
                ax.plot(te, mg, 'o', color=col, ms=5,
                        label=f'{kind} (M ≥ {QUAKE_REGIONAL_MINMAG if kind == "regional" else QUAKE_GLOBAL_MINMAG:g}'
                              + (f', < {QUAKE_REGIONAL_KM} km)' if kind == 'regional' else ')'))
                if kind == 'global':
                    for e, tt in zip(ev, te):
                        if e['mag'] >= 6.0:
                            ax.annotate(f"M{e['mag']:.1f} {e['place'].split(',')[-1].strip()}", (tt, e['mag']),
                                        xytext=(3, 3), textcoords='offset points', fontsize=7)
        ax.set_ylabel('Earthquake\nmagnitude')
        ax.set_ylim(0, 9)
        ax.grid(True, alpha=0.3)
        if ax.get_legend_handles_labels()[0]:
            ax.legend(loc='upper right', fontsize=8)
    loc = mdates.AutoDateLocator()
    axes[-1].xaxis.set_major_locator(loc)
    axes[-1].xaxis.set_major_formatter(mdates.ConciseDateFormatter(loc))
    axes[0].set_title(f'Meteorological data — entire registration ({len(days)} days), '
                      f'source: {met.get("source", "?")}', fontsize=10)
    fig.tight_layout()
    fig.savefig(out_png, dpi=130)
    plt.close(fig)


# ---------------------------------------------------------------------------
def main():
    root = DATA_ROOT if os.path.isabs(DATA_ROOT) else os.path.join(SCRIPT_DIR, DATA_ROOT)
    out_dir = OUT_DIR if os.path.isabs(OUT_DIR) else os.path.join(SCRIPT_DIR, OUT_DIR)
    os.makedirs(out_dir, exist_ok=True)

    days = find_days(root)
    if not days and PERIOD_OVERRIDE:
        a, b = (np.datetime64(x) for x in PERIOD_OVERRIDE)
        days = [str(d).replace('-', '') for d in np.arange(a, b + np.timedelta64(1, 'D'))]
    if not days:
        sys.exit(f'No YYYYMMDD folders in {root} (set DATA_ROOT or PERIOD_OVERRIDE)')

    # ---- position ----
    if LAT_LON_OVERRIDE:
        lat, lon = LAT_LON_OVERRIDE
        print(f'position (override): {lat:.5f}, {lon:.5f}')
    else:
        hf = find_header_file(root, days)
        if hf is None:
            sys.exit('no .dat file found to read the position from')
        lat, lon = read_site_from_header(hf)
        print(f'position from header of {os.path.basename(hf)}: {lat:.5f} N, {lon:.5f} E')
    start = f'{days[0][:4]}-{days[0][4:6]}-{days[0][6:]}'
    end = f'{days[-1][:4]}-{days[-1][4:6]}-{days[-1][6:]}'
    print(f'period: {start} … {end} ({len(days)} days)')

    # ---- weather ----
    met = None
    try:
        met = fetch_meteo(lat, lon, start, end)
        if met is not None:
            n_nan = {v[0]: int(np.isnan(met[v[0]]).sum()) for v in METEO_VARS}
            print(f'meteo: {met["source"]}; missing hours: {n_nan}')
    except Exception as exc:
        print(f'! meteo download failed: {exc}')

    # ---- terrain + wind rose ----
    try:
        dem = fetch_dem(lat, lon, HALF_KM, ZOOM, os.path.join(out_dir, DEM_CACHE))
        plot_map(lat, lon, dem, met, days, os.path.join(out_dir, 'site_map.png'))
        print(f'saved site_map.png' + (' and site_map_3d.png' if MAKE_3D else '') +
              f'  (elevation {dem.min():.0f} … {dem.max():.0f} m)')
    except Exception as exc:
        print(f'! terrain map failed: {exc}')

    # ---- earthquakes ----
    quakes = None
    if SEISMIC:
        try:
            quakes = fetch_quakes(lat, lon, start, end)
            print(f'earthquakes: {sum(e["kind"] == "regional" for e in quakes)} regional, '
                  f'{sum(e["kind"] == "global" for e in quakes)} global')
            with open(os.path.join(out_dir, 'earthquakes.txt'), 'w', encoding='utf-8') as f:
                f.write('kind      time (UTC)          mag   depth_km  lat      lon       place\n')
                for e in quakes:
                    f.write(f'{e["kind"]:9s} {str(e["t"]):19s} {e["mag"]:4.1f}  {e["depth"]:7.1f}  '
                            f'{e["lat"]:7.2f} {e["lon"]:8.2f}  {e["place"]}\n')
        except Exception as exc:
            print(f'! earthquake download failed: {exc}')

    if met is not None:
        plot_meteo_days(met, days, lat, lon, os.path.join(out_dir, 'meteo_days.png'))
        plot_meteo_period(met, days, quakes, os.path.join(out_dir, 'meteo_period.png'))
        print('saved meteo_days.png, meteo_period.png')


if __name__ == '__main__':
    main()
