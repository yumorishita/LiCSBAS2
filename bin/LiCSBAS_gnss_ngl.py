#!/usr/bin/env python3
"""
Compare GNSS time series of the Nevada Geodetic Laboratory (NGL) with a
LiCSBAS time series (cum*.h5) in the LOS direction.

1. Stations within the area of the cum file (+ margin) whose data period
   overlaps the InSAR period are selected from the NGL station list, and
   their daily ENU time series (IGS20 tenv3) are downloaded. Downloaded
   files are kept in dl_dir and reused (re-downloaded with --update).
   Stations given by --exclude_sta are not used.
2. Days that deviate from the running median of 31 days by more than
   outlier_nsig times the robust std of the deviation in any component are
   removed as outliers (only gross errors by default; the comparison uses
   the median of days anyway).
3. Offsets are estimated at the dates of
   - equipment changes and software/product changes in steps.txt of NGL,
   - maintenance of GEONET stations (antenna, receiver, radome, etc.) in
     the offset correction file of GSI (https://www.gsi.go.jp/kanshi/
     faq2_2.html#5), which is not in steps.txt. Only the dates are used,
     because the offset values are for the GSI solution. Not used with
     --no_gsi. GEONET stations are matched by the original name in NGL
     (e.g. 0240 of J240 = 950240 of GSI).
   - dates given by --add_steps (steps known to exist, e.g. a relocation or
     a change of data or processing; removed without the significance
     test below),
   - earthquakes in steps.txt (estimated but never removed because they
     are real deformation; neither is a date with both an earthquake and
     another step),
   and removed if significant. Each ENU component is fitted separately by
   least squares, using the data within +-step_win days of the step and a
   model of
     a + b*t + annual + semiannual + a step at each step date in the window
   (at least 10 days on each side of the step are needed). Steps without
   data between them (e.g. in a gap of the data) are treated as one step,
   as an earthquake if any of them is. If two steps are only a few days
   apart, the offset of each is poorly determined. An offset is
   significant if |offset| >= step_thre and >= step_nsig*sigma, where
   sigma is the larger of
   - the formal error scaled by the rms of the residuals, and
   - the empirical sigma: the robust std of offsets estimated in the same
     way at dates without steps (every 15 days, >60 days from the steps)
     of the station and component.
   The formal error assumes uncorrelated daily errors and is too small by
   a factor of 2-3 or more, because daily GNSS has time-correlated noise
   and unmodeled (e.g. seasonal) variations; the empirical sigma includes
   them. All offsets, removed or not, are in offsets.txt and enu_*.png.
   Possible steps not in the lists are detected and reported (not removed):
   the median of 15 days after a day minus that of 15 days before is
   >= jump_thre and >= 5 times its robust std.
4. ENU is projected to LOS with E/N/U.geo of the cum file and resampled to
   the InSAR epochs: median of the daily values within +-win days, with
   the robust std (1.4826*MAD) of them as uncertainty.
5. The InSAR time series at a station is the median of the valid (masked)
   pixels within radius of the station, with the robust std among the
   pixels as uncertainty.
6. InSAR and GNSS are referenced to a reference station and compared after
   GNSS is aligned to InSAR by the mean difference over the common epochs
   (the two have different zeros). Stations with fewer than 10 common
   epochs, or with common epochs spanning less than 2 years, are not
   compared (status short), because the velocity is not reliable.
   - Reference station with InSAR: both InSAR and GNSS are differences from
     the station, so the reference area of InSAR and the frame of GNSS
     cancel out. auto uses the station nearest to the InSAR ref area among
     those with data at >=90% of the epochs.
   - Reference station without InSAR (outside the area or masked): GNSS is
     the difference from the station and InSAR is relative to the InSAR ref
     area. The GNSS of the reference station is projected with the LOS
     vector at the InSAR ref area (median of the pixels), so that both are
     relative to the ref area if the ref station moves like it. auto uses
     this if less than 2 stations have InSAR, with the station nearest to
     the ref area that has GNSS at >=90% of the epochs within ref_search_km
     (stations are downloaded as needed).
   - none: InSAR relative to its ref area and GNSS in IGS20, aligned by
     the mean and trend of the difference.
   The InSAR ref area is refarea in the cum file, or given by -r/--ref_geo.

Outputs in outdir:
  stations.txt  : station info and comparison statistics (mm, mm/yr)
  offsets.txt   : offsets estimated at steps and whether removed
  jumps.txt     : possible steps not in the lists (not removed)
  ts_{STA}.txt  : time series at the InSAR epochs, relative to ref station
  ts_{STA}.png  : InSAR and GNSS LOS time series
  enu_{STA}.png : GNSS ENU before and after the correction, with offsets
  map.png       : stations on the velocity (and the InSAR ref area if
                  InSAR is relative to it), and comparison of velocities

Positive LOS is toward the satellite (same as cum). Heights of stations are
those above the ellipsoid (as given by NGL), not above sea level.

Please cite the NGL data as
  Blewitt, G., Hammond, W. C., & Kreemer, C. (2018). Harnessing the GPS data
  explosion for interdisciplinary science. Eos, 99.
  https://doi.org/10.1029/2018EO104623
"""

import argparse
import datetime
import os
import re
import sys
import time

import h5py as h5
import matplotlib
from matplotlib import pyplot as plt
from matplotlib import transforms
from matplotlib.lines import Line2D
import numpy as np

import LiCSBAS_gnss_lib as gnss_lib
import LiCSBAS_tools_lib as tools_lib

matplotlib.use('Agg')  # Plots are only saved to files


MIN_N = 10          # Minimum number of common epochs to compare
MIN_SPAN = 2.0      # Minimum span (yr) of common epochs to compare
MIN_COV_REF = 0.9   # Minimum fraction of epochs with GNSS for a ref station
REF_SEARCH_N = 10   # Maximum number of stations to download to find a ref

# Vertical lines in plots: color, linestyle, label
LINES = {
    'removed': ('tab:red', '-', 'offset removed'),
    'kept': ('tab:orange', '-',
             'equipment step, not removed (not significant)'),
    'eq': ('0.4', '--', 'earthquake step (not removed)'),
    'jump': ('m', ':', 'possible step not in the lists (not removed)'),
}


def get_file(url, file, update):
    if os.path.exists(file) and not update:
        return True
    return tools_lib.download_data(url, file)


def parse_add_steps(add_steps):
    """'STA:YYYYMMDD,...' -> {sta: [(mjd, 0, 'user'), ...]}"""
    steps = {}
    if not add_steps:
        return steps
    for item in add_steps.split(','):
        m = re.fullmatch(r'\s*(\w+):(\d{8})\s*', item)
        if not m:
            raise ValueError(f'--add_steps {item} is not STA:YYYYMMDD')
        steps.setdefault(m.group(1), []).append(
            (gnss_lib.date2mjd(m.group(2)), gnss_lib.STEP_USER, 'user'))
    return steps


def los_vector(E, N, U, ys, xs):
    """Median LOS unit vector at pixels; None if not defined there."""
    e, n, u = E[ys, xs], N[ys, xs], U[ys, xs]
    ok = (np.isfinite(e) & np.isfinite(n) & np.isfinite(u)
          & (e**2 + n**2 + u**2 > 0.5))
    if not ok.any():
        return None
    return tuple(float(np.median(c[ok])) for c in (e, n, u))


def step_key(rec):
    if rec['applied']:
        return 'removed'
    if gnss_lib.STEP_EQ in rec['types']:
        return 'eq'
    return 'kept'


def read_station(sta, st, steps, dl_dir, t1, t2, args):
    """
    Download and read the time series of a station within t1-t2, remove
    outliers, correct steps and detect possible steps not in the list.
    Returns dict; status is 'no_data' if no data, else 'read'.
    """
    r = dict(sta=sta, lon=st['lon'], lat=st['lat'], hgt=st['hgt'],
             above_dem=np.nan, orig=st['orig'], x=-1, y=-1, n_pix=0,
             los=None, n_outlier=0, status='no_data', stats=None, steps=[],
             jumps=[], dist_ref=np.nan)
    tenv3 = os.path.join(dl_dir, sta+'.tenv3')
    if (not get_file(gnss_lib.URL_TENV3.format(sta), tenv3, args.update)
            and not os.path.exists(tenv3)):
        return r
    try:
        ts = gnss_lib.read_tenv3(tenv3)
    except (ValueError, IndexError):
        print(f'WARNING: Could not read {tenv3}')
        return r
    r['lon'], r['lat'] = gnss_lib.wrap_lon(ts['lon'], st['lon']), ts['lat']
    sel = (ts['mjd'] >= t1) & (ts['mjd'] <= t2)
    if sel.sum() < 2:
        return r
    raw = {k: (v[sel] if isinstance(v, np.ndarray) else v)
           for k, v in ts.items()}
    ts, r['n_outlier'] = gnss_lib.remove_outliers(raw,
                                                  nsig=args.outlier_nsig)
    steps = [s for s in steps if t1 <= s[0] <= t2]
    ts, recs = gnss_lib.correct_steps(ts, steps, win=args.step_win,
                                      thre=args.step_thre,
                                      nsig=args.step_nsig)
    for rec in recs:
        rec['sta'] = sta
    jumps = []
    for comp in ['e', 'n', 'u']:
        for mjd, jump in gnss_lib.detect_jumps(
                ts['mjd'], ts[comp], thre=args.jump_thre,
                exclude=[s[0] for s in steps]):
            jumps.append(dict(sta=sta, mjd=mjd, comp=comp, jump=jump))
    r.update(raw=raw, ts=ts, steps=recs, jumps=jumps, status='read')
    return r


def set_gnss_los(r, los, mjd_im, win):
    """LOS of GNSS (daily and at the InSAR epochs) with LOS vector los."""
    ts = r['ts']
    r['los'] = los
    r['los_daily'] = gnss_lib.enu2los(ts['e'], ts['n'], ts['u'], *los)
    r['gnss'], r['gnss_sig'] = gnss_lib.resample(ts['mjd'], r['los_daily'],
                                                 mjd_im, win)
    r['enu'] = [gnss_lib.resample(ts['mjd'], ts[c], mjd_im, win)[0]
                for c in ['e', 'n', 'u']]
    r['gnss_cov'] = float(np.isfinite(r['gnss']).mean())


def place_labels(ax, xs, ys, labels, fontsize=7, avoid=()):
    """
    Annotate points with labels, choosing for each label (greedily) the
    first of candidate positions around the point that does not overlap
    the markers (including those at avoid, [(x, y), ...]) or the labels
    already placed. Call after the layout of the figure is fixed (e.g.
    after tight_layout).
    """
    fig = ax.figure
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    p = 5
    cands = [(p, p, 'left', 'bottom'), (p, -p, 'left', 'top'),
             (-p, p, 'right', 'bottom'), (-p, -p, 'right', 'top'),
             (0, 1.6*p, 'center', 'bottom'), (0, -1.6*p, 'center', 'top'),
             (1.6*p, 0, 'left', 'center'), (-1.6*p, 0, 'right', 'center')]
    cands += [(2.5*dx, 2.5*dy, ha, va) for dx, dy, ha, va in cands]
    rad = 4*fig.dpi/72  # marker radius in pixels
    placed = []
    for x, y in list(zip(xs, ys)) + list(avoid):
        px, py = ax.transData.transform((x, y))
        placed.append(transforms.Bbox([[px-rad, py-rad], [px+rad, py+rad]]))
    for x, y, s in zip(xs, ys, labels):
        for k, (dx, dy, ha, va) in enumerate(cands):
            t = ax.annotate(s, (x, y), xytext=(dx, dy),
                            textcoords='offset points', ha=ha, va=va,
                            fontsize=fontsize)
            bb = t.get_window_extent(renderer)
            if k == len(cands)-1 or not any(bb.overlaps(b) for b in placed):
                placed.append(bb)
                break
            t.remove()


def plot_ts(pngfile, title, imdates_dt, insar, insar_sig, gnss_al, gnss_sig,
            daily_dt, daily, steplines, win):
    fig, axes = plt.subplots(2, 1, figsize=(10, 6.5), sharex=True,
                             gridspec_kw={'height_ratios': [3, 1]})
    ax = axes[0]
    ax.plot(daily_dt, daily, '.', color='0.75', ms=1.5, zorder=1,
            label='GNSS daily')
    ax.errorbar(imdates_dt, gnss_al, yerr=gnss_sig, fmt='o',
                color='tab:orange', ms=3.5, mfc='none', elinewidth=0.6,
                zorder=2,
                label=f'GNSS at InSAR epochs (median of ±{win} days, '
                      'error bar: robust std)')
    ax.errorbar(imdates_dt, insar, yerr=insar_sig, fmt='o', color='tab:blue',
                ms=3, elinewidth=0.6, zorder=3,
                label='InSAR (median of pixels, error bar: robust std)')
    keys = []
    for d, key in steplines:
        color, ls, _ = LINES[key]
        for a in axes:
            a.axvline(d, color=color, ls=ls, lw=0.8, zorder=0)
        if key not in keys:
            keys.append(key)
    handles, labels = ax.get_legend_handles_labels()
    for key in keys:
        color, ls, label = LINES[key]
        handles.append(Line2D([], [], color=color, ls=ls, lw=0.8))
        labels.append(label)
    ax.legend(handles, labels, fontsize=7, loc='best')
    ax.set_title(title, fontsize=9)
    ax.set_ylabel('LOS (mm)')
    ax.grid(alpha=0.3)
    axes[1].errorbar(imdates_dt, insar-gnss_al,
                     yerr=np.hypot(insar_sig, gnss_sig), fmt='o', color='k',
                     ms=2.5, elinewidth=0.5)
    axes[1].axhline(0, color='0.5', lw=0.8)
    axes[1].set_ylabel('InSAR-GNSS\n(mm)')
    axes[1].grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(pngfile, dpi=120)
    plt.close(fig)


def plot_enu(pngfile, r, period):
    """ENU before (gray) and after (blue) correction, with offsets."""
    raw, ts = r['raw'], r['ts']
    d_raw = np.array([gnss_lib.mjd2date(m) for m in raw['mjd']])
    d_cor = np.array([gnss_lib.mjd2date(m) for m in ts['mjd']])
    out = ~np.isin(raw['mjd'], ts['mjd'])
    fig, axes = plt.subplots(3, 1, figsize=(11, 9), sharex=True)
    keys = []
    for ax, comp, name in zip(axes, ['e', 'n', 'u'], ['East', 'North', 'Up']):
        trans = transforms.blended_transform_factory(ax.transData,
                                                     ax.transAxes)
        ax.axvspan(*period, color='0.93', zorder=0)
        c0 = np.median(ts[comp])
        yr = raw[comp] - c0
        yc = ts[comp] - c0
        ax.plot(d_raw[~out], yr[~out], '.', ms=1.5, color='0.6', zorder=1)
        ax.plot(d_cor, yc, '.', ms=1.5, color='tab:blue', zorder=2)
        if out.any():
            ax.plot(d_raw[out], yr[out], 'x', ms=4, color='tab:red', zorder=3)
        # y range: corrected data, plus raw unless far larger (e.g. a
        # relocation of meters corrected by --add_steps)
        lo, hi = np.percentile(yc, [0.2, 99.8])
        rlo, rhi = np.percentile(yr[~out], [0.2, 99.8])
        if rhi - rlo <= 3*(hi - lo):
            lo, hi = min(lo, rlo), max(hi, rhi)
        pad = 0.1*(hi - lo) + 1
        ax.set_ylim(lo-pad, hi+pad)
        for rec in r['steps']:
            if rec['comp'] != comp:
                continue
            key = step_key(rec)
            color, ls, _ = LINES[key]
            d = gnss_lib.mjd2date(rec['mjd'])
            ax.axvline(d, color=color, ls=ls, lw=0.8, zorder=0)
            text = ('n/a' if not np.isfinite(rec['offset']) else
                    f"{rec['offset']:+.1f}±{rec['sigma']:.1f}")
            ax.text(d, 0.98, text, transform=trans, rotation=90, ha='right',
                    va='top', fontsize=6, color=color)
            if key not in keys:
                keys.append(key)
        for j in r['jumps']:
            if j['comp'] == comp:
                ax.axvline(gnss_lib.mjd2date(j['mjd']), color='m', ls=':',
                           lw=0.8, zorder=0)
                if 'jump' not in keys:
                    keys.append('jump')
        ax.set_ylabel(f'{name} (mm)')
        ax.grid(alpha=0.3)
    handles = [Line2D([], [], ls='', marker='.', color='0.6'),
               Line2D([], [], ls='', marker='.', color='tab:blue'),
               Line2D([], [], ls='', marker='x', color='tab:red')]
    labels = ['raw', 'after removing outliers and offsets',
              f"outlier (removed, {r['n_outlier']} days)"]
    for key in keys:
        color, ls, label = LINES[key]
        handles.append(Line2D([], [], color=color, ls=ls, lw=0.8))
        labels.append(label)
    axes[0].legend(handles, labels, fontsize=7, loc='upper left',
                   bbox_to_anchor=(0, 1.0), ncol=2)
    axes[0].set_title(f"{r['sta']}, height {r['hgt']:.0f} m (IGS20, median "
                      'removed). Numbers: estimated offset ± 1 sigma (mm). '
                      'Gray band: InSAR period', fontsize=9)
    fig.tight_layout()
    fig.savefig(pngfile, dpi=120)
    plt.close(fig)


def plot_map(pngfile, vel, extent, bbox, res, ref, ref_mode, lat_mid,
             refbox):
    """
    refbox: lon1, lon2, lat1, lat2 of the edges of the InSAR ref area. The
    ref area is drawn only if InSAR is relative to it, i.e. the reference
    station has no InSAR (ref_mode 'gnss') or there is no reference station.
    """
    fig, axes = plt.subplots(1, 2, figsize=(14, 6),
                             gridspec_kw={'width_ratios': [1.3, 1]})
    ax = axes[0]
    vlim = np.nanpercentile(np.abs(vel), 99) if np.isfinite(vel).any() else 1
    im = ax.imshow(vel, extent=extent, cmap=tools_lib.get_cmap('SCM.roma_r'),
                   vmin=-vlim, vmax=vlim, interpolation='nearest')
    ax.set_aspect(1/np.cos(np.deg2rad(lat_mid)))
    cb = fig.colorbar(im, ax=ax, shrink=0.8)
    cb.set_label('LOS vel (mm/yr), relative to ' +
                 (ref if ref_mode == 'insar' else 'InSAR ref area'))
    # Open markers so that the velocity under them is visible
    mk = {'ref': dict(marker='*', ms=16, mec='k', mew=1.6),
          'ok': dict(marker='^', ms=9, mec='k', mew=1.4),
          'other': dict(marker='^', ms=7, mec='0.45', mew=1.0)}
    present = set()
    for sta, r in res.items():
        key = 'ref' if sta == ref else 'ok' if r['status'] == 'ok' \
            else 'other'
        ax.plot(r['lon'], r['lat'], ls='', mfc='none', zorder=3, **mk[key])
        present.add(key)
    # InSAR ref area: its edges, and a marker at the center (the area may
    # be only a few pixels). Not drawn if both InSAR and GNSS are relative
    # to the ref station, where the ref area cancels out.
    keys = [k for k in ['ref', 'ok', 'other'] if k in present]
    avoid = []
    if ref_mode != 'insar':
        rlon1, rlon2, rlat1, rlat2 = refbox
        ax.plot([rlon1, rlon2, rlon2, rlon1, rlon1],
                [rlat1, rlat1, rlat2, rlat2, rlat1], color='m', lw=1.2,
                zorder=3)
        mk['area'] = dict(marker='s', ms=11, mec='m', mew=1.6)
        avoid = [((rlon1+rlon2)/2, (rlat1+rlat2)/2)]
        ax.plot(*avoid[0], ls='', mfc='none', zorder=3, **mk['area'])
        keys.append('area')
    labels = {'ref': 'ref station', 'ok': 'compared',
              'other': 'not compared', 'area': 'InSAR ref area'}
    # Below the map so as not to hide the velocity
    ax.legend([Line2D([], [], ls='', mfc='none', **mk[k]) for k in keys],
              [labels[k] for k in keys], fontsize=8, loc='upper center',
              bbox_to_anchor=(0.5, -0.06), ncol=len(keys), frameon=False)
    ax.set_xlim(bbox[0], bbox[1])
    ax.set_ylim(bbox[2], bbox[3])
    ax.set_title('GNSS stations (with ellipsoidal height)'
                 + (' and InSAR ref area' if 'area' in keys else ''),
                 fontsize=10)

    ax2 = axes[1]
    ok = [s for s, r in res.items() if r['status'] == 'ok'
          and np.isfinite(r['stats']['vel_insar'])]
    if ok:
        vg = np.array([res[s]['stats']['vel_gnss'] for s in ok])
        vi = np.array([res[s]['stats']['vel_insar'] for s in ok])
        lim = [min(vg.min(), vi.min()) - 1, max(vg.max(), vi.max()) + 1]
        ax2.plot(lim, lim, color='0.5', lw=0.8)
        ax2.plot(vg, vi, 'o', color='tab:blue')
        ax2.set_xlim(lim)
        ax2.set_ylim(lim)
        ax2.set_aspect('equal')
        rms = np.sqrt(np.mean((vi - vg)**2))
        ax2.set_title(f'LOS velocity, RMS diff {rms:.2f} mm/yr (N={len(ok)})',
                      fontsize=10)
    ax2.set_xlabel('GNSS (mm/yr)')
    ax2.set_ylabel('InSAR (mm/yr)')
    ax2.grid(alpha=0.3)
    fig.tight_layout()
    names = list(res)
    place_labels(ax, [res[s]['lon'] for s in names],
                 [res[s]['lat'] for s in names],
                 [f"{s}\n{res[s]['hgt']:.0f} m" for s in names], avoid=avoid)
    if ok:
        place_labels(ax2, vg, vi, ok)
    fig.savefig(pngfile, dpi=120, bbox_inches='tight')
    plt.close(fig)


def run(args):
    """Compare GNSS with the cum file as given by the parsed arguments."""
    cumfile = args.input
    outdir = args.outdir if args.outdir else \
        os.path.join(os.path.dirname(os.path.abspath(cumfile)), 'gnss_ngl')
    dl_dir = args.dl_dir if args.dl_dir else os.path.join(outdir, 'download')
    os.makedirs(outdir, exist_ok=True)
    os.makedirs(dl_dir, exist_ok=True)
    add_steps = parse_add_steps(args.add_steps)
    exclude = args.exclude_sta.split(',') if args.exclude_sta else []
    if args.ref_sta in exclude:
        raise ValueError(f'--ref_sta {args.ref_sta} is in --exclude_sta')

    # Read cum file
    if not os.path.exists(cumfile):
        raise FileNotFoundError(f'{cumfile} not found')
    cumh5 = h5.File(cumfile, 'r')
    for key in ['E.geo', 'N.geo', 'U.geo']:
        if key not in cumh5:
            raise ValueError(f'No {key} in {cumfile}. LOS vectors are '
                             'needed.')
    cum = cumh5['cum']
    n_im, length, width = cum.shape
    imdates = cumh5['imdates'][()].astype(str).tolist()
    lat1 = float(cumh5['corner_lat'][()])
    lon1 = float(cumh5['corner_lon'][()])
    dlat = float(cumh5['post_lat'][()])
    dlon = float(cumh5['post_lon'][()])
    E = cumh5['E.geo'][()]
    N = cumh5['N.geo'][()]
    U = cumh5['U.geo'][()]
    vel = cumh5['vel'][()]
    valid = np.isfinite(vel)
    if not args.nomask and 'mask' in cumh5:
        mask = cumh5['mask'][()]
        valid &= np.isfinite(mask) & (mask != 0)

    # InSAR ref area (refarea of cum, or given): InSAR there (subtracted
    # unless the ref station has InSAR) and LOS vector
    if args.ref_area or args.ref_geo:
        if args.ref_area:
            rng = tools_lib.read_range(args.ref_area, width, length)
        else:
            rng = tools_lib.read_range_geo(args.ref_geo, width, length,
                                           lat1, dlat, lon1, dlon)
        if not rng or rng[0] >= rng[1] or rng[2] >= rng[3]:
            raise ValueError(
                f'Invalid ref area {args.ref_area or args.ref_geo}')
        rx1, rx2, ry1, ry2 = rng
        refarea = f'{rx1}:{rx2}/{ry1}:{ry2}'
        if not valid[ry1:ry2, rx1:rx2].any():
            raise ValueError(f'No valid pixel in the ref area {refarea}')
        ref_src = 'given'
    else:
        refarea = cumh5['refarea'][()]
        if isinstance(refarea, bytes):
            refarea = refarea.decode('utf-8')
        rx1, rx2, ry1, ry2 = [int(s) for s in re.split('[:/]', refarea)]
        ref_src = 'refarea of cum'
    ref_lat, ref_lon = tools_lib.xy2bl((rx1+rx2-1)/2, (ry1+ry2-1)/2,
                                       lat1, dlat, lon1, dlon)
    refbox = [lon1+dlon*(rx1-0.5), lon1+dlon*(rx2-0.5),
              lat1+dlat*(ry2-0.5), lat1+dlat*(ry1-0.5)]
    ref_cube = cum[:, ry1:ry2, rx1:rx2].reshape(n_im, -1)
    rv = valid[ry1:ry2, rx1:rx2].ravel()
    insar_refarea = np.nanmean(ref_cube[:, rv] if rv.any() else ref_cube,
                               axis=1)
    print(f'InSAR ref area: {refarea} ({ref_src}), {ref_lon:.4f}E '
          f'{ref_lat:.4f}N, {rv.sum()} valid pixels')
    n_noref = int(np.isnan(insar_refarea).sum())
    if n_noref == n_im:
        print(f'WARNING: No data in the ref area {refarea}')
        insar_refarea = np.zeros(n_im)
    elif n_noref:
        print(f'WARNING: No data in the ref area at {n_noref} epochs. They '
              'are not compared unless the ref station has InSAR.')
    ryy, rxx = np.mgrid[ry1:ry2, rx1:rx2]
    los_refarea = los_vector(E, N, U, ryy.ravel(), rxx.ravel())
    if los_refarea is None:
        los_refarea = los_vector(E, N, U, *np.where(valid))

    lon2 = lon1 + dlon*(width-1)
    lat2 = lat1 + dlat*(length-1)
    lat_mid = (lat1+lat2)/2
    mjd_im = np.array([gnss_lib.date2mjd(d) for d in imdates])
    dyear = gnss_lib.mjd2yr(mjd_im)
    imdates_dt = [gnss_lib.mjd2date(m) for m in mjd_im]
    period = (imdates_dt[0], imdates_dt[-1])
    bbox = [lon1-args.margin, lon2+args.margin,
            lat2-args.margin, lat1+args.margin]
    margin = f' (+{args.margin} deg margin)' if args.margin else ''
    print(f'Area   : {lon1:.3f}-{lon2:.3f}E, {lat2:.3f}-{lat1:.3f}N{margin}')
    print(f'Period : {imdates[0]}-{imdates[-1]} ({n_im} epochs)')

    # Station list and steps
    holdfile = os.path.join(dl_dir, 'DataHoldings.txt')
    stepsfile = os.path.join(dl_dir, 'steps.txt')
    for url, file in [(gnss_lib.URL_HOLDINGS, holdfile),
                      (gnss_lib.URL_STEPS, stepsfile)]:
        if not get_file(url, file, args.update) and not os.path.exists(file):
            raise OSError(f'Could not download {url}')
    stations = gnss_lib.read_holdings(holdfile)
    for st in stations.values():  # The area may cross the 180 deg meridian
        st['lon'] = gnss_lib.wrap_lon(st['lon'], (lon1+lon2)/2)
    names = gnss_lib.select_stations(stations, *bbox, mjd_im[0], mjd_im[-1])
    names = [sta for sta in names if sta not in exclude]
    print(f"\n{len(names)} NGL stations in the area: {' '.join(names)}")
    if exclude:
        print(f"Excluded by --exclude_sta: {' '.join(exclude)}")
    for sta in exclude:
        if sta not in stations:
            print(f'WARNING: --exclude_sta station {sta} is not in NGL')
    if not names:
        print('No station. Nothing to do.')
        return
    steps_all = gnss_lib.read_steps(stepsfile)
    for sta in add_steps:
        if sta not in stations:
            print(f'WARNING: --add_steps station {sta} is not in NGL')

    # Dates of maintenance of GEONET stations by GSI
    steps_gsi = {}
    jp = gnss_lib.JAPAN
    if (not args.no_gsi and bbox[0] <= jp[1] and bbox[1] >= jp[0]
            and bbox[2] <= jp[3] and bbox[3] >= jp[2]):
        gsifile = os.path.join(dl_dir, os.path.basename(
            gnss_lib.URL_GSI_OFFSETS))
        if (get_file(gnss_lib.URL_GSI_OFFSETS, gsifile, args.update)
                or os.path.exists(gsifile)):
            steps_gsi = gnss_lib.gsi_steps(
                stations, gnss_lib.read_gsi_offsets(gsifile))
            n = sum(1 for s in names if s in steps_gsi)
            print(f'GSI offset file: maintenance dates of {n} GEONET '
                  'stations in the area are used as steps')
        else:
            print(f'WARNING: Could not download {gnss_lib.URL_GSI_OFFSETS}. '
                  'GEONET maintenance dates are not used.')

    # Period of GNSS to read: InSAR period with the window to fit offsets
    t1 = mjd_im[0] - args.step_win
    t2 = mjd_im[-1] + args.step_win

    def read(sta):
        return read_station(sta, stations[sta],
                            steps_all.get(sta, []) + steps_gsi.get(sta, [])
                            + add_steps.get(sta, []), dl_dir, t1, t2, args)

    # Each station
    res = {}
    print('\nDownload and read time series...', flush=True)
    for sta in names:
        r = read(sta)
        res[sta] = r
        if r['status'] == 'no_data':
            continue

        # Pixels
        ys, xs = gnss_lib.pixels_within(r['lon'], r['lat'], args.radius,
                                        lat1, dlat, lon1, dlon, width, length)
        los = los_vector(E, N, U, ys, xs) if ys.size else None
        if los is None:
            r['status'] = 'outside'
            continue
        r['x'], r['y'] = tools_lib.bl2xy(r['lon'], r['lat'], width, length,
                                         lat1, dlat, lon1, dlon)
        if 'hgt' in cumh5:
            r['above_dem'] = r['hgt'] - float(cumh5['hgt'][r['y'], r['x']])
        set_gnss_los(r, los, mjd_im, args.win)

        # InSAR (as in cum, referenced later)
        y1, y2, x1, x2 = ys.min(), ys.max()+1, xs.min(), xs.max()+1
        v = np.zeros((y2-y1, x2-x1), dtype=bool)
        v[ys-y1, xs-x1] = valid[ys, xs]
        ts_i, sig_i, r['n_pix'] = gnss_lib.median_ts(cum[:, y1:y2, x1:x2], v)
        r['insar'] = ts_i
        r['insar_sig'] = sig_i
        if r['n_pix']:
            r['vel_map'] = float(np.median(vel[ys, xs][valid[ys, xs]]))
        c = np.isfinite(r['insar']) & np.isfinite(r['gnss'])
        r['coverage'] = c.sum()/n_im
        if r['n_pix'] == 0:
            r['status'] = 'no_insar'
        elif c.sum() < MIN_N or np.ptp(dyear[c]) < MIN_SPAN:
            r['status'] = 'short'
        else:
            r['status'] = 'ok'

    # Reference station
    usable = [s for s in names if res[s]['status'] == 'ok']
    ref, ref_mode = None, None  # ref_mode: 'insar' or 'gnss' (GNSS only)
    if args.ref_sta == 'auto' and len(usable) >= 2:
        cands = [s for s in usable if res[s]['coverage'] >= MIN_COV_REF]
        if not cands:
            cov = max(res[s]['coverage'] for s in usable)
            cands = [s for s in usable if res[s]['coverage'] == cov]
        ref = min(cands, key=lambda s: gnss_lib.dist_km(
            res[s]['lon'], res[s]['lat'], ref_lon, ref_lat))
        ref_mode = 'insar'
    elif args.ref_sta == 'auto' and len(usable) == 1:
        print('\nOnly 1 station to compare. Search a reference station '
              f'without InSAR within {args.ref_search_km} km of the ref '
              'area...')
        cands = [s for s in stations if s not in usable + exclude
                 and stations[s]['mjd1'] <= mjd_im[0] + 60
                 and stations[s]['mjd2'] >= mjd_im[-1] - 60]
        dist = {s: gnss_lib.dist_km(stations[s]['lon'], stations[s]['lat'],
                                    ref_lon, ref_lat) for s in cands}
        cands = sorted([s for s in cands if dist[s] <= args.ref_search_km],
                       key=lambda s: dist[s])
        n_dl = 0
        for s in cands:
            if s not in res:
                if n_dl >= REF_SEARCH_N:
                    break
                n_dl += 1
                res_s = read(s)
            else:
                res_s = res[s]
            if res_s['status'] == 'no_data':
                continue
            set_gnss_los(res_s, los_refarea, mjd_im, args.win)
            print(f"  {s} {dist[s]:.1f} km, GNSS at {res_s['gnss_cov']:.0%} "
                  'of epochs')
            if res_s['gnss_cov'] >= MIN_COV_REF:
                ref, ref_mode = s, 'gnss'
                res[s] = res_s
                break
        if ref is None:
            print('No reference station found. Compared without reference '
                  '(InSAR relative to its ref area, GNSS in IGS20, aligned '
                  'by the mean and trend of the difference).')
    elif args.ref_sta not in ('auto', 'none'):
        ref = args.ref_sta
        if ref in res and res[ref]['status'] == 'ok':
            ref_mode = 'insar'
        else:
            if ref not in stations:
                raise ValueError(f'--ref_sta {ref} not in NGL')
            if ref not in res:
                res[ref] = read(ref)
            if res[ref]['status'] == 'no_data':
                raise ValueError(f'No data of --ref_sta {ref}')
            set_gnss_los(res[ref], los_refarea, mjd_im, args.win)
            ref_mode = 'gnss'
            if res[ref]['gnss_cov'] < MIN_COV_REF:
                print(f'WARNING: --ref_sta {ref} has GNSS at only '
                      f"{res[ref]['gnss_cov']:.0%} of epochs")
    if ref is not None:
        rr = res[ref]
        rr['status'] = 'ref'
        if ref_mode == 'insar':
            print(f'\nReference station: {ref} (InSAR and GNSS, coverage '
                  f"{rr['coverage']:.0%})")
        else:
            dist_ref = gnss_lib.dist_km(rr['lon'], rr['lat'], ref_lon,
                                        ref_lat)
            print(f'\nReference station: {ref} (GNSS only, {dist_ref:.1f} km '
                  'from the ref area; InSAR relative to its ref area)')

    # Compare
    if ref is not None:
        ref_daily = dict(zip(rr['ts']['mjd'], rr['los_daily']))
    for sta in usable:
        r = res[sta]
        if sta == ref:
            continue
        insar, insar_sig = r['insar'], r['insar_sig']
        gnss, gnss_sig = r['gnss'], r['gnss_sig']
        if ref_mode == 'insar':
            insar = insar - rr['insar']
            insar_sig = np.hypot(insar_sig, rr['insar_sig'])
        else:
            insar = insar - insar_refarea
        if ref is not None:
            gnss = gnss - rr['gnss']
            gnss_sig = np.hypot(gnss_sig, rr['gnss_sig'])
            r['dist_ref'] = gnss_lib.dist_km(r['lon'], r['lat'], rr['lon'],
                                             rr['lat'])
        # Both 0 at the first common epoch (the zero of GNSS is arbitrary),
        # so that the shift to align them below is interpretable
        gnss_raw = gnss
        c = np.where(np.isfinite(insar) & np.isfinite(gnss))[0]
        if c.size:
            insar = insar - insar[c[0]]
            gnss = gnss - gnss[c[0]]
        gnss_al, r['stats'] = gnss_lib.compare(dyear, insar, gnss, MIN_N,
                                               MIN_SPAN,
                                               detrend=ref is None)
        if not np.isfinite(r['stats']['vel_insar']):
            r['status'] = 'short'  # too few epochs in common with ref
            continue
        c = np.isfinite(gnss)
        shift = np.polyfit(dyear[c], (gnss_al - gnss_raw)[c], 1)  # to daily
        r['enu_rel'] = [r['enu'][i] - (rr['enu'][i] if ref else 0)
                        for i in range(3)]

        # Daily GNSS relative to ref for plot
        mjd_d = r['ts']['mjd']
        if ref is None:
            daily = r['los_daily']
        else:
            daily = np.array([v - ref_daily[m] if m in ref_daily else np.nan
                              for m, v in zip(mjd_d, r['los_daily'])])
        daily = daily + np.polyval(shift, gnss_lib.mjd2yr(mjd_d))
        inper = (mjd_d >= mjd_im[0]-30) & (mjd_d <= mjd_im[-1]+30)
        daily_dt = [gnss_lib.mjd2date(m) for m in mjd_d[inper]]

        # Vertical lines of sta and ref: offsets removed, earthquake steps
        # with a significant offset (not removed), possible steps not in
        # the list
        steplines = []
        for r2 in [r] + ([rr] if ref else []):
            for rec in r2['steps']:
                if not (mjd_im[0] <= rec['mjd'] <= mjd_im[-1]):
                    continue
                d = gnss_lib.mjd2date(rec['mjd'])
                if rec['applied']:
                    steplines.append((d, 'removed'))
                elif (gnss_lib.STEP_EQ in rec['types']
                      and np.isfinite(rec['offset'])
                      and abs(rec['offset']) >= args.step_thre
                      and abs(rec['offset']) >= args.step_nsig*rec['sigma']):
                    steplines.append((d, 'eq'))
            for j in r2['jumps']:
                if mjd_im[0] <= j['mjd'] <= mjd_im[-1]:
                    steplines.append((gnss_lib.mjd2date(j['mjd']), 'jump'))
        steplines = list(dict.fromkeys(steplines))

        s = r['stats']
        dist_area = gnss_lib.dist_km(r['lon'], r['lat'], ref_lon, ref_lat)
        if ref_mode == 'insar':
            line1 = f"{sta} - {ref} ({r['dist_ref']:.1f} km), LOS"
        elif ref_mode == 'gnss':
            line1 = (f"GNSS: {sta} - {ref} ({r['dist_ref']:.1f} km); InSAR: "
                     f'relative to its ref area ({dist_area:.1f} km), LOS')
        else:
            line1 = (f'{sta} LOS; GNSS in IGS20, InSAR relative to its ref '
                     f'area ({dist_area:.1f} km)')
        line1 += f"; height {r['hgt']:.0f} m"
        if ref is not None:
            line1 += f" (ref {rr['hgt']:.0f} m)"
        trend = '' if ref else f" and {s['trend']:+.1f} mm/yr"
        line2 = (f"InSAR: median of {r['n_pix']} px within {args.radius:.0f} "
                 'm. Both 0 at the first epoch, then GNSS shifted by '
                 f"{s['offset']:+.1f} mm{trend} to InSAR.")
        line3 = (f"vel InSAR {s['vel_insar']:.1f}, GNSS {s['vel_gnss']:.1f} "
                 f"mm/yr; RMS of difference {s['rms']:.1f} mm")
        plot_ts(os.path.join(outdir, f'ts_{sta}.png'),
                '\n'.join([line1, line2, line3]), imdates_dt, insar,
                insar_sig, gnss_al, gnss_sig, daily_dt, daily[inper],
                steplines, args.win)

        # Text
        with open(os.path.join(outdir, f'ts_{sta}.txt'), 'w',
                  encoding='utf-8') as f:
            print(f'# {line1}', file=f)
            print(f'# {line2}', file=f)
            print('# mm, LOS positive toward satellite. *_sig: robust std '
                  '(1.4826*MAD) among InSAR pixels / daily GNSS in '
                  f'+-{args.win} days (combined with ref). ENU relative to '
                  'ref without the shift.', file=f)
            le, ln, lu = r['los']
            print(f'# LOS unit vector E N U: {le:.4f} {ln:.4f} {lu:.4f}',
                  file=f)
            print('# date dyear insar insar_sig gnss_los gnss_sig gnss_e '
                  'gnss_n gnss_u', file=f)
            for i in range(n_im):
                e, n, u = (r['enu_rel'][j][i] for j in range(3))
                print(f'{imdates[i]} {dyear[i]:.4f} {insar[i]:.2f} '
                      f'{insar_sig[i]:.2f} {gnss_al[i]:.2f} '
                      f'{gnss_sig[i]:.2f} {e:.2f} {n:.2f} {u:.2f}', file=f)
    cumh5.close()

    # ENU plots
    for sta, r in res.items():
        if r['status'] != 'no_data':
            plot_enu(os.path.join(outdir, f'enu_{sta}.png'), r, period)

    # Output tables
    offsets = [rec for r in res.values() for rec in r['steps']]
    jumps = [j for r in res.values() for j in r['jumps']]
    ref_desc = {'insar': 'InSAR and GNSS',
                'gnss': 'GNSS only; InSAR relative to its ref area',
                None: 'none; GNSS in IGS20, aligned by mean and trend'}
    with open(os.path.join(outdir, 'stations.txt'), 'w',
              encoding='utf-8') as f:
        print(f'# cum file: {os.path.abspath(cumfile)}', file=f)
        print(f'# reference station: {ref} ({ref_desc[ref_mode]})', file=f)
        print(f'# InSAR ref area: {refarea} ({ref_src}), center '
              f'{ref_lon:.5f} {ref_lat:.5f}', file=f)
        gsi = 'not used' if args.no_gsi else 'used'
        print(f'# radius {args.radius} m, win +-{args.win} days, step_win '
              f'{args.step_win} days, step_thre {args.step_thre} mm, '
              f'step_nsig {args.step_nsig}, GSI offset dates {gsi}', file=f)
        print(f"# excluded by --exclude_sta: {' '.join(exclude) or 'none'}",
              file=f)
        print('# hgt: ellipsoidal height (m, not above sea level); '
              'above_dem: hgt minus hgt of the cum file (DEM) at the nearest '
              'pixel (m), which is the height above the ground if the DEM is '
              'ellipsoidal too (e.g. large on a building), nan outside the '
              'area or without DEM', file=f)
        print('# n_pix: InSAR pixels within radius; n_outlier: GNSS days '
              'removed as outliers; dist_ref: km to ref station; n_epoch: '
              'common epochs; offset (mm) and trend (mm/yr): shift added to '
              'GNSS to align to InSAR after both are set to 0 at the first '
              'common epoch', file=f)
        print('# status: ok compared; ref reference station; no_data no GNSS '
              'data in the period; outside not in the area of cum; no_insar '
              f'no valid pixel within radius; short <{MIN_N} common epochs '
              f'or spanning <{MIN_SPAN:g} years (not compared)', file=f)
        print('# sta orig lon lat hgt above_dem x y n_pix losE losN losU '
              'n_outlier status dist_ref n_epoch vel_insar vel_gnss dvel rms '
              'corr offset trend', file=f)
        for sta, r in res.items():
            le, ln, lu = r['los'] if r['los'] else (np.nan,)*3
            s = r['stats'] if r['stats'] else dict(
                n=0, vel_insar=np.nan, vel_gnss=np.nan, dvel=np.nan,
                rms=np.nan, corr=np.nan, offset=np.nan, trend=np.nan)
            print(f"{sta} {r['orig'] or '-'} {r['lon']:.5f} {r['lat']:.5f} "
                  f"{r['hgt']:.1f} {r['above_dem']:.1f} "
                  f"{r['x']} {r['y']} {r['n_pix']} "
                  f"{le:.4f} {ln:.4f} {lu:.4f} {r['n_outlier']} "
                  f"{r['status']} {r['dist_ref']:.1f} {s['n']} "
                  f"{s['vel_insar']:.2f} {s['vel_gnss']:.2f} "
                  f"{s['dvel']:.2f} {s['rms']:.2f} {s['corr']:.3f} "
                  f"{s['offset']:.2f} {s['trend']:.2f}", file=f)

    with open(os.path.join(outdir, 'offsets.txt'), 'w',
              encoding='utf-8') as f:
        print('# Offsets at steps (mm). types: 0 user (--add_steps), '
              '1 equipment (NGL steps.txt, or GSI_{site}_{code} in info: '
              'GEONET maintenance in the GSI offset file), 2 earthquake, '
              '3 processing; applied: removed (1) or not (0). Type 0 is '
              'removed without the significance test', file=f)
        print(f'# Each ENU component fitted within +-{args.step_win} days '
              'by a + b*t + annual + semiannual + steps; removed if '
              f'|offset| >= {args.step_thre} mm and >= {args.step_nsig}*sigma '
              'and the date has no earthquake step. nan: <10 days on a side',
              file=f)
        print('# Dates without data between them are treated as one step '
              '(at the first date, all dates in info)', file=f)
        print('# sigma = max(sigma_formal, sigma_emp). sigma_formal: formal '
              'error scaled by residual rms; sigma_emp: robust std of offsets '
              'estimated at dates without steps (per station and component)',
              file=f)
        print('# sta date comp types offset sigma sigma_formal sigma_emp '
              'applied info', file=f)
        for rec in offsets:
            date = gnss_lib.mjd2date(rec['mjd']).strftime('%Y%m%d')
            types = ','.join(str(t) for t in rec['types'])
            print(f"{rec['sta']} {date} {rec['comp']} {types} "
                  f"{rec['offset']:.2f} {rec['sigma']:.2f} "
                  f"{rec['sigma_formal']:.2f} {rec['sigma_emp']:.2f} "
                  f"{int(rec['applied'])} {rec['info']}", file=f)

    with open(os.path.join(outdir, 'jumps.txt'), 'w', encoding='utf-8') as f:
        print('# Possible steps not in the lists (not corrected). '
              'jump (mm) = median of 15 days after - before', file=f)
        print('# sta date comp jump', file=f)
        for j in jumps:
            date = gnss_lib.mjd2date(j['mjd']).strftime('%Y%m%d')
            print(f"{j['sta']} {date} {j['comp']} {j['jump']:.1f}", file=f)

    # Map
    vel_plot = np.where(valid, vel, np.nan)
    if ref_mode == 'insar':
        vel_plot = vel_plot - rr['vel_map']
    else:
        # Mean of all pixels if the ref area is masked
        vel_ref = vel[ry1:ry2, rx1:rx2].ravel()
        vel_ref = vel_ref[rv if rv.any() else np.isfinite(vel_ref)]
        if vel_ref.size:
            vel_plot = vel_plot - vel_ref.mean()
    extent = [lon1-dlon/2, lon2+dlon/2, lat2+dlat/2, lat1-dlat/2]
    pad = 0.02  # include a ref station outside the area, with a margin
    if ref is not None:
        bbox = [min(bbox[0], rr['lon']-pad), max(bbox[1], rr['lon']+pad),
                min(bbox[2], rr['lat']-pad), max(bbox[3], rr['lat']+pad)]
    plot_map(os.path.join(outdir, 'map.png'), vel_plot, extent, bbox, res,
             ref, ref_mode, lat_mid, refbox)

    # Summary
    print(f"\n{'sta':5s} {'status':9s} {'hgt':>6s} {'n_pix':>6s} "
          f"{'distref':>7s} "
          f"{'vInSAR':>7s} {'vGNSS':>7s} {'dvel':>6s} {'rms':>6s} "
          f"{'corr':>6s}")
    for sta, r in res.items():
        line = (f"{sta:5s} {r['status']:9s} {r['hgt']:6.1f} "
                f"{r['n_pix']:6d}")
        if r['stats']:
            s = r['stats']
            line += (f" {r['dist_ref']:7.1f} {s['vel_insar']:7.2f} "
                     f"{s['vel_gnss']:7.2f} {s['dvel']:6.2f} {s['rms']:6.2f} "
                     f"{s['corr']:6.2f}")
        print(line)
    short = [sta for sta, r in res.items() if r['status'] == 'short']
    if short:
        print(f"\nWARNING: {len(short)} stations are not compared (status "
              f'short) because InSAR and GNSS have fewer than {MIN_N} common '
              f'epochs or these span less than {MIN_SPAN:g} years: '
              f"{' '.join(short)}")
    n_app = sum(rec['applied'] for rec in offsets)
    print(f'\n{n_app} offsets removed (see offsets.txt and enu_*.png)')
    if jumps:
        print('\nWARNING: Possible steps not in the lists (not '
              'corrected; magenta dotted lines in ts_*.png and enu_*.png, '
              'all in jumps.txt):')
        for sta in res:
            js = [j for j in jumps if j['sta'] == sta]
            if len(js) > 3:
                print(f'  {sta} {len(js)} candidates (noisy, or real rapid '
                      'deformation such as winter subsidence)')
                continue
            for j in js:
                date = gnss_lib.mjd2date(j['mjd']).strftime('%Y%m%d')
                print(f"  {sta} {date} {j['comp']} {j['jump']:+.1f} mm")
        print('If they are not real deformation, correct them by '
              '--add_steps STA:YYYYMMDD,...')
    print(f'\nOutput directory: {outdir}')


def parse_args(argv):
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    addarg = parser.add_argument
    addarg('-i', '--input', default='cum_filt.h5',
           help='Input cum*.h5 file with E.geo, N.geo and U.geo '
                '(default: %(default)s)')
    addarg('-o', '--outdir', default=None,
           help='Output directory (default: gnss_ngl in the dir of input)')
    addarg('--dl_dir', default=None,
           help='Directory for downloaded NGL files, can be shared among '
                'tracks. Do not run tracks in parallel while files are '
                'downloaded (first run or --update), because they may '
                'break the files of each other '
                '(default: download in outdir)')
    addarg('--margin', type=float, default=0.,
           help='Margin (deg) around the cum area to select stations '
                '(default: %(default)s)')
    addarg('--exclude_sta', default=None,
           help='Stations not to use, STA,STA,... (neither compared nor used '
                'as the reference), e.g. with a known problem')
    refgrp = parser.add_mutually_exclusive_group()
    refgrp.add_argument(
        '-r', '--ref_area', default=None,
        help='InSAR ref area in pixels, x1:x2/y1:y2 (x2 and y2 not '
             'included, as in other LiCSBAS tools) (default: refarea in '
             'the cum file)')
    refgrp.add_argument(
        '--ref_geo', default=None,
        help='InSAR ref area in geographical coordinates, '
             'lon1/lon2/lat1/lat2 (e.g. -77.1/-77.0/38.0/38.1) '
             '(default: refarea in the cum file)')
    addarg('--ref_sta', default='auto',
           help='Reference station. A station without InSAR (outside the '
                'area or masked) is used for GNSS only, with InSAR relative '
                'to its ref area. auto: the station nearest to the InSAR ref '
                'area among those with data at >=90%% of the epochs; if '
                'less than 2 stations have InSAR, the nearest station with '
                'GNSS at >=90%% of the epochs within ref_search_km (GNSS '
                'only). none: no reference (InSAR relative to its ref area, '
                'GNSS in IGS20, aligned by the mean and trend of the '
                'difference) (default: %(default)s)')
    addarg('--ref_search_km', type=float, default=100.,
           help='Maximum distance (km) from the InSAR ref area to search a '
                'reference station without InSAR (default: %(default)s)')
    addarg('--radius', type=float, default=100.,
           help='Radius (m) around a station to take the median of InSAR '
                '(default: %(default)s)')
    addarg('--win', type=int, default=3,
           help='Half window (days) to take the median of daily GNSS at '
                'each InSAR epoch (default: %(default)s)')
    addarg('--outlier_nsig', type=float, default=10.0,
           help='Remove a GNSS day as an outlier if it deviates from the '
                'running median of 31 days by more than this times the '
                'robust std of the deviation (default: %(default)s)')
    addarg('--add_steps', default=None,
           help='Additional steps known to exist, STA:YYYYMMDD,... '
                '(e.g. J365:20190301,J337:20200115). They are removed '
                'without the significance test (but not at the date of an '
                'earthquake step). Avoid dates within a few days of another '
                'step in offsets.txt, where the offset is poorly determined')
    addarg('--step_win', type=int, default=365,
           help='Half window (days) to fit an offset at a step '
                '(default: %(default)s)')
    addarg('--step_thre', type=float, default=2.0,
           help='Remove an offset only if |offset| >= this (mm) '
                '(default: %(default)s)')
    addarg('--step_nsig', type=float, default=3.0,
           help='Remove an offset only if |offset| >= this * sigma (the '
                'larger of the formal and empirical sigma) '
                '(default: %(default)s)')
    addarg('--no_gsi', action='store_true',
           help='Do not use the dates of GEONET maintenance in the offset '
                'correction file of GSI as steps')
    addarg('--jump_thre', type=float, default=10.0,
           help='Warn of possible steps not in the step lists if the jump '
                'in a component is >= this (mm) and >= 5 times its noise '
                '(default: %(default)s)')
    addarg('--nomask', action='store_true', help='Do not apply mask')
    addarg('--update', action='store_true',
           help='Download NGL (and GSI) files again even if they exist')
    # argparse of python<3.14 takes a negative longitude as an option
    argv = list(argv)
    if '--ref_geo' in argv[:-1]:
        i = argv.index('--ref_geo')
        if re.match(r'-[\d.]', argv[i+1]):
            argv[i:i+2] = [f'--ref_geo={argv[i+1]}']
    return parser.parse_args(argv)


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    args = parse_args(argv)

    start = time.time()
    prog = os.path.basename(sys.argv[0])
    print(f'\n{prog} ver1.0.0 20261222 Y. Morishita')
    print(f"{prog} {' '.join(argv)}\n")

    run(args)

    elapsed_time = datetime.timedelta(seconds=(time.time()-start))
    print(f'\nElapsed time: {elapsed_time}')
    print(f'\n{prog} Successfully finished!!\n')
    print('Please cite the NGL data: Blewitt, G., Hammond, W. C., & '
          'Kreemer, C. (2018), Eos, 99, doi:10.1029/2018EO104623\n')


if __name__ == '__main__':
    main()
