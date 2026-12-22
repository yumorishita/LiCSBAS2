"""
Python3 library for comparing GNSS time series of the Nevada Geodetic
Laboratory (NGL, https://geodesy.unr.edu) with LiCSBAS time series.

NGL files used:
- DataHoldings.txt : station list (position and data period)
- steps.txt        : dates of possible steps (see steps_readme.txt at NGL)
    type 1: equipment change (antenna, receiver or firmware)
    type 2: possible earthquake step
    type 3: software or product change
- {STA}.tenv3      : daily ENU time series in the IGS20 frame

Offset correction file of GEONET by GSI (corrf5_1o.dat, see
https://www.gsi.go.jp/kanshi/faq2_2.html#5): dates of maintenance (antenna,
receiver, radome, etc.) of GEONET stations, which are not in steps.txt of
NGL. The offset values are for the GSI solution and not used.

Reference for the NGL data:
  Blewitt, G., Hammond, W. C., & Kreemer, C. (2018). Harnessing the GPS data
  explosion for interdisciplinary science. Eos, 99.
  https://doi.org/10.1029/2018EO104623

v1.0.0 20261222 Yu Morishita
"""
import datetime as dt
import math

import numpy as np

URL_HOLDINGS = 'https://geodesy.unr.edu/NGLStationPages/DataHoldings.txt'
URL_STEPS = 'https://geodesy.unr.edu/NGLStationPages/steps.txt'
URL_TENV3 = 'https://geodesy.unr.edu/gps_timeseries/IGS20/tenv3/IGS20/{}.tenv3'
URL_GSI_OFFSETS = 'https://mekira.gsi.go.jp/JAPANESE/corrf5_1o.dat'

# Codes in the GSI offset file that are not used: initial offset (no date)
# and pillar tilt by an earthquake (at the date of the earthquake, whose
# step is real deformation and not corrected)
GSI_SKIP = ('Z', 'N')
JAPAN = (122.0, 154.0, 20.0, 46.5)  # lon1, lon2, lat1, lat2 for GEONET

MJD0 = dt.date(1858, 11, 17)
MONTHS = {m: i+1 for i, m in enumerate(
    ['JAN', 'FEB', 'MAR', 'APR', 'MAY', 'JUN',
     'JUL', 'AUG', 'SEP', 'OCT', 'NOV', 'DEC'])}

# Step types. 1-3 are those of NGL steps.txt; 0 is for steps given by user.
STEP_USER, STEP_EQUIP, STEP_EQ, STEP_PROC = 0, 1, 2, 3
# Earthquake steps are real deformation and never corrected.
STEP_CORRECTABLE = (STEP_USER, STEP_EQUIP, STEP_PROC)

R_EARTH = 6378137.0


def date2mjd(d):
    """
    Modified Julian Day of a date (datetime.date, or yyyymmdd as int or str).
    """
    if not isinstance(d, dt.date):
        s = str(d)
        d = dt.date(int(s[:4]), int(s[4:6]), int(s[6:8]))
    return (d - MJD0).days


def mjd2date(mjd):
    return MJD0 + dt.timedelta(days=int(mjd))


def yymmmdd2mjd(s):
    """
    MJD from the YYMMMDD format of NGL (e.g. 96DEC03). The month name is
    parsed without the locale. Years 80-99 are 19xx, 00-79 are 20xx.
    """
    yy = int(s[:2])
    year = 1900+yy if yy >= 80 else 2000+yy
    return date2mjd(dt.date(year, MONTHS[s[2:5].upper()], int(s[5:7])))


def mjd2yr(mjd):
    """Decimal year (365.25-day years from 2000-01-01)."""
    return 2000.0 + (np.asarray(mjd, dtype=np.float64) - 51544)/365.25


def wrap_lon(lon, center):
    """lon shifted by a multiple of 360 to within +-180 of center."""
    return lon - 360*round((lon - center)/360)


def read_holdings(file):
    """
    Read DataHoldings.txt of NGL.
    Returns dict {sta: dict(lat, lon, hgt, mjd1, mjd2, orig)}.
    lon is normalized to -180..180 (the file has e.g. -229 for 130.8).
    orig is the original station name (e.g. GEONET 4-digit code) or ''.
    """
    stations = {}
    with open(file, encoding='utf-8', errors='replace') as f:
        next(f, None)  # header
        for line in f:
            cols = line.split()
            if len(cols) < 11:
                continue
            try:
                lat = float(cols[1])
                lon = (float(cols[2]) + 180) % 360 - 180
                hgt = float(cols[3])
                mjd1 = date2mjd(dt.date.fromisoformat(cols[7]))
                mjd2 = date2mjd(dt.date.fromisoformat(cols[8]))
            except ValueError:
                continue
            stations[cols[0]] = dict(lat=lat, lon=lon, hgt=hgt, mjd1=mjd1,
                                     mjd2=mjd2,
                                     orig=cols[11] if len(cols) > 11 else '')
    return stations


def select_stations(stations, lon1, lon2, lat1, lat2, mjd1, mjd2):
    """
    Names of stations within lon1-lon2/lat1-lat2 whose data period overlaps
    mjd1-mjd2, sorted by name.
    """
    names = [sta for sta, s in stations.items()
             if lon1 <= s['lon'] <= lon2 and lat1 <= s['lat'] <= lat2
             and s['mjd1'] <= mjd2 and s['mjd2'] >= mjd1]
    return sorted(names)


def read_steps(file, stas=None):
    """
    Read steps.txt of NGL.
    Returns dict {sta: [(mjd, type, info), ...]} for stations in stas
    (all if None). info is the equipment change description for types 1
    and 3, and 'M{mag} {dist}km {eventID}' for type 2.
    """
    stas = None if stas is None else set(stas)
    steps = {}
    with open(file, encoding='utf-8', errors='replace') as f:
        for line in f:
            cols = line.split()
            if len(cols) < 3 or (stas is not None and cols[0] not in stas):
                continue
            try:
                mjd = yymmmdd2mjd(cols[1])
                typ = int(cols[2])
            except (ValueError, KeyError):
                continue
            if typ == STEP_EQ and len(cols) >= 7:
                info = f'M{cols[5]} {cols[4]}km {cols[6]}'
            else:
                info = ' '.join(cols[3:])
            steps.setdefault(cols[0], []).append((mjd, typ, info))
    return steps


def read_gsi_offsets(file):
    """
    Read the dates of offsets in the offset correction file of GEONET by
    GSI (corrf5_1o.dat, Shift_JIS, lines of
    site,YYYY/MM/DD,dx,dy,dz,db,dl,dh,code). code is the kind of
    maintenance, e.g. A1 antenna change, J1 receiver change, C4 radome
    removed and reattached (see the header of the file). The offset values
    are not read. Codes in GSI_SKIP are skipped.
    Returns dict {site: [(mjd, code), ...]}, e.g. {'950240': [...]}.
    """
    offsets = {}
    with open(file, 'rb') as f:
        for line in f:
            cols = [c.strip() for c in
                    line.decode('shift_jis', errors='replace').split(',')]
            if len(cols) < 9 or cols[0].startswith('#'):
                continue
            ymd = cols[1].split('/')
            code = cols[8]
            if (len(ymd) != 3 or not code
                    or set(code.split('-')) & set(GSI_SKIP)):
                continue
            try:
                mjd = date2mjd(dt.date(*[int(s) for s in ymd]))
            except ValueError:
                continue
            offsets.setdefault(cols[0], []).append((mjd, code))
    return offsets


def gsi_steps(stations, offsets):
    """
    Steps of NGL stations at the dates in the GSI offset file. A GEONET
    station is identified by its original name in NGL (orig, e.g. 0240 of
    J240), which is the last 4 characters of the GSI site code (e.g.
    950240), and its position in Japan. Names that are not unique are
    skipped.
    Returns dict {sta: [(mjd, STEP_EQUIP, 'GSI_{site}_{code}'), ...]}.
    """
    sites = {}
    for site in offsets:
        sites.setdefault(site[-4:], []).append(site)
    origs = {}
    for sta, s in stations.items():
        if (s['orig'] and JAPAN[0] <= s['lon'] <= JAPAN[1]
                and JAPAN[2] <= s['lat'] <= JAPAN[3]):
            origs.setdefault(s['orig'], []).append(sta)
    steps = {}
    for orig, stas in origs.items():
        if len(stas) == 1 and len(sites.get(orig, [])) == 1:
            site = sites[orig][0]
            steps[stas[0]] = [(mjd, STEP_EQUIP, f'GSI_{site}_{c}')
                              for mjd, c in offsets[site]]
    return steps


def read_tenv3(file):
    """
    Read a tenv3 file of NGL.
    Returns dict with
      mjd (int), e, n, u (mm, relative to the integer meters of the first
      epoch), se, sn, su (mm), lat, lon (deg, median, lon in -180..180).
    """
    # cols: 3 MJD, 7 e0, 8 east, 9 n0, 10 north, 11 u0, 12 up,
    #       14-16 sig_e/n/u, 20 lat, 21 lon
    d = np.loadtxt(file, skiprows=1, ndmin=2,
                   usecols=(3, 7, 8, 9, 10, 11, 12, 14, 15, 16, 20, 21))
    ts = {'mjd': d[:, 0].astype(np.int64)}
    for i, comp in enumerate(['e', 'n', 'u']):
        intm = d[:, 1+2*i]
        ts[comp] = ((intm - intm[0]) + d[:, 2+2*i])*1000
        ts['s'+comp] = d[:, 7+i]*1000
    ts['lat'] = float(np.median(d[:, 10]))
    ts['lon'] = float((np.median(d[:, 11]) + 180) % 360 - 180)
    return ts


def find_outliers(y, half=15, nsig=10.0):
    """
    Outliers in y (sorted by time): |y - running median of 2*half+1
    samples| > nsig * robust std (1.4826*MAD) of the deviation. A centered
    running median follows steps, so samples next to a step are kept.
    It does not follow a step (e.g. an earthquake) within the last or first
    ~half/2 samples, so samples there are kept if at least 3 of them
    (including itself) agree with each other within the threshold.
    Returns bool array (True for outliers). NaN is not an outlier.
    """
    y = np.asarray(y, dtype=np.float64)
    out = np.zeros(len(y), dtype=bool)
    ok = np.isfinite(y)
    v = y[ok]
    if len(v) < 2*half+1:
        return out
    pad = np.pad(v, half, mode='reflect')
    med = np.median(np.lib.stride_tricks.sliding_window_view(
        pad, 2*half+1), axis=1)
    r = v - med
    sd = 1.4826*np.median(np.abs(r - np.median(r)))
    bad = np.abs(r) > nsig*sd
    n_end = (half+1)//2
    for end in (slice(None, n_end), slice(-n_end, None)):
        w = v[end]
        n_agree = (np.abs(w[:, None] - w) <= nsig*sd).sum(axis=0)
        bad[end] &= n_agree < 3
    out[np.where(ok)[0]] = bad
    return out


def remove_outliers(ts, half=15, nsig=10.0):
    """
    Remove days that are outliers (see find_outliers) in any of e, n, u.
    Returns a copy of ts without those days and the number of days removed.
    """
    order = np.argsort(ts['mjd'], kind='stable')
    ts = {k: (v[order] if isinstance(v, np.ndarray) else v)
          for k, v in ts.items()}
    bad = np.zeros(len(ts['mjd']), dtype=bool)
    for comp in ['e', 'n', 'u']:
        bad |= find_outliers(ts[comp], half, nsig)
    tsc = {k: (v[~bad] if isinstance(v, np.ndarray) else v)
           for k, v in ts.items()}
    return tsc, int(bad.sum())


def group_steps(mjd, step_mjds):
    """
    Group the step dates that have no data (at mjd) between them. Their
    offsets cannot be separated, so they have to be estimated as one step.
    Returns a list of lists of dates, sorted.
    """
    step_mjds = sorted(set(int(s) for s in step_mjds))
    groups = {}
    for s, n in zip(step_mjds, np.searchsorted(np.sort(mjd), step_mjds)):
        groups.setdefault(int(n), []).append(s)  # n: number of data before
    return list(groups.values())


def estimate_steps(mjd, y, step_mjds, win=365, min_n=10, targets=None):
    """
    Estimate the offset at each step date in y (one component), or only at
    the steps of the indices in targets.
    For each step, data within +-win days are fitted by
        a + b*t + annual + semiannual + sum_j d_j*H(t - t_j)
    where j runs over all steps inside the window (other steps are estimated
    together so that they do not bias the offset). H is 1 from the step day.
    step_mjds must have data between them (see group_steps).
    Returns offsets and 1-sigma (formal error scaled by the residual rms;
    underestimated for colored noise). NaN where fewer than min_n data are
    on either side of the step or the fit is singular (and where not
    estimated).
    """
    mjd = np.asarray(mjd)
    y = np.asarray(y, dtype=np.float64)
    step_mjds = np.asarray(step_mjds)
    off = np.full(len(step_mjds), np.nan)
    sig = np.full(len(step_mjds), np.nan)
    ok = np.isfinite(y)
    for k in (range(len(step_mjds)) if targets is None else targets):
        tk = step_mjds[k]
        ix = ok & (np.abs(mjd - tk) <= win)
        t = mjd[ix]
        yk = y[ix]
        if (t < tk).sum() < min_n or (t >= tk).sum() < min_n:
            continue
        js = [j for j, tj in enumerate(step_mjds) if t.min() < tj <= t.max()]
        tyr = (t - tk)/365.25
        cols = [np.ones_like(tyr), tyr,
                np.sin(2*np.pi*tyr), np.cos(2*np.pi*tyr),
                np.sin(4*np.pi*tyr), np.cos(4*np.pi*tyr)]
        cols += [(t >= step_mjds[j]).astype(np.float64) for j in js]
        G = np.column_stack(cols)
        m, _, rank, _ = np.linalg.lstsq(G, yk, rcond=None)
        if rank < G.shape[1] or len(yk) <= G.shape[1]:
            continue
        r = yk - G @ m
        s2 = r @ r/(len(yk) - G.shape[1])
        cov = np.linalg.inv(G.T @ G)*s2
        i = 6 + js.index(k)
        off[k] = m[i]
        sig[k] = math.sqrt(cov[i, i])
    return off, sig


def empirical_sigma(mjd, y, step_mjds, win=365, min_n=10, every=15,
                    ex_days=60, min_dates=10):
    """
    Empirical 1-sigma of an offset estimated by estimate_steps: the robust
    std of the offsets estimated in the same way at pseudo step dates every
    `every` days that are more than ex_days from the steps in step_mjds
    (estimated together where in the window). Unlike the formal error, it
    includes time-correlated noise and unmodeled variations (e.g. seasonal
    ones differing from year to year), which make the formal error too
    small by a factor of 2-3 or more for daily GNSS.
    NaN if offsets are estimated at fewer than min_dates dates.
    """
    mjd = np.asarray(mjd)
    y = np.asarray(y, dtype=np.float64)
    known = np.array(sorted(set(int(s) for s in step_mjds)), dtype=np.int64)
    ok = np.isfinite(y)
    if ok.sum() < 2*min_n:
        return np.nan
    firsts = [g[0] for g in group_steps(mjd[ok], known)]
    offs = []
    for f in range(int(mjd[ok].min()) + every, int(mjd[ok].max()), every):
        if known.size and np.abs(known - f).min() <= ex_days:
            continue
        ks = sorted([s for s in firsts if abs(s - f) <= win] + [f])
        i = ks.index(f)
        off, _ = estimate_steps(mjd, y, ks, win, min_n, targets=[i])
        if np.isfinite(off[i]):
            offs.append(off[i])
    return (float(robust_std(np.array(offs))) if len(offs) >= min_dates
            else np.nan)


def correct_steps(ts, steps, win=365, thre=2.0, nsig=3.0, min_n=10,
                  emp=True, force=(STEP_USER,)):
    """
    Estimate offsets at all steps and remove those of correctable types
    (user, equipment, processing change) that are significant
    (|offset| >= thre mm and >= nsig*sigma), each ENU component separately.
    Steps of types in force (default: given by the user, who knows that
    they exist) are removed without the significance test.
    sigma is the larger of the formal error and the empirical sigma
    (empirical_sigma, the same for all steps of a component; not used if
    emp is False).
    Earthquake steps are estimated (as nuisance parameters, and for the
    record) but never removed, because they are real deformation. A date
    with an earthquake and another type of step is not corrected either.
    Steps without data between them (e.g. in a gap of the data) are treated
    as one step in the same way, at the first date.

    ts    : dict from read_tenv3
    steps : [(mjd, type, info), ...]
    Returns a corrected copy of ts and a list of records
      dict(mjd, types, info, comp, offset, sigma, sigma_formal, sigma_emp,
           applied).
    info has the dates (yyyymmdd) if the step consists of several dates.
    """
    dates = {}
    for group in group_steps(ts['mjd'], [s[0] for s in steps]):
        for mjd, typ, info in sorted(steps, key=lambda s: s[0]):
            if mjd not in group:
                continue
            if len(group) > 1:
                info = f'{mjd2date(mjd):%Y%m%d} {info}'.strip()
            dates.setdefault(group[0], []).append((typ, info))
    step_mjds = sorted(dates)
    tsc = dict(ts)
    records = []
    if not step_mjds:
        return tsc, records
    for comp in ['e', 'n', 'u']:
        off, sig = estimate_steps(ts['mjd'], ts[comp], step_mjds, win, min_n)
        sig_emp = (empirical_sigma(ts['mjd'], ts[comp], step_mjds, win,
                                   min_n) if emp else np.nan)
        yc = np.array(ts[comp], dtype=np.float64)
        for k, tk in enumerate(step_mjds):
            types = sorted(set(t for t, _ in dates[tk]))
            correctable = all(t in STEP_CORRECTABLE for t in types)
            forced = any(t in force for t in types)
            sig_k = float(np.fmax(sig[k], sig_emp))  # NaN ignored
            applied = bool(correctable and np.isfinite(off[k])
                           and (forced or (abs(off[k]) >= thre
                                           and abs(off[k]) >= nsig*sig_k)))
            if applied:
                yc[ts['mjd'] >= tk] -= off[k]
            records.append(dict(mjd=tk, types=types,
                                info='; '.join(i for _, i in dates[tk] if i),
                                comp=comp, offset=off[k], sigma=sig_k,
                                sigma_formal=sig[k], sigma_emp=sig_emp,
                                applied=applied))
        tsc[comp] = yc
    return tsc, records


def detect_jumps(mjd, y, thre=10.0, nsig=5.0, half=15, exclude=(),
                 ex_days=15):
    """
    Candidate dates of steps not in the step list, for a warning.
    d is the median of half samples from the day minus the median of half
    samples before the day. A candidate is a local maximum of |d| that is
    >= thre (mm) and >= nsig times the robust std (1.4826*MAD) of d,
    separated by more than half samples from larger ones and by more than
    ex_days from the dates in exclude (known steps).
    Not to be corrected automatically: rapid real deformation (e.g. winter
    subsidence by groundwater pumping) can also look like a step.
    Returns [(mjd, jump), ...] sorted by date.
    """
    mjd = np.asarray(mjd)
    y = np.asarray(y, dtype=np.float64)
    ok = np.isfinite(y)
    order = np.argsort(mjd[ok], kind='stable')
    t = mjd[ok][order]
    v = y[ok][order]
    n = len(v)
    if n < 2*half:
        return []
    med = np.median(np.lib.stride_tricks.sliding_window_view(v, half),
                    axis=1)  # med[i] = median(v[i:i+half])
    ii = np.arange(half, n-half+1)
    d = med[ii] - med[ii-half]
    thre = max(thre, nsig*1.4826*np.median(np.abs(d - np.median(d))))
    exclude = np.asarray(exclude)
    found = []
    for k in np.argsort(-np.abs(d), kind='stable'):
        if abs(d[k]) < thre:
            break
        i = ii[k]
        if any(abs(i - j) <= half for j, _ in found):
            continue
        i = _refine_split(v, i, half)
        if exclude.size and np.min(np.abs(exclude - t[i])) <= ex_days:
            continue
        found.append((i, d[k]))
    return sorted((int(t[i]), float(dk)) for i, dk in found)


def _refine_split(v, i, half):
    """
    Index of the first sample after a step near i: the split within
    +-half samples minimizing the L1 misfit of a constant on each side.
    (d of detect_jumps has a plateau for a large step, so its maximum does
    not locate the step.)
    """
    a = max(i - 2*half, 0)
    b = min(i + 2*half, len(v))
    w = v[a:b]
    best, cost_min = i, np.inf
    for j in range(max(i-half, a+1), min(i+half, b-1) + 1):
        w1, w2 = w[:j-a], w[j-a:]
        cost = (np.abs(w1 - np.median(w1)).sum()
                + np.abs(w2 - np.median(w2)).sum())
        if cost < cost_min:
            best, cost_min = j, cost
    return best


def enu2los(e, n, u, E, N, U):
    """
    LOS displacement (positive toward the satellite, as LiCSBAS cum) from
    ENU displacements and the LOS unit vector from ground to satellite
    (E.geo, N.geo, U.geo of LiCSBAS).
    """
    return e*E + n*N + u*U


def robust_std(v, axis=None):
    """1.4826*MAD, the std for normal distribution, ignoring NaN."""
    med = np.nanmedian(v, axis=axis, keepdims=True)
    mad = np.nanmedian(np.abs(v - med), axis=axis)
    return 1.4826*mad


def resample(mjd, y, mjd_out, half=3):
    """
    Median and robust std (1.4826*MAD, the scatter of the daily values, not
    divided by sqrt(n) because daily values are correlated) of y within
    +-half days of each mjd_out.
    Returns (median, std); median is NaN where no data, std is NaN where
    fewer than 3 data.
    """
    mjd = np.asarray(mjd)
    y = np.asarray(y, dtype=np.float64)
    order = np.argsort(mjd, kind='stable')
    mjd_s = mjd[order]
    y_s = y[order]
    out = np.full(len(mjd_out), np.nan)
    sig = np.full(len(mjd_out), np.nan)
    for i, t in enumerate(mjd_out):
        i1 = np.searchsorted(mjd_s, t - half, 'left')
        i2 = np.searchsorted(mjd_s, t + half, 'right')
        v = y_s[i1:i2]
        v = v[np.isfinite(v)]
        if v.size:
            out[i] = np.median(v)
        if v.size >= 3:
            sig[i] = robust_std(v)
    return out, sig


def dist_km(lon1, lat1, lon2, lat2):
    """Distance (km) between two points (great circle)."""
    p1, p2 = np.deg2rad(lat1), np.deg2rad(lat2)
    dl = np.deg2rad(lon2 - lon1)
    c = np.sin(p1)*np.sin(p2) + np.cos(p1)*np.cos(p2)*np.cos(dl)
    return float(R_EARTH/1000*np.arccos(np.clip(c, -1, 1)))


def pixels_within(lon, lat, radius, lat1, dlat, lon1, dlon, width, length):
    """
    Indices (ys, xs) of pixels whose centers are within radius (m) of
    lon/lat. The nearest pixel is always included. Empty arrays if the
    nearest pixel is outside the grid. lat1/lon1 are of the first pixel
    center (grid registration) and dlat is negative.
    """
    x0 = int(np.round((lon - lon1)/dlon))
    y0 = int(np.round((lat - lat1)/dlat))
    if not (0 <= x0 < width and 0 <= y0 < length):
        return np.array([], dtype=int), np.array([], dtype=int)
    dy_m = abs(dlat)*np.pi/180*R_EARTH
    dx_m = abs(dlon)*np.pi/180*R_EARTH*np.cos(np.deg2rad(lat))
    rx = int(np.ceil(radius/dx_m))
    ry = int(np.ceil(radius/dy_m))
    xs = np.arange(max(x0-rx, 0), min(x0+rx+1, width))
    ys = np.arange(max(y0-ry, 0), min(y0+ry+1, length))
    yy, xx = np.meshgrid(ys, xs, indexing='ij')
    dist = np.hypot(np.deg2rad(lon1 + xx*dlon - lon)*R_EARTH
                    * np.cos(np.deg2rad(lat)),
                    np.deg2rad(lat1 + yy*dlat - lat)*R_EARTH)
    sel = (dist <= radius) | ((yy == y0) & (xx == x0))
    return yy[sel], xx[sel]


def median_ts(cube, valid):
    """
    Median time series over pixels.
    cube  : (n_im, ny, nx) cum in a window
    valid : (ny, nx) bool, pixels to use
    Returns (median, std, n_pix): (n_im,) arrays of the median and robust
    std (1.4826*MAD, the scatter among pixels, NaN if fewer than 3 pixels),
    and the number of pixels.
    """
    n_pix = int(valid.sum())
    nan = np.full(cube.shape[0], np.nan)
    if n_pix == 0:
        return nan, nan.copy(), 0
    v = cube[:, valid]
    sig = robust_std(v, axis=1) if n_pix >= 3 else nan
    return np.nanmedian(v, axis=1), sig, n_pix


def compare(dyear, insar, gnss, min_n=10, min_span=1.0, detrend=False):
    """
    Align gnss to insar over the common epochs by the mean difference, or
    by the mean and linear trend of the difference if detrend (for gnss
    and insar with different references, e.g. IGS20 and the ref area).
    The two series have different zeros (InSAR is 0 at the first epoch,
    GNSS is arbitrary), and the mean over all common epochs is less noisy
    than the value at one epoch.
    Returns aligned gnss and dict(n, span, vel_insar, vel_gnss, dvel, rms,
    corr, offset, trend). offset (mm, at the mean time of the common
    epochs) and trend (mm/yr, 0 unless detrend) are what was added to gnss.
    Velocities are those before the alignment; rms is of the difference
    after it. Statistics are NaN if the common epochs are fewer than min_n
    or span less than min_span years.
    """
    c = np.isfinite(insar) & np.isfinite(gnss)
    span = float(dyear[c].max() - dyear[c].min()) if c.any() else 0.0
    stats = dict(n=int(c.sum()), span=span, vel_insar=np.nan,
                 vel_gnss=np.nan, dvel=np.nan, rms=np.nan, corr=np.nan,
                 offset=np.nan, trend=np.nan)
    if c.sum() < max(min_n, 3) or span < min_span:
        return np.array(gnss, dtype=np.float64), stats
    vi = np.polyfit(dyear[c], insar[c], 1)[0]
    vg = np.polyfit(dyear[c], gnss[c], 1)[0]
    t0 = dyear[c].mean()
    if detrend:
        trend, offset = np.polyfit(dyear[c] - t0, insar[c] - gnss[c], 1)
    else:
        trend, offset = 0.0, np.mean(insar[c] - gnss[c])
    gnss_al = gnss + offset + trend*(dyear - t0)
    stats.update(offset=float(offset), trend=float(trend))
    stats.update(vel_insar=vi, vel_gnss=vg, dvel=vi-vg,
                 rms=float(np.sqrt(np.mean((insar[c] - gnss_al[c])**2))))
    if np.std(insar[c]) > 0 and np.std(gnss_al[c]) > 0:
        stats['corr'] = float(np.corrcoef(insar[c], gnss_al[c])[0, 1])
    return gnss_al, stats
