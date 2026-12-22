"""Tests for LiCSBAS_gnss_lib and LiCSBAS_gnss_ngl.py (offline, no network)."""
import datetime as dt
import importlib.util

import h5py
import numpy as np
import pytest

import LiCSBAS_gnss_lib as gnss_lib


def write_tenv3(path, sta, mjd, e, n, u, lat, lon, hgt=100.0):
    """Write a tenv3 file of NGL from ENU in mm (lon may be e.g. -220)."""
    head = ('site YYMMMDD yyyy.yyyy __MJD week d reflon _e0(m) __east(m) '
            '____n0(m) _north(m) u0(m) ____up(m) _ant(m) sig_e(m) sig_n(m) '
            'sig_u(m) __corr_en __corr_eu __corr_nu _latitude(deg) '
            '_longitude(deg) __height(m)\n')
    with open(path, 'w', encoding='utf-8') as f:
        f.write(head)
        for m, ee, nn, uu in zip(mjd, e, n, u):
            d = gnss_lib.mjd2date(m)
            yymmmdd = (d.strftime('%y') + d.strftime('%b').upper()
                       + d.strftime('%d'))
            em, nm, um = 1234 + ee/1000, 3900000 + nn/1000, 100 + uu/1000
            e0, n0, u0 = np.floor(em), np.floor(nm), np.floor(um)
            yr = float(gnss_lib.mjd2yr(m))
            f.write(f'{sta} {yymmmdd} {yr:.4f} {m} 2000 1 {lon:.1f} '
                    f'{e0:.0f} {em-e0:.6f} {n0:.0f} {nm-n0:.6f} {u0:.0f} '
                    f'{um-u0:.6f} 0.0000 0.001 0.001 0.004 0.0 0.0 0.0 '
                    f'{lat:.10f} {lon:.10f} {hgt:.5f}\n')


def write_holdings(path, rows):
    """rows: (sta, lat, lon, dtbeg, dtend, orig or None)"""
    with open(path, 'w', encoding='utf-8') as f:
        f.write('Sta  Lat(deg)   Long(deg) Hgt(m)  X(m)  Y(m)  Z(m)  Dtbeg  '
                'Dtend  Dtmod  NumSol StaOrigName\n')
        for sta, lat, lon, b, e, orig in rows:
            orig = f' {orig}' if orig else ''
            f.write(f'{sta} {lat} {lon} 100.0 0 0 0 {b} {e} 2025-09-25 '
                    f'1000{orig}\n')


def write_gsi(path, rows):
    """GSI offset file (Shift_JIS). rows: (site, YYYY/MM/DD, code)"""
    head = ('#corr.datF5.1\n#更新日 2026-11-20\n#凡例\n'
            '#A1:[アンテナ交換（異機種）]N:[地震に伴うピラー傾斜]'
            'Z:[初期オフセット]\n#site,day,dx,dy,dz,db,dl,dh,comment\n')
    body = ''.join(f'{site},{day},0.001,0.002,0.003,0.000000001,'
                   f'0.000000002,0.0040,{code}\n' for site, day, code in rows)
    with open(path, 'wb') as f:
        f.write((head + body).encode('shift_jis'))


def synth_series(n_day=1460, seed=0, vel=3.0, amp=4.0, noise=1.0):
    rng = np.random.default_rng(seed)
    mjd = np.arange(n_day) + gnss_lib.date2mjd(20180101)
    tyr = (mjd - mjd[0])/365.25
    y = vel*tyr + amp*np.sin(2*np.pi*tyr) + rng.normal(0, noise, n_day)
    return mjd, y


def test_dates():
    assert gnss_lib.date2mjd(20000101) == 51544
    assert gnss_lib.date2mjd('20000101') == 51544
    assert gnss_lib.date2mjd(dt.date(2000, 1, 1)) == 51544
    assert gnss_lib.mjd2date(51544) == dt.date(2000, 1, 1)
    assert gnss_lib.yymmmdd2mjd('96DEC03') == gnss_lib.date2mjd(19961203)
    assert gnss_lib.yymmmdd2mjd('26oct27') == gnss_lib.date2mjd(20261027)
    assert gnss_lib.mjd2yr(51544) == pytest.approx(2000.0)


def test_read_holdings_and_select(tmp_path):
    f = tmp_path / 'DataHoldings.txt'
    write_holdings(f, [
        ('J001', 34.5, -224.27, '1996-03-21', '2026-10-27', '0001'),
        ('ABCD', 34.6, 135.80, '2010-01-01', '2014-12-31', None),
        ('FAR1', 40.0, 135.70, '1996-03-21', '2026-10-27', None)])
    st = gnss_lib.read_holdings(f)
    assert st['J001']['lon'] == pytest.approx(135.73)
    assert st['J001']['orig'] == '0001'
    assert st['ABCD']['orig'] == ''
    m1, m2 = gnss_lib.date2mjd(20150101), gnss_lib.date2mjd(20260101)
    # ABCD ends before the period, FAR1 is outside the area
    assert gnss_lib.select_stations(st, 135.5, 136.0, 34.0, 35.0,
                                    m1, m2) == ['J001']


def test_read_steps(tmp_path):
    f = tmp_path / 'steps.txt'
    f.write_text('J001  18FEB05  1  Antenna_Code_Changed\n'
                 'J001  24JAN01  2   912.011   300.000  7.5 us6000m0xl\n'
                 'J002  18FEB05  1  Receiver_Changed\n'
                 'bad line\n')
    steps = gnss_lib.read_steps(f, ['J001'])
    assert list(steps) == ['J001']
    assert steps['J001'][0] == (gnss_lib.date2mjd(20180205), 1,
                                'Antenna_Code_Changed')
    assert steps['J001'][1][:2] == (gnss_lib.date2mjd(20240101), 2)
    assert 'M7.5' in steps['J001'][1][2]


def test_read_gsi_offsets_and_gsi_steps(tmp_path):
    f = tmp_path / 'corrf5_1o.dat'
    write_gsi(f, [('950001', '0001/01/01', 'Z'),
                  ('950001', '2020/03/01', 'A1'),
                  ('950001', '2019/06/01', 'N'),   # earthquake, skipped
                  ('950001', '2021/01/05', 'A1-J1'),
                  ('93002', '2018/01/01', 'J1'),
                  ('960003', '2018/01/01', 'A2')])
    with open(f, 'ab') as fo:  # trailing spaces in the code, as in the file
        fo.write(b'960004,2017/02/03,0,0,0,0,0,0,C4      \n')
    off = gnss_lib.read_gsi_offsets(f)
    assert off['950001'] == [(gnss_lib.date2mjd(20200301), 'A1'),
                             (gnss_lib.date2mjd(20210105), 'A1-J1')]
    assert off['960004'] == [(gnss_lib.date2mjd(20170203), 'C4')]
    hold = tmp_path / 'DataHoldings.txt'
    period = ('1996-01-01', '2026-01-01')
    write_holdings(hold, [('J001', 35.0, 139.0, *period, '0001'),
                          ('I002', 35.0, 139.0, *period, '3002'),
                          ('D003', 52.0, 13.0, *period, '0003'),
                          ('G004', 35.0, 139.0, *period, '0004'),
                          ('G005', 35.0, 139.0, *period, '0004'),
                          ('ABCD', 35.0, 139.0, *period, None)])
    steps = gnss_lib.gsi_steps(gnss_lib.read_holdings(hold), off)
    # D003 is outside Japan, G004 and G005 share the original name
    assert sorted(steps) == ['I002', 'J001']
    assert steps['J001'][0] == (gnss_lib.date2mjd(20200301),
                                gnss_lib.STEP_EQUIP, 'GSI_950001_A1')
    assert steps['I002'] == [(gnss_lib.date2mjd(20180101),
                              gnss_lib.STEP_EQUIP, 'GSI_93002_J1')]


def test_read_tenv3(tmp_path):
    f = tmp_path / 'J001.tenv3'
    mjd = gnss_lib.date2mjd(20200101) + np.arange(3)
    write_tenv3(f, 'J001', mjd, [0., 1.5, -2.], [0., 10., 20.], [5., 0., -5.],
                34.5, -224.27)
    ts = gnss_lib.read_tenv3(f)
    np.testing.assert_array_equal(ts['mjd'], mjd)
    # Relative to the integer meters of the first epoch, in mm
    np.testing.assert_allclose(np.diff(ts['e']), [1.5, -3.5], atol=1e-3)
    np.testing.assert_allclose(np.diff(ts['n']), [10., 10.], atol=1e-3)
    np.testing.assert_allclose(np.diff(ts['u']), [-5., -5.], atol=1e-3)
    np.testing.assert_allclose(ts['su'], 4.0)
    assert ts['lon'] == pytest.approx(135.73)
    assert ts['lat'] == pytest.approx(34.5)


def test_estimate_steps_recovers_offsets():
    mjd, y = synth_series()
    t1, t2 = mjd[400], mjd[900]
    y = y + 8.0*(mjd >= t1) - 10.0*(mjd >= t2)
    off, sig = gnss_lib.estimate_steps(mjd, y, [t1, t2])
    np.testing.assert_allclose(off, [8.0, -10.0], atol=0.5)
    assert np.all(sig < 0.5)


def test_estimate_steps_too_few_data():
    mjd, y = synth_series()
    off, sig = gnss_lib.estimate_steps(mjd, y, [mjd[5]], min_n=10)
    assert np.isnan(off[0]) and np.isnan(sig[0])


def test_correct_steps_keeps_earthquake_steps():
    mjd, y = synth_series()
    t_eq, t_small, t_both = mjd[300], mjd[700], mjd[1100]
    t_equip, t_user, t_user_eq = mjd[500], mjd[900], mjd[1300]
    y = (y + 8.0*(mjd >= t_equip) - 10.0*(mjd >= t_eq) + 0.5*(mjd >= t_small)
         + 6.0*(mjd >= t_both) + 1.0*(mjd >= t_user) - 5.0*(mjd >= t_user_eq))
    ts = {'mjd': mjd, 'e': y.copy(), 'n': y.copy(), 'u': y.copy()}
    steps = [(t_equip, 1, 'Antenna'), (t_eq, 2, 'M6'), (t_small, 3, 'proc'),
             (t_both, 1, 'Antenna'), (t_both, 2, 'M5'), (t_user, 0, 'user'),
             (t_user_eq, 0, 'user'), (t_user_eq, 2, 'M5')]
    tsc, recs = gnss_lib.correct_steps(ts, steps)
    applied = {(r['mjd'], r['comp']): r['applied'] for r in recs}
    assert applied[(t_equip, 'u')]
    assert not applied[(t_eq, 'u')]      # earthquake: real deformation
    assert not applied[(t_small, 'u')]   # below the threshold
    assert not applied[(t_both, 'u')]    # earthquake on the same day
    assert applied[(t_user, 'u')]        # by user: without the test
    assert not applied[(t_user_eq, 'u')]  # by user, but with an earthquake

    def jump(v, t):
        return (np.median(v[(mjd >= t) & (mjd < t+20)])
                - np.median(v[(mjd < t) & (mjd >= t-20)]))

    assert abs(jump(tsc['u'], t_equip)) < 2.0
    assert jump(tsc['u'], t_eq) < -7.0
    assert jump(tsc['u'], t_both) > 4.0
    np.testing.assert_array_equal(ts['u'], y)  # input not modified


def test_group_steps():
    mjd = [1, 2, 3, 10, 11]
    assert gnss_lib.group_steps(mjd, [10, 3, 5, 4, 4, 11, 2]) == \
        [[2], [3], [4, 5, 10], [11]]
    assert gnss_lib.group_steps(mjd, []) == []


@pytest.mark.parametrize('typ, applied', [(3, True), (2, False)])
def test_correct_steps_merges_steps_in_gap(typ, applied):
    """Steps without data between them are estimated as one step, which is
    an earthquake if any of them is, and do not disturb other steps."""
    mjd, y = synth_series()
    t1, t2, t3 = mjd[500], mjd[508], mjd[700]
    y = y + 30.0*(mjd >= t1) + 10.0*(mjd >= t3)
    ok = (mjd < t1) | (mjd >= mjd[515])
    ts = {'mjd': mjd[ok], 'e': y[ok], 'n': y[ok], 'u': y[ok]}
    # Not sorted
    steps = [(t3, 1, 'Receiver'), (t2, typ, 'info2'), (t1, 1, 'Antenna')]
    tsc, recs = gnss_lib.correct_steps(ts, steps)
    recs = [r for r in recs if r['comp'] == 'u']
    assert [r['mjd'] for r in recs] == [t1, t3]
    assert recs[0]['types'] == sorted([1, typ])
    assert recs[0]['info'] == (f'{gnss_lib.mjd2date(t1):%Y%m%d} Antenna; '
                               f'{gnss_lib.mjd2date(t2):%Y%m%d} info2')
    assert recs[1]['info'] == 'Receiver'
    np.testing.assert_allclose([r['offset'] for r in recs], [30.0, 10.0],
                               atol=0.7)
    assert np.isfinite(recs[0]['sigma_emp'])
    assert [r['applied'] for r in recs] == [applied, True]
    left = 0.0 if applied else 30.0
    d = tsc['u'] - (y[ok] - 30.0*(ts['mjd'] >= t1) - 10.0*(ts['mjd'] >= t3))
    assert np.median(d[ts['mjd'] >= t3]) == pytest.approx(left, abs=1.0)


def test_empirical_sigma():
    rng = np.random.default_rng(3)
    mjd = np.arange(3000) + gnss_lib.date2mjd(20150101)
    tyr = (mjd - mjd[0])/365.25
    white = 2.0*rng.normal(size=mjd.size)
    # Time-correlated noise: random walk, and seasonal changing every year
    walk = np.cumsum(0.3*rng.normal(size=mjd.size))
    amp = np.repeat(rng.normal(0, 3, 10), 366)[:mjd.size]
    colored = white + walk + amp*np.sin(2*np.pi*tyr)
    t = mjd[1500]
    for y, lo, hi in [(white, 0.7, 1.6), (colored, 2.0, 100)]:
        _, sig = gnss_lib.estimate_steps(mjd, y, [t])
        emp = gnss_lib.empirical_sigma(mjd, y, [t])
        assert lo < emp/sig[0] < hi
    # Too short to estimate
    assert np.isnan(gnss_lib.empirical_sigma(mjd[:100], colored[:100], []))


def test_correct_steps_empirical_sigma():
    """In colored noise, listed steps without a real offset are removed with
    the formal sigma but not with the empirical sigma; a real one is."""
    rng = np.random.default_rng(5)
    mjd = np.arange(3000) + gnss_lib.date2mjd(20150101)
    tyr = (mjd - mjd[0])/365.25
    amp = np.repeat(rng.normal(0, 3, 10), 366)[:mjd.size]
    y = (2.0*rng.normal(size=mjd.size)
         + np.cumsum(0.3*rng.normal(size=mjd.size))
         + amp*np.sin(2*np.pi*tyr))
    t_real = mjd[1500]
    y = y + 25.0*(mjd >= t_real)
    t_fakes = list(mjd[[400, 800, 1100, 1900, 2300, 2600]])
    ts = {'mjd': mjd, 'e': y, 'n': y, 'u': y}
    steps = [(t, 1, 'Antenna') for t in [t_real] + t_fakes]
    n_fake = {}
    for emp in [False, True]:
        _, recs = gnss_lib.correct_steps(ts, steps, emp=emp)
        recs = [r for r in recs if r['comp'] == 'u']
        assert [r['applied'] for r in recs if r['mjd'] == t_real] == [True]
        n_fake[emp] = sum(r['applied'] for r in recs if r['mjd'] in t_fakes)
        for r in recs:
            assert r['sigma'] == pytest.approx(np.fmax(r['sigma_formal'],
                                                       r['sigma_emp']))
    assert n_fake[True] == 0 and n_fake[False] > 0


def test_remove_outliers_keeps_step():
    mjd, y = synth_series()
    y = y + 3800.0*(mjd >= mjd[600])
    y[[100, 101, 900]] += 3800.0
    ts = {'mjd': mjd, 'e': y.copy(), 'n': np.zeros_like(y),
          'u': np.zeros_like(y), 'lat': 0., 'lon': 0.}
    tsc, n_out = gnss_lib.remove_outliers(ts)
    assert n_out == 3
    assert mjd[600] in tsc['mjd'] and mjd[599] in tsc['mjd']
    assert mjd[100] not in tsc['mjd'] and mjd[900] not in tsc['mjd']


@pytest.mark.parametrize('n_after', [3, 5, 8, 12])
@pytest.mark.parametrize('at_end', [True, False])
def test_find_outliers_keeps_step_at_ends(n_after, at_end):
    """A step in the last (or first) days is kept, but not single days."""
    _, y = synth_series(amp=0., noise=2.0)
    y[-n_after:] += 200.0
    y[[0, 3, 700]] += 200.0
    y = y if at_end else y[::-1]
    i_out = [0, 3, 700] if at_end else [len(y)-701, len(y)-4, len(y)-1]
    assert np.where(gnss_lib.find_outliers(y))[0].tolist() == i_out


def test_wrap_lon():
    assert gnss_lib.wrap_lon(-179.5, 179.75) == 180.5
    assert gnss_lib.wrap_lon(179.5, -180.25) == -180.5
    assert gnss_lib.wrap_lon(135.731, 139.0) == 135.731


def test_detect_jumps_date_and_exclude():
    mjd, y = synth_series(amp=0.)
    y = y + 20.0*(mjd >= mjd[500]) + 3800.0*(mjd >= mjd[1000])
    jumps = gnss_lib.detect_jumps(mjd, y)
    assert [m for m, _ in jumps] == [mjd[500], mjd[1000]]
    assert jumps[0][1] == pytest.approx(20.0, abs=1.5)
    # Known step excluded; small noise only gives nothing
    jumps = gnss_lib.detect_jumps(mjd, y, exclude=[mjd[1000]])
    assert [m for m, _ in jumps] == [mjd[500]]
    assert gnss_lib.detect_jumps(*synth_series(amp=0.)) == []


def test_enu2los_sign():
    # Uplift is toward the satellite (positive), as LiCSBAS cum
    assert gnss_lib.enu2los(0., 0., 10., -0.6, -0.1, 0.79) == \
        pytest.approx(7.9)
    # Eastward motion is away from a satellite looking east (E < 0)
    assert gnss_lib.enu2los(10., 0., 0., -0.6, -0.1, 0.79) < 0


def test_resample():
    mjd = np.array([10, 11, 12, 13, 30])
    y = np.array([1., 2., 100., 3., 5.])
    out, sig = gnss_lib.resample(mjd, y, [11, 20, 30], half=2)
    np.testing.assert_allclose(out, [2.5, np.nan, 5.])
    # robust std of [1, 2, 100, 3]: MAD = median(|.-2.5|) = 1
    np.testing.assert_allclose(sig, [1.4826, np.nan, np.nan])
    out, _ = gnss_lib.resample(mjd, y, [12], half=1)
    np.testing.assert_allclose(out, [3.])


def test_median_ts():
    cube = np.zeros((2, 3, 3))
    cube[1] = np.arange(9).reshape(3, 3)
    valid = np.ones((3, 3), dtype=bool)
    valid[0, 0] = False
    ts, sig, n_pix = gnss_lib.median_ts(cube, valid)
    assert n_pix == 8
    np.testing.assert_allclose(ts, [0., 4.5])
    np.testing.assert_allclose(sig, [0., 1.4826*2])
    ts, sig, n_pix = gnss_lib.median_ts(cube, np.zeros((3, 3), dtype=bool))
    assert n_pix == 0 and np.all(np.isnan(ts)) and np.all(np.isnan(sig))


def test_dist_km():
    assert gnss_lib.dist_km(135., 34., 135., 35.) == \
        pytest.approx(111.3, abs=0.1)
    assert gnss_lib.dist_km(135., 34., 135., 34.) == 0.0


def test_pixels_within():
    lat1, dlat, lon1, dlon = 35.0, -0.001, 139.0, 0.001
    ys, xs = gnss_lib.pixels_within(139.010, 34.990, 150., lat1, dlat, lon1,
                                    dlon, 50, 50)
    assert (10, 10) in set(zip(ys.tolist(), xs.tolist()))
    # 0.001 deg = ~111 m in lat, ~91 m in lon at 35N: 4 neighbors are in
    # 150 m, diagonals (~144 m) too, but not 2 pixels away
    assert len(ys) == 9
    # Radius smaller than a pixel: the nearest pixel only
    ys, xs = gnss_lib.pixels_within(139.010, 34.990, 1., lat1, dlat, lon1,
                                    dlon, 50, 50)
    assert list(zip(ys, xs)) == [(10, 10)]
    ys, xs = gnss_lib.pixels_within(138.9, 34.990, 150., lat1, dlat, lon1,
                                    dlon, 50, 50)
    assert ys.size == 0


def test_compare():
    dyear = 2018 + np.arange(50)/10
    insar = -5.0*(dyear - 2018) + np.sin(2*np.pi*dyear)
    gnss_al, s = gnss_lib.compare(dyear, insar, insar - 7.0)
    np.testing.assert_allclose(gnss_al, insar, atol=1e-9)
    assert s['dvel'] == pytest.approx(0.0, abs=1e-9)
    assert s['rms'] == pytest.approx(0.0, abs=1e-9)
    assert s['offset'] == pytest.approx(7.0)
    assert s['trend'] == 0.0
    # Different reference: aligned by the trend too, raw velocities kept
    gnss_al, s = gnss_lib.compare(dyear, insar, insar + 20.0*(dyear-2018),
                                  detrend=True)
    np.testing.assert_allclose(gnss_al, insar, atol=1e-9)
    assert s['dvel'] == pytest.approx(-20.0)
    assert s['trend'] == pytest.approx(-20.0)
    # Too short
    _, s = gnss_lib.compare(dyear[:5], insar[:5], insar[:5], min_span=1.0)
    assert np.isnan(s['vel_insar'])


@pytest.mark.smoke
def test_gnss_ngl_script(tmp_path, run_script):
    """End-to-end with a synthetic cum.h5 and NGL files placed in dl_dir."""
    rng = np.random.default_rng(1)
    length, width = 60, 60
    lat1, dlat, lon1, dlon = 35.0, -0.001, 139.0, 0.001
    E, N, U = -0.6, -0.1, 0.79
    imdates = [(dt.date(2018, 1, 5) + dt.timedelta(days=36*i))
               .strftime('%Y%m%d') for i in range(45)]
    mjd_im = np.array([gnss_lib.date2mjd(d) for d in imdates])
    tyr_im = (mjd_im - mjd_im[0])/365.25
    yy, xx = np.mgrid[:length, :width]
    vup = -20.0*np.exp(-((xx-40)**2 + (yy-40)**2)/(2*8.**2))  # mm/yr
    # Common offset per epoch (reference effect), cancelled by the ref station
    common = rng.normal(0, 5, len(imdates))
    cum = (vup[None]*U*tyr_im[:, None, None] + common[:, None, None]
           + rng.normal(0, 0.5, (len(imdates), length, width)))
    cum -= cum[0]
    with h5py.File(tmp_path / 'cum.h5', 'w') as f:
        f.create_dataset('cum', data=cum.astype(np.float32))
        f.create_dataset('vel', data=(vup*U).astype(np.float32))
        f.create_dataset('mask', data=np.ones((length, width), np.float32))
        f.create_dataset('imdates', data=np.array(imdates, dtype=np.int32))
        f.create_dataset('refarea', data='0:1/0:1')
        for key, val in [('corner_lat', lat1), ('corner_lon', lon1),
                         ('post_lat', dlat), ('post_lon', dlon)]:
            f.create_dataset(key, data=val)
        for key, val in [('E.geo', E), ('N.geo', N), ('U.geo', U)]:
            f.create_dataset(key, data=np.full((length, width), val,
                                               np.float32))

    # GNSS: REF near the ref area (stable), STA1 at the center of
    # subsidence with a step at maintenance in the GSI offset file (GEONET
    # 950001 = orig 0001 in NGL), STA2 halfway, FAR1 outside
    dl = tmp_path / 'dl'
    dl.mkdir()
    sta_xy = {'REF0': (2, 2), 'STA1': (40, 40), 'STA2': (25, 30)}
    mjd = np.arange(gnss_lib.date2mjd(20170101), gnss_lib.date2mjd(20230101))
    tyr = (mjd - mjd_im[0])/365.25
    t_step = gnss_lib.date2mjd(20200301)
    for sta, (x, y) in sta_xy.items():
        lat, lon = lat1 + y*dlat, lon1 + x*dlon
        u = vup[y, x]*tyr + rng.normal(0, 3, len(mjd))
        if sta == 'STA1':
            u = u + 15.0*(mjd >= t_step)
        e = 30.0*tyr + rng.normal(0, 1, len(mjd))  # plate motion (common)
        n = -10.0*tyr + rng.normal(0, 1, len(mjd))
        write_tenv3(dl / f'{sta}.tenv3', sta, mjd, e, n, u, lat,
                    lon - 360)
    write_tenv3(dl / 'FAR1.tenv3', 'FAR1', mjd, 0*tyr, 0*tyr, 0*tyr, 34.0,
                139.0)
    write_holdings(dl / 'DataHoldings.txt',
                   [(s, lat1 + y*dlat, lon1 + x*dlon - 360, '2017-01-01',
                     '2022-12-31', '0001' if s == 'STA1' else None)
                    for s, (x, y) in sta_xy.items()]
                   + [('FAR1', 34.0, 139.0, '2017-01-01', '2022-12-31', None)])
    (dl / 'steps.txt').write_text(
        'STA2  19JUN01  2   500.0   300.000  7.0 us0000test\n')
    # In dl_dir, so that it is not downloaded (offline)
    write_gsi(dl / 'corrf5_1o.dat', [('950001', '0001/01/01', 'Z'),
                                     ('950001', '2020/03/01', 'A1'),
                                     ('950001', '2019/06/01', 'N')])

    out = tmp_path / 'out'
    run_script('LiCSBAS_gnss_ngl.py', '-i', 'cum.h5', '-o', out,
               '--dl_dir', dl, cwd=tmp_path)

    rows = {}
    for line in (out / 'stations.txt').read_text().splitlines():
        if not line.startswith('#'):
            c = line.split()
            rows[c[0]] = c
    assert set(rows) == {'REF0', 'STA1', 'STA2'}  # FAR1 not selected
    # sta orig lon lat hgt above_dem x y n_pix losE losN losU n_outlier
    # status dist_ref n_epoch vel_insar vel_gnss dvel rms corr offset trend
    assert rows['REF0'][13] == 'ref'
    for sta in ['STA1', 'STA2']:
        assert rows[sta][13] == 'ok'
        vel_insar, vel_gnss = float(rows[sta][16]), float(rows[sta][17])
        assert vel_insar == pytest.approx(vup[sta_xy[sta][::-1]]*U, abs=0.5)
        assert vel_gnss == pytest.approx(vel_insar, abs=0.5)
    # sta date comp types offset sigma applied info
    recs = [line.split()
            for line in (out / 'offsets.txt').read_text().splitlines()
            if not line.startswith('#')]
    sta1_u = [r for r in recs if r[0] == 'STA1' and r[2] == 'u']
    assert len(sta1_u) == 1  # N (earthquake) of GSI not used
    # sigma = max(formal, empirical)
    assert float(sta1_u[0][5]) == pytest.approx(
        max(float(sta1_u[0][6]), float(sta1_u[0][7])), abs=0.01)
    assert sta1_u[0][1] == '20200301' and sta1_u[0][8] == '1'
    assert sta1_u[0][9] == 'GSI_950001_A1'
    assert float(sta1_u[0][4]) == pytest.approx(15.0, abs=1.5)
    assert not any(r[0] == 'STA2' and r[8] == '1' for r in recs)
    for name in ['ts_STA1.png', 'ts_STA1.txt', 'ts_STA2.png', 'map.png',
                 'jumps.txt']:
        assert (out / name).exists()
    for name in ['enu_STA1.png', 'enu_REF0.png']:
        assert (out / name).exists()

    # InSAR ref area given around STA1: STA1 is the nearest and the ref
    out3 = tmp_path / 'out3'
    run_script('LiCSBAS_gnss_ngl.py', '-i', 'cum.h5', '-o', out3,
               '--dl_dir', dl, '--ref_geo', '139.038/139.042/34.958/34.962',
               cwd=tmp_path)
    text = (out3 / 'stations.txt').read_text()
    assert '# reference station: STA1 (InSAR and GNSS' in text
    assert '# InSAR ref area: 38:43/38:43 (given)' in text

    # Only STA1 in the area: a station outside it (FAR2, ~33 km from the
    # ref area) is found and used as the GNSS-only reference, and InSAR is
    # relative to its ref area
    dl2 = tmp_path / 'dl2'
    dl2.mkdir()
    (dl2 / 'STA1.tenv3').write_text((dl / 'STA1.tenv3').read_text())
    for name in ['steps.txt', 'corrf5_1o.dat']:
        (dl2 / name).write_bytes((dl / name).read_bytes())
    e = 30.0*tyr + rng.normal(0, 1, len(mjd))
    n = -10.0*tyr + rng.normal(0, 1, len(mjd))
    u = rng.normal(0, 3, len(mjd))
    write_tenv3(dl2 / 'FAR2.tenv3', 'FAR2', mjd, e, n, u, 35.3, 139.0)
    x, y = sta_xy['STA1']
    write_holdings(dl2 / 'DataHoldings.txt',
                   [('STA1', lat1 + y*dlat, lon1 + x*dlon, '2017-01-01',
                     '2022-12-31', '0001'),
                    ('FAR2', 35.3, 139.0, '2017-01-01', '2022-12-31', None)])
    out2 = tmp_path / 'out2'
    run_script('LiCSBAS_gnss_ngl.py', '-i', 'cum.h5', '-o', out2,
               '--dl_dir', dl2, cwd=tmp_path)
    text = (out2 / 'stations.txt').read_text()
    assert '# reference station: FAR2 (GNSS only' in text
    rows = {line.split()[0]: line.split() for line in text.splitlines()
            if not line.startswith('#')}
    assert rows['FAR2'][13] == 'ref'
    # No height above DEM outside the area, nor without hgt in the cum file
    assert rows['FAR2'][5] == 'nan' and rows['STA1'][5] == 'nan'
    assert rows['STA1'][13] == 'ok'
    assert float(rows['STA1'][14]) == pytest.approx(
        gnss_lib.dist_km(lon1 + x*dlon, lat1 + y*dlat, 139.0, 35.3), abs=0.2)
    vel_insar, vel_gnss = float(rows['STA1'][16]), float(rows['STA1'][17])
    assert vel_insar == pytest.approx(vup[y, x]*U, abs=0.5)
    assert vel_gnss == pytest.approx(vel_insar, abs=0.5)
    assert (out2 / 'ts_STA1.png').exists() and (out2 / 'enu_FAR2.png').exists()


@pytest.fixture(scope='module')
def script(repo_root):
    """LiCSBAS_gnss_ngl.py as a module, to run it in the process."""
    spec = importlib.util.spec_from_file_location(
        'LiCSBAS_gnss_ngl', repo_root / 'bin' / 'LiCSBAS_gnss_ngl.py')
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def build_dateline(path, n_im):
    """
    cum.h5 across the 180 deg meridian with n_im epochs every 36 days, and
    NGL files in path/dl. The ref area (pixel 0, 0) is masked and has no
    data at the epochs 5 and 6. InSAR has a common offset in each epoch.
    The DEM is 90 m (stations are at 100 m), and nan at EAST.
    """
    rng = np.random.default_rng(2)
    length, width = 40, 60
    lat1, dlat, lon1, dlon = -17.0, -0.001, 179.97, 0.001
    mjd_im = gnss_lib.date2mjd(20180105) + 36*np.arange(n_im)
    tyr = (mjd_im - mjd_im[0])/365.25
    vel = np.zeros((length, width), np.float32)
    vel[20:, :] = -10.0
    common = rng.normal(0, 10, n_im)
    common[0] = 0
    cum = (vel*tyr[:, None, None] + common[:, None, None]
           + rng.normal(0, 0.5, (n_im, length, width))).astype(np.float32)
    cum[[5, 6], 0, 0] = np.nan
    mask = np.ones((length, width), np.float32)
    mask[0, 0] = 0
    hgt = np.full((length, width), 90, np.float32)
    hgt[30, 50] = np.nan
    with h5py.File(path / 'cum.h5', 'w') as f:
        for key, val in [
                ('cum', cum), ('vel', vel), ('mask', mask), ('hgt', hgt),
                ('imdates', np.array([int(f'{gnss_lib.mjd2date(m):%Y%m%d}')
                                      for m in mjd_im], dtype=np.int32)),
                ('refarea', '0:1/0:1'), ('corner_lat', lat1),
                ('corner_lon', lon1), ('post_lat', dlat), ('post_lon', dlon),
                ('E.geo', np.zeros_like(vel)), ('N.geo', np.zeros_like(vel)),
                ('U.geo', np.ones_like(vel))]:
            f.create_dataset(key, data=val)
    dl = path / 'dl'
    dl.mkdir()
    mjd = np.arange(mjd_im[0]-200, mjd_im[-1]+200)
    rows = []
    # WEST at 179.98, EAST at 180.02 = -179.98
    for sta, x, y in [('WEST', 10, 10), ('EAST', 50, 30)]:
        lat, lon = lat1 + y*dlat, lon1 + x*dlon
        lon = lon if lon <= 180 else lon - 360
        u = vel[y, x]*(mjd - mjd[0])/365.25 + rng.normal(0, 2, len(mjd))
        write_tenv3(dl / f'{sta}.tenv3', sta, mjd, 0*u, 0*u, u, lat, lon)
        rows.append((sta, lat, lon, gnss_lib.mjd2date(mjd[0]),
                     gnss_lib.mjd2date(mjd[-1]), None))
    write_holdings(dl / 'DataHoldings.txt', rows)
    (dl / 'steps.txt').write_text('')


def test_script_dateline_masked_ref_and_failed_update(tmp_path, monkeypatch,
                                                      capsys, script):
    """Area across the 180 deg meridian, relative to a masked ref area
    without data at 2 epochs, with --update while the server is down."""
    n_im = 30
    build_dateline(tmp_path, n_im)
    monkeypatch.setattr(script.tools_lib, 'download_data',
                        lambda url, file: False)
    vel_map = []
    plot_map = script.plot_map

    def plot_map_spy(pngfile, vel, *args):
        vel_map.append(vel)
        plot_map(pngfile, vel, *args)

    monkeypatch.setattr(script, 'plot_map', plot_map_spy)
    out = tmp_path / 'out'
    script.main(['-i', str(tmp_path / 'cum.h5'), '-o', str(out), '--dl_dir',
                 str(tmp_path / 'dl'), '--ref_sta', 'none', '--update'])
    assert 'No data in the ref area at 2 epochs' in capsys.readouterr().out
    rows = {line.split()[0]: line.split() for line in
            (out / 'stations.txt').read_text().splitlines()
            if not line.startswith('#')}
    assert set(rows) == {'WEST', 'EAST'}
    assert float(rows['EAST'][2]) == pytest.approx(180.02)
    assert rows['WEST'][4:6] == ['100.0', '10.0']
    assert rows['EAST'][4:6] == ['100.0', 'nan']
    for sta, vel in [('WEST', 0.0), ('EAST', -10.0)]:
        assert rows[sta][13] == 'ok'
        assert int(rows[sta][15]) == n_im - 2
        assert float(rows[sta][16]) == pytest.approx(vel, abs=0.5)
        assert float(rows[sta][19]) < 2.0  # rms; common offset is 10 mm
        insar = np.genfromtxt(out / f'ts_{sta}.txt')[:, 2]
        assert np.where(np.isnan(insar))[0].tolist() == [5, 6]
    # Only the masked pixel is blank; relative to the ref area (vel 0)
    assert np.isnan(vel_map[0]).sum() == 1
    assert np.nanmin(vel_map[0]) == -10 and np.nanmax(vel_map[0]) == 0

    # With an InSAR ref station the ref area cancels out: all epochs used
    script.main(['-i', str(tmp_path / 'cum.h5'), '-o', str(out), '--dl_dir',
                 str(tmp_path / 'dl'), '--ref_sta', 'WEST'])
    rows = {line.split()[0]: line.split() for line in
            (out / 'stations.txt').read_text().splitlines()
            if not line.startswith('#')}
    assert int(rows['EAST'][15]) == n_im
    line = (out / 'ts_EAST.txt').read_text().splitlines()[0]
    assert line.endswith('; height 100 m (ref 100 m)')
    assert float(rows['EAST'][16]) == pytest.approx(-10.0, abs=0.5)


def test_script_exclude_sta(tmp_path, capsys, script):
    build_dateline(tmp_path, 30)
    argv = ['-i', str(tmp_path / 'cum.h5'), '-o', str(tmp_path / 'out'),
            '--dl_dir', str(tmp_path / 'dl'), '--exclude_sta', 'WEST,XXXX']
    script.main(argv)
    out = capsys.readouterr().out
    assert '1 NGL stations in the area: EAST' in out
    assert '--exclude_sta station XXXX is not in NGL' in out
    # Nor used as the reference, which is searched as only EAST is left
    assert 'No reference station found' in out
    text = (tmp_path / 'out' / 'stations.txt').read_text()
    assert '# excluded by --exclude_sta: WEST XXXX' in text
    assert [line.split()[0] for line in text.splitlines()
            if not line.startswith('#')] == ['EAST']
    text = (tmp_path / 'out' / 'ts_EAST.txt').read_text()
    assert text.splitlines()[0].endswith('; height 100 m')
    with pytest.raises(ValueError, match='WEST is in --exclude_sta'):
        script.main(argv + ['--ref_sta', 'WEST'])


def test_script_tells_short_period(tmp_path, capsys, script):
    build_dateline(tmp_path, 18)  # 1.7 years
    script.main(['-i', str(tmp_path / 'cum.h5'), '-o', str(tmp_path / 'out'),
                 '--dl_dir', str(tmp_path / 'dl')])
    text = capsys.readouterr().out
    assert '2 stations are not compared (status short)' in text
    assert 'span less than 2 years: EAST WEST' in text


def test_parse_args_negative_lon(script):
    area = '-77.1/-77.0/38.0/38.1'
    for argv in [['--ref_geo', area], [f'--ref_geo={area}'],
                 ['--nomask', '--ref_geo', area, '--radius', '50']]:
        assert script.parse_args(argv).ref_geo == area
    with pytest.raises(SystemExit):
        script.parse_args(['--ref_geo', '--nomask'])
