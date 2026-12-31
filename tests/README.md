# LiCSBAS2 tests

pytest-based test suite. No network access and no real data are needed;
everything runs on small synthetic datasets (see `synth.py`) in under two
minutes.

## Running

```bash
conda install -c conda-forge pytest   # once, into the LiCSBAS conda env
python -m pytest                      # whole suite (~100 s)
python -m pytest -m "not smoke"       # fast unit tests only (~5 s)
```

`LiCSBAS_lib` is put on the import path by `pytest.ini`/`conftest.py`,
so sourcing `bashrc_LiCSBAS.sh` is not required.

CI builds `LiCSBAS.yml` (the same environment users get) plus pytest, on
every python version in the matrix in `.github/workflows/ci.yml`. Because
`LiCSBAS.yml` sets only lower bounds, CI installs current releases and so
also acts as an early warning when a new upstream release breaks LiCSBAS.

## Layout

- `test_tools_lib.py`, `test_inv_lib.py`, `test_loop_lib.py`,
  `test_io_lib.py`, `test_plot_lib.py` — unit tests of `LiCSBAS_lib`.
- `test_step13_gap.py` — unit test of the gap and loop counting of step 13
  against a naive pixel-by-pixel count.
- `test_bin_smoke.py` (marker `smoke`) — runs steps 11–16 and
  `LiCSBAS_cum2vel.py` as subprocesses on a synthetic 10x10-pixel,
  5-epoch dataset with a known velocity field, and checks the inverted
  velocity against the truth. Step 14 runs without `--vstd` (the
  default), so steps 15–16 run without vstd. Step 16 also runs on copies
  with `--n_lsq_t 3` on the data plus a nonlinear signal, whose HP in time
  must match `np.polyfit`, and with `-y auto` (gaussian filter in time).
- `test_bin_defect.py` (marker `smoke`) — runs steps 11–16 on a dataset
  with defects (nodata, low coverage/coherence ifgs, an isolated epoch, a
  2pi unwrapping error) and checks that exactly the bad ifgs are rejected,
  nodata stays nan and the velocity still matches the truth. Step 14
  runs with `--vstd`.
- `test_bin_keep_ifg.py` (marker `smoke`) — runs step 12 with
  `--keep_ifg_list` on a dataset whose one unclosed loop also takes a
  good ifg and the first epoch with it, and checks that the kept ifgs
  stay (also through the check with the ref point) and step 13 keeps
  the epoch.
- `test_bin_prep.py` (marker `smoke`) — runs steps 02 (GeoTIFF ->
  GEOCml, with and without multilooking), 03 (GACOS), 04 (mask) and 05
  (clip) and checks their outputs value by value.
- `synth.py` — builders of the synthetic datasets: GEOCml (clean and
  defective), GEOC GeoTIFFs for step 02, GACOS sltd for step 03,
  GEOCml for steps 04/05, and GEOCml for `--keep_ifg_list` of step 12.

## Known bugs pinned with xfail

Latent bugs found while writing tests are pinned with
`xfail(strict=True)` markers: such a test is expected to fail until the
bug is fixed in a separate PR; when a fix lands, the test starts
XPASS-ing and must be updated to assert the correct behavior. There are
currently no open xfail tests.
