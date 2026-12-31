#!/usr/bin/env python3
"""
This script applies spatio-temporal filter (HP in time and LP in space) to the time series of displacement. LP in time is a linear least squares fit to a fixed number of epochs around each epoch, which works similarly regardless of the time intervals, or a gaussian kernel (same as StaMPS) if -y option is used. LP in space uses a gaussian kernel. Deramping (1D, bilinear, or 2D polynomial) can also be applied if -r option is used. Topography-correlated components (linear with elevation) can also be subtracted with --hgt_linear option simultaneously with deramping before spatio-temporal filtering. The impact of filtering (deramp and linear elevation as well) can be visually checked by showing 16filt*/*png. A stable reference point is determined after the filtering as well as Step 13, and the filtered time series and velocity are referenced to it (i.e., 0 there).

===============
Input & output files
===============
Inputs in TS_GEOCml*/ :
 - cum.h5
 - results
   - mask
   - hgt (if --hgt_linear option is used)
 - info/13parameters.txt

Outputs in TS_GEOCml*/ :
 - cum_filt.h5
 - 16filt_cum/
   - yyyymmdd_filt.png
  [- yyyymmdd_deramp.png]     (if -r option is used)
  [- yyyymmdd_hgt_linear.png] (if --hgt_linear option is used)
  [- yyyymmdd_hgt_corr.png]   (if --hgt_linear option is used)
 - 16filt_increment/
   - yyyymmdd_yyyymmdd_filt.png
  [- yyyymmdd_yyyymmdd_deramp.png]     (if -r option is used)
  [- yyyymmdd_yyyymmdd_hgt_linear.png] (if --hgt_linear option is used)
  [- yyyymmdd_yyyymmdd_hgt_corr.png]   (if --hgt_linear option is used)
 - results/
   - vel.filt[.mskd][.png]   : Filtered velocity
   - vintercept.filt.mskd[.png]
 - info/
   - 16parameters.txt        : List of used parameters
   - 16ref.txt[.kml]         : Auto-determined stable ref point
   - 16rms_cum_wrt_med[.png] : RMS of cum wrt median used for ref selection

=====
Usage
=====
LiCSBAS16_filt_ts.py -t tsadir [-s filtwidth_km]
 [--n_lsq_t int | -y filtwidth_yr] [-r deg]
 [--hgt_linear] [--hgt_min int] [--hgt_max int] [--nomask] [--n_para int]
 [--range x1:x2/y1:y2 | --range_geo lon1/lon2/lat1/lat2]
 [--ex_range x1:x2/y1:y2 | --ex_range_geo lon1/lon2/lat1/lat2]

 -t  Path to the TS_GEOCml* dir.
 -s  Width of spatial filter in km (Default: 2 km)
 --n_lsq_t    Number of epochs for LP in time (>=3, Default: 9)
              LP in time is the value at each epoch of a linear fit (least
              squares) to the epochs around it. Unlike -y, the filter works
              similarly regardless of the time intervals, e.g., an epoch
              isolated by long gaps is also filtered. Near both ends, the
              epochs are shifted inward (i.e., the fit is extrapolated).
              An odd number is recommended; an even number uses one more
              epoch before than after.
 -y  Use gaussian filter in time with this width in yr instead of the linear
     fit. 'auto' for avg_interval*3 (default until ver1.6.4), 0 for no
     temporal filter.
 -r  Degree of deramp [1, bl, 2] (Default: no deramp)
     1: 1d ramp, bl: bilinear, 2: 2d polynomial
 --demerr     Estimate and remove DEM error phase
 --hgt_linear Subtract topography-correlated component using a linear method
              (Default: Not apply)
 --hgt_min    Minumum hgt to take into account in hgt-linear (Default: 200m)
 --hgt_max    Maximum hgt to take into account in hgt-linear (Default: 10000m, no effect)
 --nomask     Apply filter to unmasked data (Default: apply to masked)
 --n_para     Number of parallel processing (Default: # of usable CPU-1)
 --range      Range used in deramp and hgt_linear. Index starts from 0.
              0 for x2/y2 means all. (i.e., 0:0/0:0 means whole area).
 --range_geo  Range used in deramp and hgt_linear in geographical coordinates
              (deg).
 --ex_range   Range EXCLUDED in deramp and hgt_linear. Index starts from 0.
              0 for x2/y2 means all. (i.e., 0:0/0:0 means whole area).
 --ex_range_geo  Range EXCLUDED in deramp and hgt_linear in geographical
                 coordinates (deg).

Note: Spatial filter consume large memory. If the processing is stacked, try
 - --n_para 1
 - Indicate small filtwidth_km for -s option
 - Reduce data size in step02 or step05

"""

#%% Import
import os

os.environ['QT_QPA_PLATFORM']='offscreen'

from astropy.convolution import Gaussian2DKernel, convolve_fft
import datetime as dt
import getopt
import shutil
import sys
import time
import warnings

import h5py as h5
import numpy as np

import LiCSBAS_io_lib as io_lib
import LiCSBAS_tools_lib as tools_lib
import LiCSBAS_inv_lib as inv_lib
import LiCSBAS_plot_lib as plot_lib
import SCM


class Usage(Exception):
    """Usage context manager"""
    def __init__(self, msg):
        self.msg = msg


#%% Main
def main(argv=None):

    #%% Check argv
    if argv == None:
        argv = sys.argv

    start = time.time()
    ver="1.7.1"; date=20261030; author="Y. Morishita"
    print("\n{} ver{} {} {}".format(os.path.basename(argv[0]), ver, date, author), flush=True)
    print("{} {}".format(os.path.basename(argv[0]), ' '.join(argv[1:])), flush=True)

    ## for parallel processing
    global cum, mask, deg_ramp, hgt_linearflag, hgt, hgt_min, hgt_max,\
    filtcumdir, filtincdir, imdates, cycle, coef_r2m, models, \
    filtwidth_yr, filtwidth_km, dt_cum, x_stddev, y_stddev, mask2, cmap_wrap, \
    lsq_tflag, n_lsq_t
    global cum_org, cum_filt


    #%% Set default
    tsadir = []
    filtwidth_km = 2
    filtwidth_yr = [] ## Not given: linear fit in time
    n_lsq_t = []
    deg_ramp = []
    demerrflag = False
    hgt_linearflag = False
    hgt_min = 200 ## meter
    hgt_max = 10000 ## meter
    maskflag = True

    n_para = max(tools_lib.get_n_cpu_avail()-1, 1)

    range_str = []
    range_geo_str = []
    ex_range_str = []
    ex_range_geo_str = []

    cumname = 'cum.h5'

    cmap_vel = SCM.roma.reversed()
    cmap_noise_r = 'viridis_r'
    cmap_wrap = tools_lib.get_cmap('cm_insar')
    compress = 'gzip'


    #%% Read options
    try:
        try:
            opts, args = getopt.getopt(argv[1:], "ht:s:y:r:",
                           ["help", "n_lsq_t=", "demerr",
                            "hgt_linear", "hgt_min=", "hgt_max=",
                            "nomask", "n_para=", "range=", "range_geo=",
                            "ex_range=", "ex_range_geo="])
        except getopt.error as msg:
            raise Usage(msg)
        for o, a in opts:
            if o == '-h' or o == '--help':
                print(__doc__)
                return 0
            elif o == '-t':
                tsadir = a
            elif o == '-s':
                filtwidth_km = float(a)
            elif o == '-y':
                filtwidth_yr = a if a == 'auto' else float(a)
            elif o == '--n_lsq_t':
                n_lsq_t = int(a)
            elif o == '-r':
                deg_ramp = a
            elif o == '--demerr':
                demerrflag = True
            elif o == '--hgt_linear':
                hgt_linearflag = True
            elif o == '--hgt_min':
                hgt_min = int(a)
            elif o == '--hgt_max':
                hgt_max = int(a)
            elif o == '--nomask':
                maskflag = False
            elif o == '--n_para':
                n_para = int(a)
            elif o == '--range':
                range_str = a
            elif o == '--range_geo':
                range_geo_str = a
            elif o == '--ex_range':
                ex_range_str = a
            elif o == '--ex_range_geo':
                ex_range_geo_str = a

        if not tsadir:
            raise Usage('No tsa directory given, -t is not optional!')
        elif not os.path.isdir(tsadir):
            raise Usage('No {} dir exists!'.format(tsadir))
        elif not os.path.exists(os.path.join(tsadir, cumname)):
            raise Usage('No {} exists in {}!'.format(cumname, tsadir))
        if range_str and range_geo_str:
            raise Usage('Both --range and --range_geo given, use either one not both!')
        if ex_range_str and ex_range_geo_str:
            raise Usage('Both --ex_range and --ex_range_geo given, use either one not both!')
        if filtwidth_yr != [] and n_lsq_t != []:
            raise Usage('Both -y and --n_lsq_t given, use either one not both!')
        if n_lsq_t != [] and n_lsq_t < 3:
            raise Usage('--n_lsq_t must be 3 or larger!')

    except Usage as err:
        print("\nERROR:", file=sys.stderr, end='')
        print("  "+str(err.msg), file=sys.stderr)
        print("\nFor help, use -h or --help.\n", file=sys.stderr)
        return 2


    #%% Directory and file setting
    tsadir = os.path.abspath(tsadir)
    cumfile = os.path.join(tsadir, cumname)
    resultsdir = os.path.join(tsadir, 'results')
    infodir = os.path.join(tsadir, 'info')
    inparmfile = os.path.join(infodir,  '13parameters.txt')
    if not os.path.exists(inparmfile):  ## for old LiCSBAS13 <v1.2
        inparmfile = os.path.join(infodir, 'parameters.txt')
    outparmfile = os.path.join(infodir,  '16parameters.txt')

    pixsp_r = float(io_lib.get_param_par(inparmfile, 'pixel_spacing_r'))
    pixsp_a = float(io_lib.get_param_par(inparmfile, 'pixel_spacing_a'))
    x_stddev = filtwidth_km*1000/pixsp_r
    y_stddev = filtwidth_km*1000/pixsp_a

    wavelength = float(io_lib.get_param_par(inparmfile, 'wavelength')) #meter
    coef_r2m = -wavelength/4/np.pi*1000 #rad -> mm, positive is -LOS

    if wavelength > 0.2: ## L-band
        cycle = 1.5 # 2pi/cycle for comparison png
    elif wavelength <= 0.2: ## C-band
        cycle = 3 # 3*2pi/cycle for comparison png

    filtincdir = os.path.join(tsadir, '16filt_increment')
    if os.path.exists(filtincdir): shutil.rmtree(filtincdir)
    os.mkdir(filtincdir)
    filtcumdir = os.path.join(tsadir, '16filt_cum')
    if os.path.exists(filtcumdir): shutil.rmtree(filtcumdir)
    os.mkdir(filtcumdir)

    cumffile = os.path.join(tsadir, 'cum_filt.h5')

    vconstfile = os.path.join(resultsdir, 'vintercept.filt')
    velfile = os.path.join(resultsdir, 'vel.filt')

    cumh5 = h5.File(cumfile,'r')

    if os.path.exists(cumffile): os.remove(cumffile)
    cumfh5 = h5.File(cumffile,'w')


    #%% Dates
    imdates = cumh5['imdates'][()].astype(str).tolist()
    cum_org = cumh5['cum'][()]
    n_im, length, width = cum_org.shape

    if n_para > n_im:
        n_para = n_im

    ### Calc dt in year
    imdates_dt = ([dt.datetime.strptime(imd, '%Y%m%d').toordinal() for imd in imdates])
    dt_cum = np.float32((np.array(imdates_dt)-imdates_dt[0])/365.25)

    ### Save dates and other info into cumf
    cumfh5.create_dataset('imdates', data=cumh5['imdates'])
    cumfh5.create_dataset('gap', data=cumh5['gap'], compression=compress)
    if 'bperp' in list(cumh5.keys()): ## if dummy, no bperp field
        cumfh5.create_dataset('bperp', data=cumh5['bperp'])
    else:
        print('No bperp field found in {}. Skip.'.format(cumname))

    if 'corner_lat' in list(cumh5.keys()):
        lat1 = float(cumh5['corner_lat'][()])
        lon1 = float(cumh5['corner_lon'][()])
        dlat = float(cumh5['post_lat'][()])
        dlon = float(cumh5['post_lon'][()])
        cumfh5.create_dataset('corner_lat', data=cumh5['corner_lat'])
        cumfh5.create_dataset('corner_lon', data=cumh5['corner_lon'])
        cumfh5.create_dataset('post_lat', data=cumh5['post_lat'])
        cumfh5.create_dataset('post_lon', data=cumh5['post_lon'])
    else: ## not geocoded
        print('No latlon field found in {}. Skip.'.format(cumname))

    ### temporal filter
    lsq_tflag = filtwidth_yr == []
    if lsq_tflag:
        filtwidth_yr = np.nan ## not used
        if n_lsq_t == []:
            n_lsq_t = 9
        if n_lsq_t > n_im:
            print('n_lsq_t ({}) is larger than the number of images. Set '
                  'to {}.'.format(n_lsq_t, n_im))
            n_lsq_t = n_im
    elif filtwidth_yr == 'auto':
        filtwidth_yr = dt_cum[-1]/(n_im-1)*3 ## avg interval*3

    ### Approx memory use per worker (MB). n_para is capped by
    ### tools_lib.run_pool with this value and the memory available at the
    ### time of each parallel processing.
    safety_factor = 1.5 ## for next_fast_len rounding and FFT workspace
    ### The two heavy stages of filter_wrapper do not overlap because the
    ### temporal temporaries are deleted before convolve_fft, so take the
    ### larger of:
    ###  - HP in time: 3 float32 arrays of n_im_t frames alive at once
    ###  - LP in space: astropy pads the frame by the kernel size (8*stddev)
    ###    and keeps ~10 complex128 arrays of that padded size alive at once,
    ###    i.e. memory grows rapidly with filtwidth_km
    if lsq_tflag:
        n_im_t = n_lsq_t
    elif filtwidth_yr:
        n_im_t = int((np.abs(dt_cum-dt_cum[:, None]) <
                      filtwidth_yr*4).sum(axis=1).max())
    else:
        n_im_t = 1
    _mem_hpt_mb = n_im_t*length*width*4*3/2**20
    if filtwidth_km == 0:
        _mem_lps_mb = 0
    else:
        _ksize = Gaussian2DKernel(x_stddev, y_stddev).shape
        _mem_lps_mb = 10*16*(length+_ksize[0])*(width+_ksize[1])/2**20
    mem_per_worker_mb = max(_mem_hpt_mb, _mem_lps_mb)*safety_factor

    ### png wrappers: ~12 frames (3 differences, 3 wrapped results, complex64
    ### temporaries of the wrapping, and matplotlib's float32 copy)
    mem_per_worker_png_mb = 12*length*width*4/2**20*safety_factor

    ### hgt_linear
    if hgt_linearflag:
        hgtfile = os.path.join(resultsdir, 'hgt')
        if not os.path.exists(hgtfile):
            print('\nERROR: No hgt file exist in results dir!', file=sys.stderr)
            print('--hgt_linear option cannot be used.', file=sys.stderr)
            return 2
        hgt = io_lib.read_img(hgtfile, length, width)
        hgt[np.isnan(hgt)] = 0
    else:
        hgt = []

    ### demerr
    if demerrflag:
        # Cumulative displacement starts at the first retained epoch, but
        # the baseline reference scene (e.g. ALOS) may be a different one.
        # Use differences for the fit and correction, keeping the HDF5
        # baselines in their original reference frame.
        bp = np.asarray(cumh5['bperp'][()], dtype=np.float64)
        bperp = (bp - bp[0]).astype(np.float32)
        demerrfile = os.path.join(resultsdir, 'demerr')


    #%% --range[_geo] and --ex_range[_geo]
    if range_str: ## --range
        if not tools_lib.read_range(range_str, width, length):
            print('\nERROR in {}\n'.format(range_str), file=sys.stderr)
            return 1
        else:
            x1, x2, y1, y2 = tools_lib.read_range(range_str, width, length)
            range_str = '{}:{}/{}:{}'.format(x1, x2, y1, y2)
    elif range_geo_str: ## --range_geo
        if not tools_lib.read_range_geo(range_geo_str, width, length, lat1, dlat, lon1, dlon):
            print('\nERROR in {}\n'.format(range_geo_str), file=sys.stderr)
            return 1
        else:
            x1, x2, y1, y2 = tools_lib.read_range_geo(range_geo_str, width, length, lat1, dlat, lon1, dlon)
            range_str = '{}:{}/{}:{}'.format(x1, x2, y1, y2)

    if ex_range_str: ## --ex_range
        if not tools_lib.read_range(ex_range_str, width, length):
            print('\nERROR in {}\n'.format(ex_range_str), file=sys.stderr)
            return 1
        else:
            ex_x1, ex_x2, ex_y1, ex_y2 = tools_lib.read_range(ex_range_str, width, length)
            ex_range_str = '{}:{}/{}:{}'.format(ex_x1, ex_x2, ex_y1, ex_y2)
    elif ex_range_geo_str: ## --ex_range_geo
        if not tools_lib.read_range_geo(ex_range_geo_str, width, length, lat1, dlat, lon1, dlon):
            print('\nERROR in {}\n'.format(ex_range_geo_str), file=sys.stderr)
            return 1
        else:
            ex_x1, ex_x2, ex_y1, ex_y2 = tools_lib.read_range_geo(ex_range_geo_str, width, length, lat1, dlat, lon1, dlon)
            ex_range_str = '{}:{}/{}:{}'.format(ex_x1, ex_x2, ex_y1, ex_y2)

    ### Make range mask
    mask2 = np.ones((length, width), dtype=np.float32)
    if range_str:
        mask2 = mask2*np.nan
        mask2[y1:y2, x1:x2] = 1
    if ex_range_str:
        mask2[ex_y1:ex_y2, ex_x1:ex_x2] = np.nan


    #%% Display settings
    print('')
    print('Size of image (w,l)      : {0}, {1}'.format(width, length))
    print('Number of images         : {}'.format(n_im))
    print('Width of filter in space : {} km ({:.1f}x{:.1f} pixel)'.format(filtwidth_km, x_stddev, y_stddev))
    if lsq_tflag:
        print('Filter in time           : linear fit to {} epochs'.format(n_lsq_t))
    else:
        print('Width of filter in time  : {:.3f} yr ({} days)'.format(filtwidth_yr, int(filtwidth_yr*365.25)))
    print('Deramp flag              : {}'.format(deg_ramp), flush=True)
    print('hgt-linear flag          : {}'.format(hgt_linearflag), flush=True)
    if hgt_linearflag:
        print('Minimum hgt              : {} m'.format(hgt_min), flush=True)
        print('Maximum hgt              : {} m'.format(hgt_max), flush=True)
    if range_str:
        print('Range                    : {}'.format(range_str), flush=True)
    if ex_range_str:
        print('Excluded range           : {}'.format(ex_range_str), flush=True)
    with open(outparmfile, "w") as f:
        print('filtwidth_km:  {}'.format(filtwidth_km), file=f)
        print('filtwidth_xpixels:  {:.1f}'.format(x_stddev), file=f)
        print('filtwidth_ypixels:  {:.1f}'.format(y_stddev), file=f)
        if lsq_tflag:
            print('n_lsq_t:  {}'.format(n_lsq_t), file=f)
        else:
            print('filtwidth_yr:  {:.3f}'.format(filtwidth_yr), file=f)
            print('filtwidth_day:  {}'.format(int(filtwidth_yr*365.25)), file=f)
        print('deg_ramp:  {}'.format(deg_ramp), file=f)
        print('demerr:  {}'.format(demerrflag*1), file=f)
        print('hgt_linear:  {}'.format(hgt_linearflag*1), file=f)
        print('hgt_min: {}'.format(hgt_min), file=f)
        print('hgt_max: {}'.format(hgt_max), file=f)
        print('range: {}'.format(range_str), file=f)
        print('ex_range: {}'.format(ex_range_str), file=f)


    #%% Load Mask (1: unmask, 0: mask, nan: no cum data)
    if maskflag:
        maskfile = os.path.join(resultsdir, 'mask')
        mask = io_lib.read_img(maskfile, length, width)
        mask[mask==0] = np.nan ## 0->nan
    else:
        mask = np.ones((length, width), dtype=np.float32)
        mask[np.isnan(cum_org[0, :, :])] = np.nan


    #%% First, deramp and hgt-linear if indicated
    cum = np.zeros((cum_org.shape), dtype=np.float32)*np.nan
    if not deg_ramp and not hgt_linearflag:
        cum = cum_org
        del cum_org
    else:
        if not deg_ramp:
            print('\nEstimate hgt-linear component,', flush=True)
        elif not hgt_linearflag:
            print('\nDeramp ifgs with the degree of {},'.format(deg_ramp), flush=True)
        else:
            print('\nDeramp ifgs with the degree of {} and hgt-linear,'.format(deg_ramp), flush=True)

        if n_para != 1:
            print('with {} parallel processing...'.format(n_para), flush=True)

        models = np.zeros(n_im, dtype=object)
        def store_deramp(i, result):
            ## Stream results into cum to save memory
            cum[i, :, :] = result[0]
            models[i] = result[1]

        tools_lib.run_pool(deramp_wrapper, range(n_im), n_para,
                           mem_per_worker_mb=mem_per_worker_mb,
                           chunksize=1, store=store_deramp)

        ### Only for output increment png files
        print('\nCreate png for increment with {} parallel processing...'.format(n_para), flush=True)
        tools_lib.run_pool(deramp_wrapper2, range(1, n_im), n_para,
                           mem_per_worker_mb=mem_per_worker_png_mb)
        del cum_org


    # %% DEM err
    if demerrflag:
        print('\nEstimate DEM error component,', flush=True)
        # 20230116 working
        G = np.stack((np.ones_like(dt_cum), dt_cum, bperp), axis=1)
        demerr = np.zeros((length, width), dtype=np.float32)*np.nan
        _vconst = np.zeros((length, width), dtype=np.float32)*np.nan
        _vel = np.zeros((length, width), dtype=np.float32)*np.nan

        bool_unnan = ~np.isnan(cum[0, :, :]).reshape(length, width) ## not all nan
        cum_pt = cum.reshape(n_im, length*width)[:, bool_unnan.ravel()] #n_im x n_pt
        n_pt_unnan = bool_unnan.sum()
        vconst_tmp = np.zeros((n_pt_unnan), dtype=np.float32)*np.nan
        vel_tmp = np.zeros((n_pt_unnan), dtype=np.float32)*np.nan
        demerr_tmp = np.zeros((n_pt_unnan), dtype=np.float32)*np.nan

        bool_nonan_pt = np.all(~np.isnan(cum_pt), axis=0)

        ### First, calc point without nan
        print('  First, solving {0:6}/{1:6}th points with full cum...'.format(bool_nonan_pt.sum(), n_pt_unnan), flush=True)
        vconst_tmp[bool_nonan_pt], vel_tmp[bool_nonan_pt], demerr_tmp[bool_nonan_pt] = np.linalg.lstsq(G, cum_pt[:, bool_nonan_pt], rcond=None)[0]

        ### Next, calc point with nan
        print('  Next, solving {0:6}/{1:6}th points with nan in cum...'.format((~bool_nonan_pt).sum(), n_pt_unnan), flush=True)

        mask_cum = ~np.isnan(cum_pt[:, ~bool_nonan_pt])
        vconst_tmp[~bool_nonan_pt], vel_tmp[~bool_nonan_pt], demerr_tmp[~bool_nonan_pt] = inv_lib.censored_lstsq_slow(G, cum_pt[:, ~bool_nonan_pt], mask_cum)
        _vconst[bool_unnan], _vel[bool_unnan], demerr[bool_unnan] = vconst_tmp, vel_tmp, demerr_tmp

        demerr.tofile(demerrfile)

        # Compute DEM err phase and subtract
        for i in range(n_im):
            ## Output comparison image of DEM error
            data3 = [np.angle(np.exp(1j*(data/coef_r2m/cycle))*cycle).astype(np.float32) for data in [cum[i, :, :]*mask, demerr*bperp[i], cum[i, :, :]*mask-demerr*bperp[i]]]
            pngfile = os.path.join(filtcumdir, imdates[i]+'_demerr.png')
            deramp_title3 = ['Before DEMerr corr ({}pi/cycle)'.format(cycle*2), 'DEM err phase (bperp:{:.0f}m)'.format(bperp[i]), 'After DEMerr corr ({}pi/cycle)'.format(cycle*2)]
            plot_lib.make_3im_png(data3, pngfile, cmap_wrap, deramp_title3, vmin=-np.pi, vmax=np.pi, cbar=False)

            # Subtract
            cum[i, :, :] = cum[i, :, :] - demerr*bperp[i]


    #%% Filter each image
    cum_filt = np.zeros((n_im, length, width), dtype=np.float32)

    print('\nHP filter in time, LP filter in space,', flush=True)

    if n_para != 1:
        print('with {} parallel processing...'.format(n_para), flush=True)
    ## Stream results into cum_filt to save memory
    tools_lib.run_pool(filter_wrapper, range(n_im), n_para,
                       mem_per_worker_mb=mem_per_worker_mb,
                       chunksize=1, out=cum_filt)


    ### Only for output increment png files
    print('\nCreate png for increment with {} parallel processing...'.format(n_para), flush=True)
    tools_lib.run_pool(filter_wrapper2, range(1, n_im), n_para,
                       mem_per_worker_mb=mem_per_worker_png_mb)


    #%% Find stable ref point
    print('\nFind stable reference point...', flush=True)
    ### Compute RMS of time series with reference to all points
    sumsq_cum_wrt_med = np.zeros((length, width), dtype=np.float32)
    for i in range(n_im):
        sumsq_cum_wrt_med = sumsq_cum_wrt_med + (cum_filt[i, :, :]-np.nanmedian(cum_filt[i, :, :]))**2
    rms_cum_wrt_med = np.sqrt(sumsq_cum_wrt_med/n_im)*mask

    ### Mask by minimum n_gap
    n_gap = io_lib.read_img(os.path.join(resultsdir, 'n_gap'), length, width)
    min_n_gap = np.nanmin(n_gap)
    mask_n_gap = np.float32(n_gap==min_n_gap)
    mask_n_gap[mask_n_gap==0] = np.nan
    rms_cum_wrt_med = rms_cum_wrt_med*mask_n_gap

    ### Find stable reference
    min_rms = np.nanmin(rms_cum_wrt_med)
    if np.isnan(min_rms):
        print('\nERROR: All pixels in rms_cum_wrt_med are nan. Cannot find '
              'a stable reference point.', file=sys.stderr)
        return 1
    refy1s, refx1s = np.where(rms_cum_wrt_med==min_rms)
    refy1s, refx1s = refy1s[0], refx1s[0] ## Only first index
    refy2s, refx2s = refy1s+1, refx1s+1
    print('Selected ref: {}:{}/{}:{}'.format(refx1s, refx2s, refy1s, refy2s), flush=True)

    ### Rerferencing cumulative displacement to new stable ref
    for i in range(n_im):
        cum_filt[i, :, :] = cum_filt[i, :, :] - cum_filt[i, refy1s, refx1s]
    del cum

    ### Save image
    rms_cum_wrt_med_file = os.path.join(infodir, '16rms_cum_wrt_med')
    with open(rms_cum_wrt_med_file, 'w') as f:
        rms_cum_wrt_med.tofile(f)

    pngfile = os.path.join(infodir, '16rms_cum_wrt_med.png')
    plot_lib.make_im_png(rms_cum_wrt_med, pngfile, cmap_noise_r, 'RMS of cum wrt median (mm)', np.nanpercentile(rms_cum_wrt_med, 1), np.nanpercentile(rms_cum_wrt_med, 99))

    ### Save ref
    cumfh5.create_dataset('refarea', data='{}:{}/{}:{}'.format(refx1s, refx2s, refy1s, refy2s))
    refsfile = os.path.join(infodir, '16ref.txt')
    with open(refsfile, 'w') as f:
        print('{}:{}/{}:{}'.format(refx1s, refx2s, refy1s, refy2s), file=f)

    if 'corner_lat' in list(cumh5.keys()): ## Geocoded
        ### Make ref_stable.kml
        reflat = lat1+dlat*refy1s
        reflon = lon1+dlon*refx1s
        io_lib.make_point_kml(reflat, reflon, os.path.join(infodir, '16ref.kml'))


    #%% Calc filtered velocity
    print('\nCalculate velocity of filtered time series...', flush=True)
    G = np.stack((np.ones_like(dt_cum), dt_cum), axis=1)
    vconst = np.zeros((length, width), dtype=np.float32)*np.nan
    vel = np.zeros((length, width), dtype=np.float32)*np.nan

    bool_unnan = ~np.isnan(cum_filt[0, :, :]).reshape(length, width) ## not all nan
    cum_pt = cum_filt.reshape(n_im, length*width)[:, bool_unnan.ravel()] #n_im x n_pt
    n_pt_unnan = bool_unnan.sum()
    vconst_tmp = np.zeros((n_pt_unnan), dtype=np.float32)*np.nan
    vel_tmp = np.zeros((n_pt_unnan), dtype=np.float32)*np.nan

    bool_nonan_pt = np.all(~np.isnan(cum_pt), axis=0)

    ### First, calc vel point without nan
    print('  First, solving {0:6}/{1:6}th points with full cum...'.format(bool_nonan_pt.sum(), n_pt_unnan), flush=True)
    vconst_tmp[bool_nonan_pt], vel_tmp[bool_nonan_pt] = np.linalg.lstsq(G, cum_pt[:, bool_nonan_pt], rcond=None)[0]

    ### Next, calc vel point with nan
    print('  Next, solving {0:6}/{1:6}th points with nan in cum...'.format((~bool_nonan_pt).sum(), n_pt_unnan), flush=True)

    mask_cum = ~np.isnan(cum_pt[:, ~bool_nonan_pt])
    vconst_tmp[~bool_nonan_pt], vel_tmp[~bool_nonan_pt] = inv_lib.censored_lstsq_slow(G, cum_pt[:, ~bool_nonan_pt], mask_cum)
    vconst[bool_unnan], vel[bool_unnan] = vconst_tmp, vel_tmp

    vconst.tofile(vconstfile)
    vel.tofile(velfile)

    if maskflag:
        vel_mskd = vel*mask
        vconst_mskd = vconst*mask
        vconst_mskd.tofile(vconstfile+'.mskd')
        vel_mskd.tofile(velfile+'.mskd')

    print('\nWriting to HDF5 file...', flush=True)
    cumfh5.create_dataset('vel', data=vel.reshape(length, width), compression=compress)
    cumfh5.create_dataset('vintercept', data=vconst.reshape(length, width), compression=compress)
    cumfh5.create_dataset('cum', data=cum_filt, compression=compress)


    #%% Add info and close
    cumfh5.create_dataset('filtwidth_yr', data=filtwidth_yr) ## nan if lsq
    if lsq_tflag:
        cumfh5.create_dataset('n_lsq_t', data=n_lsq_t)
    cumfh5.create_dataset('filtwidth_km', data=filtwidth_km)
    cumfh5.create_dataset('deramp_flag', data=deg_ramp)
    cumfh5.create_dataset('hgt_linear_flag', data=hgt_linearflag*1)

    indices = ['coh_avg', 'hgt', 'n_loop_err', 'n_unw', 'slc.mli',
               'maxTlen', 'n_gap', 'n_ifg_noloop', 'resid_rms',
               'E.geo', 'N.geo', 'U.geo']
    for index in indices:
        if index in list(cumh5.keys()):
            cumfh5.create_dataset(index, data=cumh5[index])
        else:
            print('  No {} field found in {}. Skip.'.format(index, cumname))

    indices2 = ['mask', 'vstd', 'stc']
    for index in indices2:
        file = os.path.join(resultsdir, index)
        if os.path.exists(file):
            data = io_lib.read_img(file, length, width)
            cumfh5.create_dataset(index, data=data, compression=compress)
        else:
            print('  {} not exist in results dir. Skip'.format(index))

    cumh5.close()
    cumfh5.close()


    #%% Output image
    pngfile = os.path.join(resultsdir,'vel.filt.png')
    title = 'Filtered velocity (mm/yr)'
    vmin = np.nanpercentile(vel, 1)
    vmax = np.nanpercentile(vel, 99)
    plot_lib.make_im_png(vel, pngfile, cmap_vel, title, vmin, vmax)

    ## vintercept
    pngfile = os.path.join(resultsdir,'vintercept.filt.png')
    title = 'Intercept of filtered velocity (mm)'
    vmin = np.nanpercentile(vconst, 1)
    vmax = np.nanpercentile(vconst, 99)
    plot_lib.make_im_png(vconst, pngfile, cmap_vel, title, vmin, vmax)

    if demerrflag:
        pngfile = os.path.join(resultsdir,'demerr.png')
        title = 'Coefficient of DEM error phase (mm/m)'
        vmin = np.nanpercentile(demerr, 1)
        vmax = np.nanpercentile(demerr, 99)
        plot_lib.make_im_png(demerr, pngfile, cmap_vel, title, vmin, vmax)

    if maskflag:
        pngfile = os.path.join(resultsdir,'vel.filt.mskd.png')
        title = 'Masked filtered velocity (mm/yr)'
        vmin = np.nanpercentile(vel_mskd, 1)
        vmax = np.nanpercentile(vel_mskd, 99)
        plot_lib.make_im_png(vel_mskd, pngfile, cmap_vel, title, vmin, vmax)

        ## vintercept
        pngfile = os.path.join(resultsdir,'vintercept.filt.mskd.png')
        title = 'Masked intercept of filtered velocity (mm)'
        vmin = np.nanpercentile(vconst_mskd, 1)
        vmax = np.nanpercentile(vconst_mskd, 99)
        plot_lib.make_im_png(vconst_mskd, pngfile, cmap_vel, title, vmin, vmax)


    #%% Finish
    elapsed_time = time.time()-start
    hour = int(elapsed_time/3600)
    minite = int(np.mod((elapsed_time/60),60))
    sec = int(np.mod(elapsed_time,60))
    print("\nElapsed time: {0:02}h {1:02}m {2:02}s".format(hour,minite,sec))

    print('\n{} Successfully finished!!\n'.format(os.path.basename(argv[0])))
    print('Output: {}\n'.format(os.path.relpath(cumffile)), flush=True)

    print('To plot the time-series:')
    print('LiCSBAS_plot_ts.py -i {} &\n'.format(os.path.relpath(cumffile)))


#%%
def deramp_wrapper(i):
    if np.mod(i, 10) == 0:
        print("  {0:3}/{1:3}th image...".format(i, len(imdates)), flush=True)

    fit, model = tools_lib.fit2dh(cum_org[i, :, :]*mask*mask2, deg_ramp, hgt,
                                  hgt_min, hgt_max) ## fit is not masked
    _cum = cum_org[i, :, :]-fit

    if hgt_linearflag:
        fit_hgt = hgt*model[-1]*mask  ## extract only hgt-linear component
        cum_bf = _cum+fit_hgt ## After deramp before hgt-linear

        ## Output comparison image of hgt_linear
        std_before = np.nanstd(cum_bf)
        std_after = np.nanstd(_cum*mask)
        data3 = [np.angle(np.exp(1j*(data/coef_r2m/cycle))*cycle).astype(np.float32) for data in [cum_bf, fit_hgt, _cum*mask]]
        title3 = ['Before hgt-linear (STD: {:.1f}mm)'.format(std_before), 'hgt-linear phase ({:.1f}mm/km)'.format(model[-1]*1000), 'After hgt-linear (STD: {:.1f}mm)'.format(std_after)]
        pngfile = os.path.join(filtcumdir, imdates[i]+'_hgt_linear.png')
        plot_lib.make_3im_png(data3, pngfile, cmap_wrap, title3, vmin=-np.pi, vmax=np.pi, cbar=False)

        pngfile = os.path.join(filtcumdir, imdates[i]+'_hgt_corr.png')
        title = '{} ({:.1f}mm/km, based on {}<=hgt<={})'.format(imdates[i], model[-1]*1000, hgt_min, hgt_max)
        plot_lib.plot_hgt_corr(cum_bf, fit_hgt, hgt, title, pngfile)

    else:
        fit_hgt = 0  ## for plot deframp

    if deg_ramp:
        ramp = (fit-fit_hgt)*mask

        ## Output comparison image of deramp
        data3 = [np.angle(np.exp(1j*(data/coef_r2m/cycle))*cycle).astype(np.float32) for data in [cum_org[i, :, :]*mask, ramp, cum_org[i, :, :]*mask-ramp]]
        pngfile = os.path.join(filtcumdir, imdates[i]+'_deramp.png')
        deramp_title3 = ['Before deramp ({}pi/cycle)'.format(cycle*2), 'ramp phase (deg:{})'.format(deg_ramp), 'After deramp ({}pi/cycle)'.format(cycle*2)]
        plot_lib.make_3im_png(data3, pngfile, cmap_wrap, deramp_title3, vmin=-np.pi, vmax=np.pi, cbar=False)

    return _cum, model


#%%
def deramp_wrapper2(i):
    ## Only for output increment png files

    if hgt_linearflag and i != 0: ## first image has no increment
        ## fit_hgt, model
        fit_hgt = hgt*models[i][-1]*mask  ## extract only hgt-linear component
        fit_hgt1 = hgt*models[i-1][-1]*mask ## last one
        inc = (cum[i, :, :]-cum[i-1, :, :])*mask

        ## Output comparison image of hgt_linear for increment
        std_before = np.nanstd(inc+fit_hgt-fit_hgt1)
        std_after = np.nanstd(inc)
        data3 = [np.angle(np.exp(1j*(data/coef_r2m/cycle))*cycle).astype(np.float32) for data in [inc+fit_hgt-fit_hgt1, fit_hgt-fit_hgt1, inc]]
        title3 = ['Before hgt-linear (STD: {:.1f}mm)'.format(std_before), 'hgt-linear phase ({:.1f}mm/km)'.format((models[i][-1]-models[i-1][-1])*1000), 'After hgt-linear (STD: {:.1f}mm)'.format(std_after)]
        pngfile = os.path.join(filtincdir, '{}_{}_hgt_linear.png'.format(imdates[i-1], imdates[i]))
        plot_lib.make_3im_png(data3, pngfile, cmap_wrap, title3, vmin=-np.pi, vmax=np.pi, cbar=False)

        pngfile = os.path.join(filtincdir, '{}_{}_hgt_corr.png'.format(imdates[i-1], imdates[i]))
        title = '{}_{} ({:.1f}mm/km, based on {}<=hgt<={})'.format(imdates[i-1], imdates[i], (models[i][-1]-models[i-1][-1])*1000, hgt_min, hgt_max)
        plot_lib.plot_hgt_corr(inc+fit_hgt-fit_hgt1, fit_hgt-fit_hgt1, hgt, title, pngfile)

    else:
        fit_hgt = 0  ## for plot deframp
        fit_hgt1 = 0

    if deg_ramp and i != 0: ## first image has no increment
        ## ramp
        ramp = (cum_org[i, :, :]-cum[i, :, :]-fit_hgt)*mask
        ramp1 = (cum_org[i-1, :, :]-cum[i-1, :, :]-fit_hgt1)*mask
        inc_org = (cum_org[i, :, :]-cum_org[i-1, :, :])*mask

        ## Output comparison image of deramp for increment
        data3 = [np.angle(np.exp(1j*(data/coef_r2m/cycle))*cycle).astype(np.float32) for data in [inc_org, ramp-ramp1, inc_org-(ramp-ramp1)]]
        pngfile = os.path.join(filtincdir, '{}_{}_deramp.png'.format(imdates[i-1], imdates[i]))
        deramp_title3 = ['Before deramp ({}pi/cycle)'.format(cycle*2), 'ramp phase (deg:{})'.format(deg_ramp), 'After deramp ({}pi/cycle)'.format(cycle*2)]
        plot_lib.make_3im_png(data3, pngfile, cmap_wrap, deramp_title3, vmin=-np.pi, vmax=np.pi, cbar=False)


#%%
def filter_wrapper(i):
    n_im, length, width = cum.shape
    if np.mod(i, 10) == 0:
        print("  {0:3}/{1:3}th image...".format(i, n_im), flush=True)


    ### Second, HP in time
    if lsq_tflag:
        ## LP in time is the value at i of the linear fit (a+b*tau, tau=t-t_i)
        ## to n_lsq_t epochs around i, shifted inward near both ends.
        ## Solve the normal equations per pixel excluding nan.
        i1 = min(max(i-n_lsq_t//2, 0), n_im-n_lsq_t)
        tau = (dt_cum[i1:i1+n_lsq_t]-dt_cum[i])[:, np.newaxis, np.newaxis]

        valid_data_mask = ~np.isnan(cum[i1:i1+n_lsq_t, :, :])
        s0 = np.sum(valid_data_mask, axis=0, dtype=np.float32)
        s1 = np.sum(tau*valid_data_mask, axis=0)
        s2 = np.sum(tau**2*valid_data_mask, axis=0)
        cum_win = np.where(valid_data_mask, cum[i1:i1+n_lsq_t, :, :], 0)
        del valid_data_mask
        y0 = np.sum(cum_win, axis=0)
        y1 = np.sum(tau*cum_win, axis=0)
        del cum_win

        ## a = (s2*y0-s1*y1)/det. det is 0 if <2 valid data, where y0 is
        ## the only valid data or 0. With <3 valid data, the line passes all
        ## of them, i.e., no temporal filter.
        det = s0*s2-s1**2
        cum_lpt = np.divide(s2*y0-s1*y1, det, out=y0, where=det>0)

        cum_hpt = cum[i, :, :] - cum_lpt
        del s0, s1, s2, y0, y1, det, cum_lpt

    elif filtwidth_yr == 0.0:
        cum_hpt = cum[i, :, :] ## No temporal filter
    else:
        time_diff_sq = (dt_cum[i]-dt_cum)**2

        ## Limit reading data within filtwidth_yr*4
        ixs = time_diff_sq < (filtwidth_yr*4)**2

        if ixs.sum() == 1:  ## only itself within the temporal filter window
            print('  WARNING: {} is temporally isolated (no other images '
                  'within filtwidth_yr*4). No temporal filter applied.'
                  .format(imdates[i]), flush=True)

        raw_temporal_weights = np.exp(-time_diff_sq[ixs] / (2 * filtwidth_yr**2)) #len(ixs)

        valid_data_mask = ~np.isnan(cum[ixs, :, :]) #len(ixs), length, width
        effective_weights_3d = raw_temporal_weights[:, np.newaxis, np.newaxis] * valid_data_mask 
        del valid_data_mask
        numerator = np.nansum(cum[ixs, :, :] * effective_weights_3d, axis=0)
        denominator = np.sum(effective_weights_3d, axis=0)
        del effective_weights_3d

        cum_lpt = np.divide(numerator, denominator,
                            out=np.full_like(numerator, 0.0,
                                             dtype=np.float32),
                            where=denominator!=0)

        cum_hpt = cum[i, :, :] - cum_lpt
        del numerator, denominator, cum_lpt

    ### Third, LP in space and subtract from original
    if filtwidth_km == 0.0:
        del cum_hpt
        _cum_filt = cum[i, :, :] ## No spatial
    else:
        with warnings.catch_warnings(): ## To silence warning
            cum_hpt = cum_hpt+sys.float_info.epsilon ##To distinguish from 0 of filtered nodata

#                warnings.simplefilter('ignore', FutureWarning)
            warnings.simplefilter('ignore', RuntimeWarning)
            kernel = Gaussian2DKernel(x_stddev, y_stddev)
            cum_hptlps = convolve_fft(cum_hpt*mask, kernel, fill_value=np.nan, allow_huge=True) ## fill edge 0 for interpolation
            del cum_hpt
            cum_hptlps[cum_hptlps == 0] = np.nan ## fill 0 with nan

        _cum_filt = cum[i, :, :] - cum_hptlps

        ### Output comparison image
        data3 = [np.angle(np.exp(1j*(data/coef_r2m/cycle))*cycle).astype(np.float32) for data in [cum[i, :, :]*mask, cum_hptlps*mask, _cum_filt*mask]]
        title3 = ['Before filter ({}pi/cycle)'.format(cycle*2), 'Filter phase ({}pi/cycle)'.format(cycle*2), 'After filter ({}pi/cycle)'.format(cycle*2)]
        pngfile = os.path.join(filtcumdir, imdates[i]+'_filt.png')
        plot_lib.make_3im_png(data3, pngfile, cmap_wrap, title3, vmin=-np.pi, vmax=np.pi, cbar=False)

    return _cum_filt


#%%
def filter_wrapper2(i):
    ## Only for output increment png files
    dcum_filt = cum_filt[i, :, :]-cum_filt[i-1, :, :]
    dcum = cum[i, :, :]-cum[i-1, :, :]
    dcum_hptlps = dcum-dcum_filt

    ### Output comparison image for increment
    data3 = [np.angle(np.exp(1j*(data/coef_r2m/cycle))*cycle).astype(np.float32) for data in [dcum*mask, dcum_hptlps, dcum_filt*mask]]
    title3 = ['Before filter ({}pi/cycle)'.format(cycle*2),
              'Filter phase ({}pi/cycle)'.format(cycle*2),
              'After filter ({}pi/cycle)'.format(cycle*2)]
    pngfile = os.path.join(filtincdir, '{}_{}_filt.png'.format(imdates[i-1], imdates[i]))
    plot_lib.make_3im_png(data3, pngfile, cmap_wrap, title3, vmin=-np.pi, vmax=np.pi, cbar=False)


#%% main
if __name__ == "__main__":
    sys.exit(main())
