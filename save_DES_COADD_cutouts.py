#v260213 - this takes about an hour on NERSC interactive node

import time
t_st = time.time()

from astropy.table import Table
import os

os.environ["workdir"] = 'image_cutouts_DES_COADDs'#'images_DES_median_coadds_phot_test_250804'#'images_DES_median_coadds'
import numpy as np
from hostphot.utils import plot_fits, plot_image
from hostphot.cutouts import download_images
from hostphot.processing import coadd_images
from hostphot.processing import masking
from hostphot.photometry import global_photometry as gp
from astropy.io import fits

import sys

from astropy.utils.data import clear_download_cache

import pandas as pd

from hostphot.surveys_utils import get_survey_filters

import warnings
from astrocut import FITSCutout
from astropy.coordinates import SkyCoord
from astropy.wcs import WCS

import importlib
from pathlib import Path
import astropy.units as u
from typing import Optional

from hostphot._constants import workdir
from hostphot.utils import check_work_dir, store_input
from hostphot.surveys_utils import (
    get_survey_filters,
    check_survey_validity,
)

print('Finished importing packages', time.time() - t_st)

DES_info = pd.read_csv('/pscratch/sd/a/astjason/host_galaxy_mass_final/hosts_info/DES-hosts_info_v260213.csv', index_col = 0)
cornerCoords = pd.read_csv('/pscratch/sd/a/astjason/DES_SNIa_info/cornerCoords_coadd.dat')

SNIDs_to_run = DES_info['CID'].values

def find_ccd_for_host(ra_host, dec_host, corner_coords_df):
    potential_fields = []

    for index, row in corner_coords_df.iterrows():
        # Check if the star's coordinates are within the range of the CCD
        if (row['RA1'] >= ra_host >= row['RA2']) and (row['DEC2'] >= dec_host >= row['DEC1']):
            potential_fields.append((row['FIELD'], row['CCD']))

    # Return the list of potential fields and CCDs
    return potential_fields

warnings.filterwarnings("ignore", category=RuntimeWarning, module="astropy.wcs.wcs")
warnings.filterwarnings("ignore", message=".*'datfix' made the change.*", module="astropy.wcs.wcs")

from astrocut.exceptions import InvalidQueryError

from astropy.utils.exceptions import AstropyWarning
warnings.filterwarnings(
    "ignore",
    message="Cutout.*(contains no data|does not overlap).*",
)

where_cutout_not_found = []

for ind in range(len(SNIDs_to_run)):
    
    name = SNIDs_to_run[ind]
    df = DES_info[DES_info['CID'] == name]
    
    host_ra, host_dec = df['HOST_RA'].values[0], df['HOST_DEC'].values[0]
    if np.isnan(host_ra):
        print('Defaulting to SN RA, DEC for: ', name)
        host_ra, host_dec = df['RA'].values[0], df['DEC'].values[0]

    CCD_num = find_ccd_for_host(host_ra, host_dec, cornerCoords)
    
    if len(CCD_num) == 0:
        print('CCD missing for: ', name)
        continue
    
    survey = 'DES'
    
    cat_dir = '/global/cfs/cdirs/dessn/diffim/templates/makeTemplates/SN-%s/V220305_Z0/' %CCD_num[0][0]
    filters_to_use = 'griz'
    url_list, url_w_list = [], []
    for i in range(len(filters_to_use)):
        url_list.append(cat_dir + 'SNTemplate_SN-%s_V220305_Z0_%s_%02d.fits' %(CCD_num[0][0], filters_to_use[i], CCD_num[0][1]))
        url_w_list.append(cat_dir + 'SNTemplate_SN-%s_V220305_Z0_%s_%02d.weight.fits' %(CCD_num[0][0], filters_to_use[i], CCD_num[0][1]))

    filters, save_input = None, True
    
    input_params = locals()  # dictionary
    # initial checks
    check_survey_validity(survey)
    check_work_dir(workdir)
    survey_dir = Path(workdir, name.astype(str), survey)
    # check output directory and filters
    if survey_dir.is_dir() is False:
        survey_dir.mkdir(parents=True)
    if filters is None:
        filters = get_survey_filters(survey)
    
    # save input parameters
    if save_input is True:
        inputs_file = survey_dir / "input_cutouts.csv"
        store_input(input_params, inputs_file)

    center_coord = SkyCoord("%.6f %.6f" %(host_ra, host_dec), unit = "deg")
    DES_bands = ['g', 'r', 'i', 'z']
    
    cutout_size = [100, 100]
    
    for i in range(len(DES_bands)):
        try:
            fits_cutout = FITSCutout(input_files=[url_list[i], url_w_list[i]],
                                     coordinates=center_coord,
                                     cutout_size=cutout_size,
                                     single_outfile=True)       
        except InvalidQueryError:
            try: 
                url_list, url_w_list = [], []
                for j in range(len(filters_to_use)):
                    cat_dir = '/global/cfs/cdirs/dessn/diffim/templates/makeTemplates/SN-%s/V220305_Z0/' %CCD_num[1][0]
                    url_list.append(cat_dir + 'SNTemplate_SN-%s_V220305_Z0_%s_%02d.fits' %(CCD_num[1][0], filters_to_use[j], CCD_num[1][1]))
                    url_w_list.append(cat_dir + 'SNTemplate_SN-%s_V220305_Z0_%s_%02d.weight.fits' %(CCD_num[1][0], filters_to_use[j], CCD_num[1][1]))
                    #print(f"No data for {name} in {DES_bands[i]} — skipping.")
            except InvalidQueryError:
                if DES_bands[i] == 'g':
                    print(f"No data for {name} in {DES_bands[i]} — skipping.")
                where_cutout_not_found.append(name)
                continue
        # Starting from the original cutout HDUList
        fits_cut = fits_cutout.fits_cutouts[0]
        #print(fits_cut)
        # Check that we have enough HDUs (e.g., 2 or more)
        if len(fits_cut) < 2:
            print(f"Cutout for {name} in {DES_bands[i]} band has insufficient HDUs, skipping.")
            continue    
        
        # Create new HDUs
        # Use CUTOUT[1] data as PRIMARY HDU
        primary_hdu = fits.PrimaryHDU(data=fits_cut[1].data, header=fits_cut[1].header)
        
        # Use CUTOUT[2] as WGT

        # If weight HDU exists, use it; otherwise, create an empty one
        if len(fits_cut) > 2:
            wgt_hdu = fits.ImageHDU(data=fits_cut[2].data, header=fits_cut[2].header, name='WGT')
        else:        
            print(f"Warning: No weight HDU found for {name} in {DES_bands[i]} band. Skipping this filter.")
            continuee
        
        # Create an INFO HDU (empty or with your metadata)
        info_hdu = fits.ImageHDU(name='INFO')
        
        # Combine into HDUList
        hdulist = fits.HDUList([primary_hdu, wgt_hdu, info_hdu])
        # print(hdulist)
        # Save to file
        hdulist.writeto(os.environ["workdir"] + '/' + name.astype(str) + '/DES/DES_%s.fits' %DES_bands[i], overwrite=True)

    if ind % 100 == 0:
        print(time.time() - t_st, ind)
        print(where_cutout_not_found)