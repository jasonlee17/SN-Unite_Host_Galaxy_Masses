# Downloading image cutouts for non DES-COADDs
# This takes about 8.25 hours on NERSC, probably worth splitting into jobs 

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
import matplotlib.pyplot as plt

import matplotlib
from hostphot.surveys_utils import get_survey_filters

import glob

bash_SNID_ind, bash_split_number = int(sys.argv[1]), int(sys.argv[2])

print('Finished importing packages', time.time() - t_st)

DES_info = pd.read_csv('/pscratch/sd/a/astjason/host_galaxy_mass_final/hosts_info/DES-hosts_info_v260213.csv', index_col = 0)

clear_download_cache()

SNIDs_to_run = DES_info['CID'].values.astype(str)[bash_SNID_ind * bash_split_number: (bash_SNID_ind + 1) * bash_split_number]

print(len(SNIDs_to_run))

t_st = time.time()

surveys = ['GALEX', '2MASS'] 

where_download_failed = []
for i in range(len(SNIDs_to_run)):
    name = SNIDs_to_run[i]

    df = DES_info[DES_info['CID'].astype(int).astype(str) == name]
    #df_host_coords = Pplus_info[Pplus_info['CID'] == name]

    host_ra, host_dec = df['HOST_RA'].values[0], df['HOST_DEC'].values[0]
    #z = df['REDSHIFT_FINAL'].values[0]
    
    ra, dec = df['RA'].values[0], df['DEC'].values[0]

    for survey in surveys:
        print(f"Processing survey: {name}{survey}")
        try:
            download_images(
                name,
                host_ra,
                host_dec,
                survey=survey,
                size=0.5,
                overwrite=False,
                save_input=True,
            )
        except Exception as e:
            print(f"Download failed for {name} {survey}: {e}")
            where_download_failed.append([name, survey])
            continue

    if i % 50 == 0:
        clear_download_cache()
        print(time.time() - t_st, i)
        print(where_download_failed)

np.save('hosts_info/where_DES_COADDSs_non-optical_failed_%d.npy' %bash_SNID_ind, where_download_failed)