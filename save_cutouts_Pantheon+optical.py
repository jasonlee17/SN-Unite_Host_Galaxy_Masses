# Downloading image cutouts for non DES-COADDs
# This takes about 8.25 hours on NERSC, probably worth splitting into jobs 

import time
t_st = time.time()

from astropy.table import Table
import os

import numpy as np
import sys

bash_SNID_ind, bash_split_number, optical_ind = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])

image_dirs = ['image_cutouts_Pantheon+_LS', 'image_cutouts_Pantheon+_PS', 'image_cutouts_Pantheon+_DES']

os.environ["workdir"] = image_dirs[optical_ind]


from hostphot.utils import plot_fits, plot_image
from hostphot.cutouts import download_images
from hostphot.processing import coadd_images
from hostphot.processing import masking
from hostphot.photometry import global_photometry as gp
from astropy.io import fits


from astropy.utils.data import clear_download_cache

import pandas as pd
import matplotlib.pyplot as plt

import matplotlib
from hostphot.surveys_utils import get_survey_filters

import glob


print('Finished importing packages', time.time() - t_st)

Pplus_info = pd.read_csv('/pscratch/sd/a/astjason/host_galaxy_mass/Pantheon+hosts_info_v250913.csv', index_col = 0)

clear_download_cache()

SNIDs_to_run = Pplus_info['SNID'].values.astype(str)[bash_SNID_ind * bash_split_number: (bash_SNID_ind + 1) * bash_split_number]

print(len(SNIDs_to_run))

t_st = time.time()

survey = ['LegacySurvey', 'PanSTARRS', 'DES'][optical_ind]
ap_sizes = [3, 1.5, 0.5]

where_download_failed = []
for i in range(len(SNIDs_to_run)):
    name = SNIDs_to_run[i]

    df = Pplus_info[Pplus_info['SNID'] == name]
    #df_host_coords = Pplus_info[Pplus_info['CID'] == name]

    host_z = df['zhel'].values[0] 
    if host_z > 0.10:
        ap_size = ap_sizes[2]
    elif host_z <= 0.03:
        ap_size = ap_sizes[0]
    else:
        ap_size = ap_sizes[1]
        
    host_ra, host_dec = df['RA_host'].values[0], df['Dec_host'].values[0]
    if np.isnan(host_ra):
        host_ra, host_dec = df['HOST_RA_EXT'].values[0], df['HOST_DEC_EXT'].values[0]
        if np.isnan(host_ra):
            print('Defaulting to SN RA, DEC for: ', name)
            host_ra, host_dec = df['RA'].values[0], df['Dec'].values[0]

    print(f"Processing survey: {name}{survey}")
    if survey == 'LegacySurvey':
        if host_dec > 32:
            try:
                download_images(
                    name,
                    host_ra,
                    host_dec,
                    survey=survey,
                    filters='grz',
                    size=ap_size,
                    overwrite=False,
                    save_input=True,
                )
            except Exception as e:
                print(f"Download failed for {name} {survey}: {e}")
                where_download_failed.append([name, survey])
                continue
        else:
            try:
                download_images(
                    name,
                    host_ra,
                    host_dec,
                    survey=survey,
                    filters='griz',
                    size=ap_size,
                    overwrite=False,
                    save_input=True,
                )
            except Exception as e:
                print(f"Download failed for {name} {survey}: {e}")
                where_download_failed.append([name, survey])
                continue               
    else: 
        try:
            download_images(
                name,
                host_ra,
                host_dec,
                survey=survey,
                size=ap_size,
                overwrite=False,
                save_input=True,
            )
        except Exception as e:
            print(f"Download failed for {name} {survey}: {e}")
            where_download_failed.append([name, survey])
            continue

    # print(f"Processing survey: {name}{survey}")
    # try:
    #     download_images(
    #         name,
    #         host_ra,
    #         host_dec,
    #         survey=survey,
    #         size=ap_size,
    #         overwrite=False,
    #         save_input=True,
    #     )
    # except Exception as e:
    #     print(f"Download failed for {name} {survey}: {e}")
    #     where_download_failed.append([name, survey])
    #     continue

    if i % 50 == 0:
        clear_download_cache()
        print(time.time() - t_st, i)
        print(where_download_failed)

np.save('hosts_info/where_Pantheon+_optical_failed_%d.npy' %bash_SNID_ind, where_download_failed)