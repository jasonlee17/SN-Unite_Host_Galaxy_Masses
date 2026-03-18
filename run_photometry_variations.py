import time
t_st = time.time()
import pandas as pd

from astropy.table import Table
import os

import numpy as np
import sys

# Variation, 0 for DES_COADDs, 1 for all else

ap_ind, optical_ind = int(sys.argv[1]), int(sys.argv[2])

image_dirs = ['image_cutouts_DES_COADDs', 'image_cutouts_Pantheon+_not_success']
image_dir = image_dirs[optical_ind]

os.environ["workdir"] = image_dir

from hostphot.utils import plot_fits, plot_image
from hostphot.cutouts import download_images
from hostphot.processing import coadd_images
from hostphot.processing import masking
from hostphot.photometry import global_photometry as gp
from astropy.io import fits

import sys

from astropy.utils.data import clear_download_cache
import time

from hostphot.surveys_utils import get_survey_filters

import glob

print('Finished importing packages', time.time() - t_st)

DES_info = pd.read_csv('/pscratch/sd/a/astjason/host_galaxy_mass_final/hosts_info/DES-hosts_info_v260213.csv', index_col = 0)

SN_Unite_host_info = pd.read_csv('/pscratch/sd/a/astjason/host_galaxy_mass_final/hosts_info/SN_Unite_complete_host_masses_v260217_with_new_SNIDs.csv',index_col = 0)

Pplus_info = pd.read_csv('/pscratch/sd/a/astjason/host_galaxy_mass/Pantheon+hosts_info_v250913.csv', index_col = 0)

clear_download_cache()

if optical_ind == 0:
    SNIDs_to_run = np.array(SN_Unite_host_info['SNID'][np.where((SN_Unite_host_info['success_score'] < 1) & (SN_Unite_host_info['OPTICAL'] == 'DES_COADD'))[0]].values)
    subsample = 'DES_COADDs'
else:
    # SNIDs_to_run_larger_image = np.loadtxt('hosts_info/SNIDs_for_larger_image.txt', dtype = str)

    #SNIDs_to_run = np.array(SN_Unite_host_info['SNID'][np.where((SN_Unite_host_info['success_score'] < 1) & (SN_Unite_host_info['OPTICAL'] != 'DES_COADD'))[0]].values)
    subsample = 'Pantheon+'

    # SNIDs_to_run = np.intersect1d(SNIDs_to_run_larger_image, SNIDs_to_run_all)
    SNIDs_to_run = ['2011fe', '1261086', '340316', '20345', '17460']
    # SNIDs_to_run = np.array(SN_Unite_host_info['SNID'][np.where((SN_Unite_host_info['success_score'] < 1) & (SN_Unite_host_info['OPTICAL'] != 'DES_COADD'))[0]].values)
    # subsample = 'Pantheon+'

save_dirs_list = ['photometry_%s_small_aperture' %subsample, 'photometry_%s_large_aperture' %subsample, 'photometry_%s_no_masking' %subsample, 'photometry_%s_no_masking_tiny_aperture' %subsample]
dir_to_save = save_dirs_list[ap_ind]

print(len(SNIDs_to_run), SNIDs_to_run)

import sep
sep.set_extract_pixstack(2000000)

t_st = time.time()

for i in range(len(SNIDs_to_run)):#ind_to_run:
    name = SNIDs_to_run[i]

    survey_opt = SN_Unite_host_info[SN_Unite_host_info['SNID'].values == name]['OPTICAL'].values
    if survey_opt[0] == 'DES_COADD':
        optical_survey = 'DES'
    else:
        optical_survey = survey_opt[0]
    surveys = [optical_survey, 'GALEX', '2MASS']
    print(surveys)

    if i % 50 == 0:
        print(time.time() - t_st, i, name)
    outdir = os.path.join(dir_to_save, name, optical_survey)
    final_file = os.path.join(outdir, "global_photometry.csv")

    if os.path.exists(final_file):
        print(f"[SKIP] {name}: already processed")
        continue
    
    if optical_ind == 0:
        df = DES_info[DES_info['CID'].astype(int).astype(str) == name]
        host_ra, host_dec = df['HOST_RA'].values[0], df['HOST_DEC'].values[0]
        #z = df['REDSHIFT_FINAL'].values[0]
        ra, dec = df['RA'].values[0], df['DEC'].values[0]
        coadd_filt = 'riz'
    else:
        df = Pplus_info[Pplus_info['SNID'] == name]
        #df_host_coords = Pplus_info[Pplus_info['CID'] == name]
    
        ra, dec = df['RA'].values[0], df['Dec'].values[0]
        host_ra, host_dec = df['RA_host'].values[0], df['Dec_host'].values[0]
        if np.isnan(host_ra):
            host_ra, host_dec = df['HOST_RA_EXT'].values[0], df['HOST_DEC_EXT'].values[0]
            if np.isnan(host_ra):
                print('Defaulting to SN RA, DEC for: ', name)
                host_ra, host_dec = df['RA'].values[0], df['Dec'].values[0]
        if optical_survey == 'LegacySurvey':
            if host_dec > 32: 
                coadd_filt = 'grz'
            else: 
                coadd_filt = 'riz'   
        else:
            coadd_filt = 'riz'
    # COADDs
    try:
        coadd_images(name, filters=coadd_filt, survey=optical_survey, save_dir = dir_to_save)
    except Exception as e:
        print(f"Warning: Failed to coadd images. Error: {e}")
    cross_match = False
    
    if ap_ind == 0:
        mask_thresh, mask_sigma, mask_r, mask_gal_thresh, aper_thresh, use_mask, optimize, eps, aper_gal_thresh = 10, 3, 3, -1, 10, True, True, 0.003, -1
    elif ap_ind == 1:
        mask_thresh, mask_sigma, mask_r, mask_gal_thresh, aper_thresh, use_mask, optimize, eps, aper_gal_thresh = 10, 3, 3, -1, 10, True, True, 0.0005, -1
    elif ap_ind == 2: 
        mask_thresh, mask_sigma, mask_r, mask_gal_thresh, aper_thresh, use_mask, optimize, eps, aper_gal_thresh = 10, 3, 3, -1, 10, False, True, 0.001, -1
    elif ap_ind == 3: 
        mask_thresh, mask_sigma, mask_r, mask_gal_thresh, aper_thresh, use_mask, optimize, eps, aper_gal_thresh = 10, 3, 3, -1, 10, False, True, 0.01, -1
    else:
        mask_thresh, mask_sigma, mask_r, mask_gal_thresh, aper_thresh, use_mask, optimize, eps, aper_gal_thresh = 10, 3, 3, -1, 10, True, True, 0.001, -1
    if i % 5 == 0:    
        print(mask_thresh, mask_sigma, mask_r, mask_gal_thresh, aper_thresh, use_mask, optimize, eps, aper_gal_thresh)
    #print(name, host_ra, host_dec, coadd_filt, optical_survey, ra, dec, mask_thresh, mask_sigma, mask_r, cross_match, mask_gal_thresh, dir_to_save)
    try:    
        masking.create_mask(
            name=name,
            host_ra=host_ra,
            host_dec=host_dec,
            filt=coadd_filt,       # use 'riz' as a single string
            survey=optical_survey,
            ra=ra,
            dec=dec,
            threshold=mask_thresh,
            sigma=mask_sigma,
            r=mask_r,
            crossmatch = cross_match,
            gal_dist_thresh=mask_gal_thresh,
            save_plots=True,
            save_mask_params=True,
            save_input=True, 
            save_dir = dir_to_save,
            
        )
    except Exception as e:
        print(f"Warning: Failed to create DES mask. Error: {e}")
        continue
    
    for survey in surveys:
        filters = get_survey_filters(survey)
        for filt in filters:
            try:
                masking.create_mask(name,
                                    host_ra,
                                    host_dec,
                                    filt=filt,
                                    survey=survey,
                                    # where to get the mask from
                                    ref_filt=coadd_filt,
                                    ref_survey=optical_survey,
                                    threshold=mask_thresh,  
                                    sigma=mask_sigma,  
                                    r=mask_r,
                                    crossmatch = cross_match,
                                    gal_dist_thresh=mask_gal_thresh,
                                    ra=ra, dec=dec,  
                                    # let's not waste space and time
                                    save_plots=True,  # no need to store these plots as we have the reference
                                    save_mask_params=True,
                                    save_input=True,
                                    save_dir = dir_to_save)
            except Exception as exc:
                if filt == 'g':
                    print(f"{survey}-{filt}: {exc}")

    try:
        _ = gp.extract_aperture(name, 
                                host_ra, 
                                host_dec, 
                                filt=coadd_filt, 
                                survey=optical_survey, 
                                ra=ra, 
                                dec=dec, 
                                threshold=aper_thresh,
                                use_mask=use_mask,  
                                optimize_kronrad=optimize,  
                                eps=eps,  
                                gal_dist_thresh=aper_gal_thresh,  
                                save_aperture_params=True,  
                                save_plots=True,  
                                save_dir = dir_to_save)
        if _ is None:
            print(f"Warning: extract_aperture returned None for {name}. Skipping.")
    except (TypeError, ValueError) as e:
        print(f"Warning: Bad aperture for {name}. Skipping. Error: {e}")
        continue
    # except TypeError as e:
    #     print(f"Warning: No galaxy detected for {name}. Skipping aperture extraction. Error: {e}")
    #     continue  # Skip to the next SNID immediately
    except FileNotFoundError as e:
        print(f"Warning: FITS file missing for aperture extraction. Skipping. Error: {e}")

    # Multi-band photometry
    for survey in surveys:
        try:
            gp.multi_band_phot(name, 
                               host_ra, 
                               host_dec,
                               survey=survey, 
                               ra=ra, 
                               dec=dec,
                               use_mask=use_mask, 
                               correct_extinction=True,  
                               common_aperture=True, 
                               optimize_kronrad=optimize,  
                               eps=eps,
                               ref_survey=optical_survey, 
                               ref_filt=coadd_filt,
                               save_plots=True,
                               save_dir = dir_to_save,
                               save_results=True,  
                               save_aperture_params=False,
                               raise_exception=False,  
                               save_input=True)
        except Exception as e:
            print(f"Warning: Failed to process {survey}. Error: {e}")
            
    if i % 5 == 0:
        print(time.time() - t_st, i, name)
