# Script for taking photometry and turning into masses, now doing Pantheon+ and DES; photometry variations

from astropy.table import Table
import os
import sys
import numpy as np
import time
import pandas as pd
import glob
import photometry_processing_utils as utils
import shutil
import subprocess
import matplotlib.pyplot as plt
import matplotlib
import subprocess

# optical_ind: 0 for DES_COADD, 1 for Pantheon+ DES, 2 for Pantheon+ LS, 3 for Pantheon+ PS
# surveys_ind: 0 for optical only, 1 for optical + UV, 2 for optical + IR, 3 for optical + UV + IR

optical_ind, surveys_ind = int(sys.argv[1]), int(sys.argv[2])
# Columns to compile photometry from individual folders to dataframe

magnitude_only_columns_UV, mag_columns_UV = ['galex.NUV'], ['galex.NUV', 'galex.NUV_err']
survey_filters_UV, survey_filters_flux_UV = [['NUV']], [['NUV_flux']]
surveys_UV = ['GALEX'] 

magnitude_only_columns_IR, mag_columns_IR = ['2mass.J', '2mass.H', '2mass.Ks'], ['2mass.J', '2mass.J_err', '2mass.H', '2mass.H_err', '2mass.Ks', '2mass.Ks_err']
survey_filters_IR, survey_filters_flux_IR = [['J', 'H', 'Ks']], [['J_flux', 'H_flux', 'Ks_flux']]
surveys_IR = ['2MASS'] 

surveys_DES, survey_filters_DES = ['DES'], [['g', 'r', 'i', 'z']]
survey_filters_flux_DES = [['g_flux', 'r_flux', 'i_flux', 'z_flux']]
mag_columns_DES = ['#id', 'redshift', 'ctio.des.g', 'ctio.des.g_err', 'ctio.des.r', 'ctio.des.r_err', 'ctio.des.i', 'ctio.des.i_err', 'ctio.des.z', 'ctio.des.z_err']
magnitude_only_columns_DES = ['ctio.des.g', 'ctio.des.r', 'ctio.des.i', 'ctio.des.z']

surveys_LS, survey_filters_LS = ['LegacySurvey'], [['g', 'r', 'i', 'z', 'g', 'r', 'z']]
survey_filters_flux_LS = [['g_flux', 'r_flux', 'i_flux', 'z_flux', 'g_flux', 'r_flux', 'z_flux']]
mag_columns_LS = ['#id', 'redshift', 'LegacySurvey.DECaLS.g', 'LegacySurvey.DECaLS.g_err', 'LegacySurvey.DECaLS.r', 'LegacySurvey.DECaLS.r_err', 'LegacySurvey.DECaLS.i', 'LegacySurvey.DECaLS.i_err', 'LegacySurvey.DECaLS.z', 'LegacySurvey.DECaLS.z_err', 'LegacySurvey.BASS.g', 'LegacySurvey.BASS.g_err', 'LegacySurvey.BASS.r', 'LegacySurvey.BASS.r_err', 'LegacySurvey.MzLS.z', 'LegacySurvey.MzLS.z_err']
magnitude_only_columns_LS = ['LegacySurvey.DECaLS.g', 'LegacySurvey.DECaLS.r', 'LegacySurvey.DECaLS.i', 'LegacySurvey.DECaLS.z', 'LegacySurvey.BASS.g', 'LegacySurvey.BASS.r', 'LegacySurvey.MzLS.z']

surveys_PS, survey_filters_PS = ['PanSTARRS'], [['g', 'r', 'i', 'z', 'y']]
survey_filters_flux_PS = [['g_flux', 'r_flux', 'i_flux', 'z_flux', 'y_flux']]
mag_columns_PS = ['#id', 'redshift', 'panstarrs.ps1.g', 'panstarrs.ps1.g_err', 'panstarrs.ps1.r', 'panstarrs.ps1.r_err', 'panstarrs.ps1.i', 'panstarrs.ps1.i_err', 'panstarrs.ps1.z', 'panstarrs.ps1.z_err', 'panstarrs.ps1.y', 'panstarrs.ps1.y_err']
magnitude_only_columns_PS = ['panstarrs.ps1.g', 'panstarrs.ps1.r', 'panstarrs.ps1.i', 'panstarrs.ps1.z', 'panstarrs.ps1.y']

optical_surveys = [surveys_DES, surveys_DES, surveys_LS, surveys_PS]
optical_survey_filters = [survey_filters_DES, survey_filters_DES, survey_filters_LS, survey_filters_PS]
optical_survey_filter_fluxes = [survey_filters_flux_DES, survey_filters_flux_DES, survey_filters_flux_LS, survey_filters_flux_PS]
optical_mag_columns = [mag_columns_DES, mag_columns_DES, mag_columns_LS, mag_columns_PS]
optical_mag_only_columns = [magnitude_only_columns_DES, magnitude_only_columns_DES, magnitude_only_columns_LS, magnitude_only_columns_PS]

photometry_dirs = ['DES_COADDs', 'Pantheon+_DES', 'Pantheon+_LS', 'Pantheon+_PS']

save_dirs_CIGALE = ['_default', '_default_high_sensitivity', '_small_aperture', '_large_aperture', '_no_masking', '_no_masking_tiny_aperture']

aper_choice_vals = ['default', 'default_high_sensitivity', 'small_ap', 'large_ap', 'no_mask', 'no_mask_tiny']

t_st = time.time()

#DES_info = pd.read_csv('/pscratch/sd/a/astjason/host_galaxy_mass_final/hosts_info/DES-hosts_info_v260213.csv', index_col = 0)

Pplus_info = pd.read_csv('../host_galaxy_mass/Pantheon+hosts_info_v250913.csv', index_col = 0)

SN_Unite_host_info = pd.read_csv('hosts_info/SN_Unite_complete_host_masses_v260217_with_new_SNIDs.csv')

t_st = time.time()

all_run_types = []

for i in range(len(save_dirs_CIGALE)):
    if i == 0:
        all_run_types.append('photometry_' + photometry_dirs[optical_ind] + save_dirs_CIGALE[i])
    else:
        all_run_types.append('photometry_Pantheon+' + save_dirs_CIGALE[i])
        
# np.concatenate([np.array([save_dirs_list_default_Pplus[2], save_dirs_list_default_high_sensitivity_Pplus[2]]), np.array(save_dirs_list_not_success_Pplus)])

if optical_ind == 0:
    SNIDs_to_run = DES_info['CID'].values.astype(str)
    z_values = DES_info['REDSHIFT_FINAL'].values
    zp_diff = 31.1928 - 30
    zp_diff_survey = 'DES'
else: 
    SNIDs_to_run = Pplus_info['SNID'].values.astype(str)
    z_values = Pplus_info['zHD'].values
    zp_diff = 0
    zp_diff_survey = None

surveys_to_use = optical_surveys[optical_ind]
survey_filters_to_use = optical_survey_filters[optical_ind]
survey_mag_columns_to_use = optical_mag_columns[optical_ind]
survey_mag_only_columns_to_use = optical_mag_only_columns[optical_ind]

tags = ['DES', 'DES', 'LS', 'PS']
template_dir_to_use = 'templates/' + tags[optical_ind]

if surveys_ind == 1:
    surveys_to_use = surveys_to_use + surveys_UV
    survey_filters_to_use = survey_filters_to_use + survey_filters_UV
    survey_mag_columns_to_use = survey_mag_columns_to_use + mag_columns_UV
    survey_mag_only_columns_to_use = survey_mag_only_columns_to_use + magnitude_only_columns_UV
    template_dir_to_use = template_dir_to_use + '_with_GALEX'

elif surveys_ind == 2:
    surveys_to_use = surveys_to_use + surveys_IR
    survey_filters_to_use = survey_filters_to_use + survey_filters_IR
    survey_mag_columns_to_use = survey_mag_columns_to_use + mag_columns_IR
    survey_mag_only_columns_to_use = survey_mag_only_columns_to_use + magnitude_only_columns_IR
    template_dir_to_use = template_dir_to_use + '_with_2MASS'

elif surveys_ind == 3:
    surveys_to_use = surveys_to_use + surveys_UV + surveys_IR
    survey_filters_to_use = survey_filters_to_use + survey_filters_UV + survey_filters_IR
    survey_mag_columns_to_use = survey_mag_columns_to_use + mag_columns_UV + mag_columns_IR
    survey_mag_only_columns_to_use = survey_mag_only_columns_to_use + magnitude_only_columns_UV + magnitude_only_columns_IR
    template_dir_to_use = template_dir_to_use + '_with_GALEX_2MASS'

print(all_run_types)

print(surveys_to_use[0], aper_choice_vals[0])

if optical_ind == 0:
    mags = utils.build_magnitude_dataframe(SNIDs_to_run, DES_info['REDSHIFT_FINAL'].values, surveys_to_use, survey_filters_to_use, survey_filters_to_use, survey_mag_columns_to_use, "photometry_" + photometry_dirs[optical_ind] + save_dirs_CIGALE[optical_ind], tags[optical_ind], diff_zp=zp_diff, diff_zp_survey=zp_diff_survey)

    fluxes = utils.mags_to_flux(mags, survey_mag_only_columns_to_use)
    
    new_dir_ = photometry_dirs[optical_ind] + save_dirs_CIGALE[0] #for default
    base_dir_ = 'run_pcigale'
    template_dir_ = os.path.join(base_dir_, template_dir_to_use)
    env_name_ = 'hostphot-blast'
    
    utils.save_photometry_and_run_CIGALE(new_dir_, base_dir_, template_dir_, env_name_, fluxes, mags, tags[optical_ind])    

else:
    mag_dfs = []
    for j in range(len(all_run_types)):
        SNIDs_to_run = SN_Unite_host_info[(SN_Unite_host_info.OPTICAL == surveys_to_use[0]) & (SN_Unite_host_info.APER_CHOICE == aper_choice_vals[j])]['SNID'].values
        SNIDs_to_run_overlap, SNIDs_Pplus_inds, Pplus_SNIDs_inds = np.intersect1d(SNIDs_to_run, Pplus_info['SNID'].values.astype(str), return_indices = True)
        
        zHD_vals  = Pplus_info['zHD'].values[Pplus_SNIDs_inds]
        zCMB_vals = Pplus_info['zcmb'].values[Pplus_SNIDs_inds]
        z_for_cigale = np.where(zHD_vals < 0.01, zCMB_vals, zHD_vals)

        mag_dfs.append(utils.build_magnitude_dataframe(SNIDs_to_run_overlap, z_for_cigale, surveys_to_use, survey_filters_to_use, survey_filters_to_use, survey_mag_columns_to_use, all_run_types[j], tags[optical_ind], diff_zp=zp_diff, diff_zp_survey=zp_diff_survey))
        print(j, time.time() - t_st)
        print(mag_dfs[j])
    print(pd.concat(mag_dfs, ignore_index = True))
    
    fluxes = utils.mags_to_flux(pd.concat(mag_dfs, ignore_index = True), survey_mag_only_columns_to_use)
    
    new_dir_ = photometry_dirs[optical_ind] + save_dirs_CIGALE[0] #for default
    base_dir_ = 'run_pcigale'
    template_dir_ = os.path.join(base_dir_, template_dir_to_use)
    env_name_ = 'hostphot-blast'
    
    utils.save_photometry(new_dir_, base_dir_, template_dir_, env_name_, fluxes, pd.concat(mag_dfs, ignore_index = True), tags[optical_ind])