# 250922 functions for photometry processing (global_photometry.csv => magnitude and flux dataframes)

from astropy.table import Table
import numpy as np
import pandas as pd
import os
import shutil
import subprocess

def build_magnitude_dataframe(snids, redshifts, surveys, survey_filters, survey_filters_flux,
                              magnitude_columns, base_dir, survey_tag,
                              diff_zp=False, diff_zp_survey=None):
    """
    Build a dataframe of host galaxy magnitudes for a given survey setup.
    Optionally apply a zeropoint offset to one survey.
    """

    # Initialize empty dataframe
    df = pd.DataFrame(columns=magnitude_columns)
    df['#id'] = snids
    df['redshift'] = redshifts
    
    num_existing_cols = 2  # #id and redshift

    for i, name in enumerate(snids):
        mag_vals = []

        for j, survey in enumerate(surveys):
            file_name = os.path.join(base_dir, f"{name}/{survey}/global_photometry.csv")
            try:
                phot_file = pd.read_csv(file_name)

                if survey == "LegacySurvey":
                    cols = set(phot_file.columns)
                    is_decal = np.isfinite(phot_file.get("i_flux", np.nan)).any()

                    # Define full 7-filter layout
                    all_filters_to_use = [
                        ("LegacySurvey.DECaLS.g", "g"),
                        ("LegacySurvey.DECaLS.r", "r"),
                        ("LegacySurvey.DECaLS.i", "i"),
                        ("LegacySurvey.DECaLS.z", "z"),
                        ("LegacySurvey.BASS.g", "g"),
                        ("LegacySurvey.BASS.r", "r"),
                        ("LegacySurvey.MzLS.z", "z"),
                    ]

                    vals_for_this_survey = []

                    for colname, flux_col in all_filters_to_use:
                        if is_decal and "DECaLS" in colname:
                            if flux_col in phot_file and f"{flux_col}_err" in phot_file:
                                vals = phot_file[[flux_col, f"{flux_col}_err"]].values
                            else:
                                vals = np.full((1, 2), np.nan)
                        elif not is_decal and any(x in colname for x in ["BASS", "MzLS"]):
                            if flux_col in phot_file and f"{flux_col}_err" in phot_file:
                                vals = phot_file[[flux_col, f"{flux_col}_err"]].values
                            else:
                                vals = np.full((1, 2), np.nan)
                        else:
                            vals = np.full((1, 2), np.nan)
                        vals_for_this_survey.append(vals)

                    vals_for_this_survey = np.vstack(vals_for_this_survey)

                    # Apply diff_zp if LegacySurvey matches diff_zp_survey
                    if diff_zp and survey == diff_zp_survey:
                        vals_for_this_survey[:, 0] += diff_zp  # offset magnitudes

                    mag_vals.append(vals_for_this_survey)

                else:
                    # All other surveys
                    vals_for_this_survey = []
                    for k in range(len(survey_filters[j])):
                        flux_col = survey_filters_flux[j][k]
                        if flux_col in phot_file and f"{flux_col}_err" in phot_file:
                            vals = phot_file[[flux_col, flux_col + "_err"]].values
                        else:
                            vals = np.full((1, 2), np.nan)
                        vals_for_this_survey.append(vals)

                    vals_for_this_survey = np.vstack(vals_for_this_survey)

                    # Apply diff_zp offset if requested for this survey
                    if diff_zp and survey == diff_zp_survey:
                        vals_for_this_survey[:, 0] += diff_zp  # offset magnitudes only

                    mag_vals.append(vals_for_this_survey)

            except FileNotFoundError:
                nan_block = np.full((len(survey_filters[j]), 2), np.nan)
                mag_vals.append(nan_block)

        # Flatten and insert values into dataframe
        if mag_vals:
            flat_mag_vals = np.vstack(mag_vals)
            df.iloc[i, num_existing_cols:num_existing_cols + flat_mag_vals.size] = flat_mag_vals.flatten()

    return df


# def build_magnitude_dataframe(snids, redshifts, surveys, survey_filters, survey_filters_flux,
#                               magnitude_columns, base_dir, survey_tag):
#     """
#     Build a dataframe of host galaxy magnitudes for a given survey setup.
    
#     Parameters
#     ----------
#     snids : array-like
#         List of SNIDs.
#     redshifts : array-like
#         Corresponding redshifts.
#     surveys : list of str
#         Names of surveys (e.g. ['PanSTARRS', 'GALEX', '2MASS']).
#     survey_filters : list of list
#         Filters per survey (e.g. [['g','r','i','z','y'], ['NUV'], ['J','H','Ks']]).
#     survey_filters_flux : list of list
#         Flux column names per survey (same shape as `survey_filters`).
#     magnitude_columns : list
#         Final dataframe column names.
#     base_dir : str
#         Path to directory where images/photometry are stored.
#     survey_tag : str
#         Subdirectory naming convention for the survey (e.g. "images_Pantheon+_low-z_images_PanSTARRS").
    
#     Returns
#     -------
#     df : pd.DataFrame
#         DataFrame filled with magnitudes and errors.
#     """
    
#     # Initialize empty dataframe
#     df = pd.DataFrame(columns=magnitude_columns)
#     df['#id'] = snids
#     df['redshift'] = redshifts
    
#     num_existing_cols = 2  # #id and redshift

#     for i, name in enumerate(snids):
#         mag_vals = []
    
#         for j, survey in enumerate(surveys):
#             file_name = os.path.join(base_dir, f"{name}/{survey}/global_photometry.csv")
#             try:
#                 phot_file = pd.read_csv(file_name)
    
#                 if survey == "LegacySurvey":
#                     cols = set(phot_file.columns)
                
#                     is_decal = np.isfinite(phot_file.get("i_flux", np.nan)).any()
                
#                     # Define full 7-filter layout
#                     all_filters_to_use = [
#                         ("LegacySurvey.DECaLS.g", "g"),
#                         ("LegacySurvey.DECaLS.r", "r"),
#                         ("LegacySurvey.DECaLS.i", "i"),
#                         ("LegacySurvey.DECaLS.z", "z"),
#                         ("LegacySurvey.BASS.g", "g"),
#                         ("LegacySurvey.BASS.r", "r"),
#                         ("LegacySurvey.MzLS.z", "z"),
#                     ]
                
#                     vals_for_this_survey = []
                
#                     for colname, flux_col in all_filters_to_use:
#                         if is_decal and "DECaLS" in colname:
#                             # Fill DECaLS values
#                             if flux_col in phot_file and f"{flux_col}_err" in phot_file:
#                                 vals = phot_file[[flux_col, f"{flux_col}_err"]].values
#                             else:
#                                 vals = np.full((1, 2), np.nan)
#                         elif not is_decal and any(x in colname for x in ["BASS", "MzLS"]):
#                             # Fill BASS/MzLS values
#                             if flux_col in phot_file and f"{flux_col}_err" in phot_file:
#                                 vals = phot_file[[flux_col, f"{flux_col}_err"]].values
#                             else:
#                                 vals = np.full((1, 2), np.nan)
#                         else:
#                             # For the inactive branch → NaN pad
#                             vals = np.full((1, 2), np.nan)
                
#                         vals_for_this_survey.append(vals)
                
#                     mag_vals.append(np.vstack(vals_for_this_survey))
                
#                 # --- NEW LOGIC: decide which filters are valid for LegacySurvey ---
#                 # if survey == "LegacySurvey":
#                 #     cols = set(phot_file.columns)
                
#                 #     if np.isfinite(phot_file.get("i_flux", np.nan)).any():
#                 #         # DECaLS (g, r, i, z)
#                 #         filters_to_use = [
#                 #             ("LegacySurvey.DECaLS.g", "g"),
#                 #             ("LegacySurvey.DECaLS.r", "r"),
#                 #             ("LegacySurvey.DECaLS.i", "i"),
#                 #             ("LegacySurvey.DECaLS.z", "z"),
#                 #         ]
#                 #     else:
#                 #         # BASS+MzLS (g, r, z)
#                 #         filters_to_use = [
#                 #             ("LegacySurvey.BASS.g", "g"),
#                 #             ("LegacySurvey.BASS.r", "r"),
#                 #             ("LegacySurvey.MzLS.z", "z"),
#                 #         ]
                
#                 #     vals_for_this_survey = []
#                 #     for colname, flux_col in filters_to_use:
#                 #         if flux_col in phot_file and f"{flux_col}_err" in phot_file:
#                 #             vals = phot_file[[flux_col, f"{flux_col}_err"]].values
#                 #         else:
#                 #             vals = np.full((1, 2), np.nan)
#                 #         vals_for_this_survey.append(vals)
                
#                 #     mag_vals.append(np.vstack(vals_for_this_survey))

#                 else:
#                     # All other surveys: fall back to provided survey_filters_flux[j]
#                     for k in range(len(survey_filters[j])):
#                         flux_col = survey_filters_flux[j][k]
#                         #print(survey_filters[j], flux_col)
#                         vals = phot_file[[flux_col, flux_col + "_err"]].values
#                         #print(vals)
#                         mag_vals.append(vals)
    
#             except FileNotFoundError:
#                 #print("not found")
#                 nan_block = np.full((len(survey_filters[j]), 2), np.nan)
#                 mag_vals.append(nan_block)
    
        
#         # Flatten and insert values into dataframe
#         if mag_vals:
#             flat_mag_vals = np.vstack(mag_vals)
#             #print(flat_mag_vals)
#             df.iloc[i, num_existing_cols:num_existing_cols + flat_mag_vals.size] = flat_mag_vals.flatten()
    
#     return df

delta_m_dict = {'2mass.J': 0.91, '2mass.H': 1.39, '2mass.Ks': 1.85, 'wise.W1': 2.699, 'wise.W2': 3.339, 'wise.W3': 5.174, 'wise.W4': 6.620}

                # if survey == "LegacySurvey":
                #     cols = set(phot_file.columns)
                
                #     if np.isfinite(phot_file["i_flux"]).any():
                #         # DECaLS (g, r, i, z all meaningful)
                #         filters_to_use = {
                #             "LegacySurvey.DECaLS.g": ("g", "g_err"),
                #             "LegacySurvey.DECaLS.r": ("r", "r_err"),
                #             "LegacySurvey.DECaLS.i": ("i", "i_err"),
                #             "LegacySurvey.DECaLS.z": ("z", "z_err"),
                #         }
                #     else:
                #         # BASS+MzLS (only g, r, z meaningful → mapped differently)
                #         filters_to_use = {
                #             "LegacySurvey.BASS.g": ("g", "g_err"),
                #             "LegacySurvey.BASS.r": ("r", "r_err"),
                #             "LegacySurvey.MzLS.z": ("z", "z_err"),
                #         }
                #     # else:
                #     #     filters_to_use = {}
                
                #     # Fill values into the dataframe
                #     for colname, (flux_col, err_col) in filters_to_use.items():
                #         if flux_col in phot_file and err_col in phot_file:
                #             flux_val, err_val = phot_file[[flux_col, err_col]].values[0]
                #             df.loc[i, colname] = flux_val
                #             df.loc[i, colname + "_err"] = err_val

    # for i, name in enumerate(snids):
    #     mag_vals = []
    #     this_dec = decs[i]   # grab declination for this SN
    
    #     for j, survey in enumerate(surveys):
    #         file_name = os.path.join(base_dir, f"{name}/{survey}/global_photometry.csv")
    
    #         try:
    #             phot_file = pd.read_csv(file_name)
    
    #             for k in range(len(survey_filters[j])):
    #                 filt = survey_filters[j][k]
    #                 flux_col = survey_filters_flux[j][k]
    
    #                 # Skip DECaLS columns if DEC ≥ 32
    #                 if survey == "LegacySurvey" and "DECALS" in magnitude_columns and this_dec >= 32:
    #                     if "DECALS" in magnitude_columns[num_existing_cols + 2*k]:
    #                         continue
    
    #                 vals = phot_file[[flux_col, flux_col + '_err']].values
    #                 mag_vals.append(vals)
    
    #         except FileNotFoundError:
    #             nan_block = np.full((len(survey_filters[j]), 2), np.nan)
    #             mag_vals.append(nan_block)    
    
    # for i, name in enumerate(snids):
    #     #print(i)
    #     mag_vals = []
        
    #     for j, survey in enumerate(surveys):
    #         file_name = os.path.join(base_dir, f"{name}/{survey}/global_photometry.csv")
            
    #         try:
    #             phot_file = pd.read_csv(file_name)
    #             for k in range(len(survey_filters[j])):
    #                 vals = phot_file[[survey_filters_flux[j][k], survey_filters_flux[j][k] + '_err']].values
    #                 mag_vals.append(vals)
    #         except FileNotFoundError:
    #             # fill with NaNs for missing filters
    #             nan_block = np.full((len(survey_filters[j]), 2), np.nan)
    #             mag_vals.append(nan_block)


def mags_to_flux(df, magnitude_only_columns, delta_m_dict=delta_m_dict):
    """
    Convert magnitudes + errors in a dataframe to fluxes (mJy) + flux errors.

    Parameters
    ----------
    df : pd.DataFrame
        Input dataframe with magnitude and error columns.
    magnitude_only_columns : list
        List of magnitude column names (without _err).
    delta_m_dict : dict, optional
        Dictionary of Vega→AB corrections. Keys = column names, values = delta_m.
    
    Returns
    -------
    df_out : pd.DataFrame
        DataFrame with flux + flux_err columns appended, and cleaned.
    """

    df_out = df.copy()

    # Apply Vega → AB correction
    if delta_m_dict is not None:
        for col, delta in delta_m_dict.items():
            if col in df_out.columns:
                df_out[col] = df_out[col] + delta

    # Magnitude errors
    phot_err = df_out[[col + "_err" for col in magnitude_only_columns if col + "_err" in df_out.columns]]

    # Magnitudes
    mags = df_out[magnitude_only_columns]

    # Convert mags → flux (mJy)
    flux = 10**(-0.4 * (mags - 8.9)) * 1000

    # Flux errors (propagation)
    flux_err = np.abs(flux.values * 0.4 * np.log(10) * phot_err.values)

    # Build flux error dataframe
    flux_err_df = pd.DataFrame(
        flux_err, 
        columns=[col + "_err" for col in magnitude_only_columns], 
        index=df_out.index
    )

    # Append back
    df_out[magnitude_only_columns] = flux
    df_out[[col + "_err" for col in magnitude_only_columns]] = flux_err_df

    # Clean up NaN/inf
    df_out = df_out.replace([0.0, np.nan, np.inf, -np.inf], np.nan)

    # Ensure consistency: if mag is -99, set err = -99
    for mag_col in magnitude_only_columns:
        err_col = mag_col + "_err"
        if mag_col in df_out.columns and err_col in df_out.columns:
            df_out.loc[df_out[mag_col] == np.nan, err_col] = np.nan

    return df_out


# === User Inputs ===

def save_photometry(new_dir, base_dir, template_dir, env_name, fluxes, mags, desired_phot_name = '_'):

    # Example DataFrame (replace with your real LS_fluxes DataFrame)
    # LS_fluxes = pd.read_csv('your_flux_file.csv')
    
    # === Step 1: Create directory ===
    target_dir = os.path.join(base_dir, new_dir)
    os.makedirs(target_dir, exist_ok=True)
    print(f"✅ Directory created or already exists: {target_dir}")
    
    # === Step 2: Save flux file ===
    flux_path = os.path.join(target_dir, '%s_fluxes.in' %desired_phot_name)
    fluxes.to_csv(flux_path, index=False, sep=' ', na_rep="nan")
    mags_path = os.path.join(target_dir, '%s_mags.csv' %desired_phot_name)
    mags.to_csv(mags_path, index=False, sep=' ', na_rep="nan")

    print(f"✅ Saved flux file to {flux_path}")
    
    # === Step 3: Copy template files ===
    for filename in os.listdir(template_dir):
        if filename.startswith("pcigale") and filename.endswith((".ini", ".spec")):
            shutil.copy(os.path.join(template_dir, filename), target_dir)
            print(f"📄 Copied {filename}")
            
    # === Step 3.5: Update pcigale.ini to use correct data file ===
    ini_path = os.path.join(target_dir, "pcigale.ini")
    if os.path.exists(ini_path):
        with open(ini_path, "r") as f:
            lines = f.readlines()
        with open(ini_path, "w") as f:
            for line in lines:
                if line.strip().startswith("data_file"):
                    f.write(f"data_file = {desired_phot_name}_fluxes.in\n")
                else:
                    f.write(line)
        print(f"🛠️ Updated 'data_file' line in {ini_path}")
    else:
        print("⚠️ Warning: pcigale.ini not found — skipping update.")

# === User Inputs ===

def save_photometry_and_run_CIGALE(new_dir, base_dir, template_dir, env_name, fluxes, mags, desired_phot_name = '_'):

    # Example DataFrame (replace with your real LS_fluxes DataFrame)
    # LS_fluxes = pd.read_csv('your_flux_file.csv')
    
    # === Step 1: Create directory ===
    target_dir = os.path.join(base_dir, new_dir)
    os.makedirs(target_dir, exist_ok=True)
    print(f"✅ Directory created or already exists: {target_dir}")
    
    # === Step 2: Save flux file ===
    flux_path = os.path.join(target_dir, '%s_fluxes.in' %desired_phot_name)
    fluxes.to_csv(flux_path, index=False, sep=' ', na_rep="nan")
    mags_path = os.path.join(target_dir, '%s_mags.csv' %desired_phot_name)
    mags.to_csv(mags_path, index=False, sep=' ', na_rep="nan")

    print(f"✅ Saved flux file to {flux_path}")
    
    # === Step 3: Copy template files ===
    for filename in os.listdir(template_dir):
        if filename.startswith("pcigale") and filename.endswith((".ini", ".spec")):
            shutil.copy(os.path.join(template_dir, filename), target_dir)
            print(f"📄 Copied {filename}")
            
    # === Step 3.5: Update pcigale.ini to use correct data file ===
    ini_path = os.path.join(target_dir, "pcigale.ini")
    if os.path.exists(ini_path):
        with open(ini_path, "r") as f:
            lines = f.readlines()
        with open(ini_path, "w") as f:
            for line in lines:
                if line.strip().startswith("data_file"):
                    f.write(f"data_file = {desired_phot_name}_fluxes.in\n")
                else:
                    f.write(line)
        print(f"🛠️ Updated 'data_file' line in {ini_path}")
    else:
        print("⚠️ Warning: pcigale.ini not found — skipping update.")
    
    # === Step 4: Run CIGALE ===
    # Construct the shell command
    cmd = f"""
    source activate {env_name}
    cd {target_dir}
    pcigale run
    """
    
    # Run the command in bash
    subprocess.run(cmd, shell=True, executable="/bin/bash", check=True)
    print("🚀 CIGALE run complete!")