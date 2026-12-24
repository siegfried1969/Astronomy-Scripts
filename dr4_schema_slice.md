# Gaia DR4 TAP Schema Slice

## `gaiadr4.all_source_astrometry` (96 columns)

| Column | Type | Unit | Description |
| --- | --- | --- | --- |
| `astrometric_chi2_al` | float |  | AL chi-square value |
| `astrometric_duplicate_source_id` | long |  | Duplicate source identifier |
| `astrometric_excess_noise` | float | mas | Rescaled excess noise of the source |
| `astrometric_gof_al` | float |  | Goodness of fit statistic of model wrt along-scan observations |
| `astrometric_matched_transits` | short |  | Matched FOV transits used in the AGIS solution |
| `astrometric_n_good_obs_al` | short |  | Number of good observations in the along-scan (AL) direction |
| `astrometric_n_obs_ac` | short |  | Total number of observations in the across-scan (AC) direction |
| `astrometric_n_obs_al` | short |  | Total number of observations in the along-scan (AL) direction |
| `astrometric_params` | short |  | Bitwise code describing which astrometric parameters are provided |
| `astrometric_primary_flag` | boolean |  | Primary or secondary |
| `astrometric_sigma5d_max` | float | mas | The longest semi-major axis of the 5-d error ellipsoid |
| `astro_pipeline` | short |  | Pipeline module that provided the astrometry for this source |
| `b` | double | deg | Galactic latitude |
| `blended` | short |  | Source update flag indicating use of blended transits |
| `blended_transits` | short |  | Number of transits where this source blended with another source |
| `component_ids` | long |  | Source identifiers for the consolidated components found by SEAPipe |
| `consolidated_num_input_cpts` | short |  | Number of SEAPipe sources forming each of the components reported |
| `dec` | double | deg | Declination |
| `dec_error` | float | mas | Standard error of declination |
| `dec_parallax_corr` | float |  | Correlation between declination and parallax |
| `dec_pmdec_corr` | float |  | Correlation between declination and proper motion in declination |
| `dec_pmra_corr` | float |  | Correlation between declination and proper motion in right ascension |
| `dec_pseudocolour_corr` | float |  | Correlation between declination and pseudocolour |
| `designation` | char |  | Unique source designation (unique across all Data Releases) |
| `duplicated_source` | boolean |  | Source with multiple source identifiers |
| `ecl_lat` | double | deg | Ecliptic latitude |
| `ecl_lon` | double | deg | Ecliptic longitude |
| `healpix29` | long |  | Level 29 HEALPix index for HATS |
| `healpix_id` | char |  | Level 12 HEALPix identification string |
| `in_gaia_source` | boolean |  | Flag indicating presence in the main Gaia source catalogue |
| `ipd_frac_high_gof` | short |  | Percent of successful-IPD windows with only one peak but high GoF |
| `ipd_frac_multi_peak` | short |  | Percent of successful-IPD windows with more than one peak |
| `ipd_frac_odd_win` | short |  | Percent of transits with truncated windows or multiple gate |
| `ipd_gof_harmonic_amplitude` | float |  | Amplitude of the IPD GoF versus position angle of scan |
| `ipd_gof_harmonic_phase` | float | deg | Phase of the IPD GoF versus position angle of scan |
| `l` | double | deg | Galactic longitude |
| `matched_multi_peak_transits` | short |  | Number of transits matched having more than one DIPD peak |
| `matched_semesters` | short |  | Number of semesters having at least one peak matched |
| `matched_transits` | short |  | Number of transits matched to this source |
| `matched_transits_sso` | short |  | Number of transits that are also matched to a Solar System Object |
| `mean_parallax_factor_al` | float |  | Mean Parallax factor AL |
| `nu_eff_used_in_astrometry` | float | um**-1 | Effective wavenumber of the source used in the astrometric solution |
| `num_components` | short |  | The number of consolidated components found by SEAPipe |
| `parallax` | double | mas | Parallax |
| `parallax_error` | float | mas | Standard error of parallax |
| `parallax_over_error` | float |  | Parallax divided by its standard error |
| `parallax_pmdec_corr` | float |  | Correlation between parallax and proper motion in declination |
| `parallax_pmra_corr` | float |  | Correlation between parallax and proper motion in right ascension |
| `parallax_pseudocolour_corr` | float |  | Correlation between parallax and pseudocolour |
| `pm` | float | mas.yr**-1 | Total proper motion |
| `pmdec` | double | mas.yr**-1 | Proper motion in declination direction |
| `pmdec_error` | float | mas.yr**-1 | Standard error of proper motion in declination direction |
| `pmdec_pseudocolour_corr` | float |  | Correlation between proper motion in declination and pseudocolour |
| `pmra` | double | mas.yr**-1 | Proper motion in right ascension direction |
| `pmra_error` | float | mas.yr**-1 | Standard error of proper motion in right ascension direction |
| `pmra_pmdec_corr` | float |  | Correlation between proper motion in RA and proper motion in Dec |
| `pmra_pseudocolour_corr` | float |  | Correlation between proper motion in right asension and pseudocolour |
| `pseudocolour` | float | um**-1 | Astrometrically estimated pseudocolour of the source |
| `pseudocolour_error` | float | um**-1 | Standard error of the pseudocolour of the source |
| `quality_flag` | short |  | Bitwise code indicating the quality of the astrometry of this source |
| `ra` | double | deg | Right ascension |
| `ra_dec_corr` | float |  | Correlation between right ascension and declination |
| `ra_error` | float | mas | Standard error of right ascension |
| `random_index_as` | long |  | Random index for use when selecting subsets |
| `ra_parallax_corr` | float |  | Correlation between right ascension and parallax |
| `ra_pmdec_corr` | float |  | Correlation between right ascension and proper motion in declination |
| `ra_pmra_corr` | float |  | Correlation between RA and proper motion in RA |
| `ra_pseudocolour_corr` | float |  | Correlation between right ascension and pseudocolour |
| `raw_g_mean_mag` | float | mag | Approximate G magnitude |
| `ref_epoch` | double | yr | Reference epoch |
| `ruwe` | float |  | Renormalised unit weight error |
| `rv_used_in_astrometry` | float | km.s**-1 | Assumed radial velocity used in the astrometric solution |
| `scan_direction_mean_k1` | float | deg | Mean position angle of scan directions across the source |
| `scan_direction_mean_k2` | float | deg | Mean position angle of scan directions across the source |
| `scan_direction_mean_k3` | float | deg | Mean position angle of scan directions across the source |
| `scan_direction_mean_k4` | float | deg | Mean position angle of scan directions across the source |
| `scan_direction_strength_k1` | float |  | Degree of concentration of scan directions across the source |
| `scan_direction_strength_k2` | float |  | Degree of concentration of scan directions across the source |
| `scan_direction_strength_k3` | float |  | Degree of concentration of scan directions across the source |
| `scan_direction_strength_k4` | float |  | Degree of concentration of scan directions across the source |
| `sea_env_flag` | short |  | Flag indicating the nature of the source environment |
| `sea_max_gap` | float | deg | Maximum angular gap between useable transits of SEAPipe |
| `sea_num_components` | int |  | Number of components for which parameters are provided |
| `sea_num_detections` | int |  | Number of components found by the image segregation |
| `sea_num_transits` | int |  | Number of transits which were useable by SEAPipe |
| `sea_power_fraction` | float |  | Fraction of the larger aperture above detection threshold in SEAPipe |
| `sea_power_ratio` | float |  | Ratio between the flux levels measured in two apertures by SEAPipe |
| `solution_id` | long |  | Solution Identifier |
| `source_id` | long |  | Source Identifier |
| `source_ids_sharing_transits` | long |  | Source identifier related to this one in data processing |
| `spurious_class` | short |  | Bitwise code indicating the spurious category for this source |
| `tentative_parallax_bias` | double | mas | Parallax bias correction |
| `unreliable_astrometry` | boolean |  | Unreliable AGIS astrometry |
| `verified_transits` | short |  | Number of processable transits matched to this source |
| `visibility_periods_used` | short |  | Number of visibility periods used in Astrometric solution |
| `which_matched_semesters` | int |  | Bitwise info on which semesters have at least one matched peak |

## `gaiadr4.all_source_flags` (35 columns)

| Column | Type | Unit | Description |
| --- | --- | --- | --- |
| `designation` | char |  | Unique source designation (unique across all Data Releases) |
| `has_all_source_rvs_rv` | boolean |  | Flag indicating the availability of mean RV obtained from RVS |
| `has_all_source_rvs_vbroad` | boolean |  | Flag indicating the availability of mean vbroad obtained from RVS |
| `has_epoch_astrometry` | boolean |  | Flag indicating the availability of epoch astrometry |
| `has_epoch_image` | boolean |  | Flag indicating the availability of epoch images |
| `has_epoch_photometry` | boolean |  | Flag indicating the availability of epoch photometry |
| `has_epoch_rv` | boolean |  | Flag indicating the availability of epoch radial velocity |
| `has_epoch_rvs` | short |  | Flag indicating the availability of epoch RVS spectrum |
| `has_epoch_xp` | boolean |  | Flag indicating the availability of epoch BP/RP spectrum |
| `has_mcmc_gspphot` | boolean |  | Flag indicating the availability of GSP-Phot MCMC samples |
| `has_residual_image` | boolean |  | Flag indicating presence of reconstructed 2d image data |
| `has_rvs` | short |  | Flag indicating the availability of mean RVS spectrum |
| `has_xp` | boolean |  | Flag indicating the availability of mean BP/RP spectrum |
| `in_ap_chem` | boolean |  | Flag indicating the availability of chemo astrophysical parameters |
| `in_ap_class` | boolean |  | Flag for class astrophysical parameters from a Gaia-only processing |
| `in_ap_class_ir` | boolean |  | Flag for class astrophysical parameters from a Gaia+IR processing |
| `in_ap_emission` | boolean |  | Flag for emission star astrophysical parameters |
| `in_ap_hot` | boolean |  | Flag for hot star astrophysical parameters |
| `in_ap_rvs` | boolean |  | Flag indicating the availability of RVS astrophysical parameters |
| `in_ap_rvs_epoch` | boolean |  | Flag for RVS epoch astrophysical parameters |
| `in_ap_xp` | boolean |  | Flag indicating the availability of XP astrophysical parameters |
| `in_ap_xp_epoch` | boolean |  | Flag for XP epoch astrophysical parameters |
| `in_ap_xp_supp` | boolean |  | Flag for supplementary astrophysical parameters |
| `in_gaia_source` | boolean |  | Flag indicating presence in the main Gaia source catalogue |
| `in_galaxy_candidates` | boolean |  | Flag indicating presence in the galaxy candidates table |
| `in_qso_candidates` | boolean |  | Flag indicating presence in the QSO candidates table |
| `lens_num_components` | int |  | Number of components found in the lens candidates table |
| `non_single_star` | short |  | Flag indicating presence in the various Non-Single Star tables |
| `phot_variable_best_class` | char |  | Photometric best variability class |
| `phot_variable_flag` | char |  | Photometric variability flag |
| `phot_variable_score` | float |  | Photometric variability score between 0 and 1 |
| `random_index_as` | long |  | Random index for use when selecting subsets |
| `sea_env_flag` | short |  | Flag indicating the nature of the source environment |
| `solution_id` | long |  | Solution Identifier |
| `source_id` | long |  | Source Identifier |

## `gaiadr4.gaia_source` (123 columns)

| Column | Type | Unit | Description |
| --- | --- | --- | --- |
| `ag` | float | mag | Extinction in G band |
| `ap_origin` | char |  | Origin of effective temperature, surface gravity, and metallicity |
| `astrometric_chi2_al` | float |  | AL chi-square value |
| `astrometric_excess_noise` | float | mas | Rescaled Excess noise of the source |
| `astrometric_gof_al` | float |  | Goodness of fit statistic of model wrt along-scan observations |
| `astrometric_matched_transits` | short |  | Matched FOV transits used in the AGIS solution |
| `astrometric_n_good_obs_al` | short |  | Number of good observations in the along-scan (AL) direction |
| `astrometric_n_obs_ac` | short |  | Total number of observations in the across-scan (AC) direction |
| `astrometric_n_obs_al` | short |  | Total number of observations in the along-scan (AL) direction |
| `astrometric_params` | short |  | Bitwise code describing which astrometric parameters are provided |
| `astrometric_primary_flag` | boolean |  | Primary or secondary |
| `astrometric_sigma5d_max` | float | mas | The longest semi-major axis of the 5-d error ellipsoid |
| `astrometry_origin` | char |  | Flag indicating which module provided the astrometry for this source |
| `b` | double | deg | Galactic latitude |
| `blended` | short |  | Source update flag indicating use of blended transits |
| `bp_rp` | float | mag | BP - RP colour |
| `classprob_dsc_combmod_galaxy` | float |  | Probability from DSC-Combmod of being a galaxy |
| `classprob_dsc_combmod_quasar` | float |  | Probability from DSC-Combmod of being a quasar |
| `classprob_dsc_combmod_star` | float |  | Probability from DSC-Combmod of being a single star |
| `colour_origin` | char |  | Flag indicating which module provided the XP photometry |
| `dec` | double | deg | Declination |
| `dec_error` | float | mas | Standard error of declination |
| `dec_parallax_corr` | float |  | Correlation between declination and parallax |
| `dec_pmdec_corr` | float |  | Correlation between declination and proper motion in declination |
| `dec_pmra_corr` | float |  | Correlation between declination and proper motion in right ascension |
| `dec_pseudocolour_corr` | float |  | Correlation between declination and pseudocolour |
| `designation` | char |  | Unique source designation (unique across all Data Releases) |
| `distance_gspphot` | float | pc | Distance from GSP-Phot Aeneas best library using BP/RP spectra |
| `ebpminrp` | float | mag | Reddening in BP minus RP colour |
| `ecl_lat` | double | deg | Ecliptic latitude |
| `ecl_lon` | double | deg | Ecliptic longitude |
| `external_apparent_grvs` | float | mag | Apparent Grvs obtained from non-RVS data |
| `external_apparent_grvs_origin` | short |  | Origin of external apparent Grvs |
| `extinction_origin` | char |  | Origin of extinction in G band and reddening |
| `fraction_double_lined` | float |  | Ratio of occurrences of multiple components in radial velocity |
| `fraction_emission_lines` | float |  | ratio of occurrences of emission lines |
| `g_photometry_origin` | char |  | Flag indicating which module provided the G photometry |
| `grvs_mag` | float | mag | Integrated Grvs magnitude |
| `grvs_mag_error` | float | mag | Grvs magnitude uncertainty |
| `grvs_mag_invalid_reason` | short |  | The reason why Grvs magnitude is set as invalid |
| `grvs_mag_nb_transits` | short |  | Number of transits used to compute Grvs |
| `has_systemic_rv` | boolean |  | Indicates whether the source has a systemic radial velocity |
| `healpix29` | long |  | Level 29 HEALPix index for HATS |
| `healpix_id` | char |  | Level 12 HEALPix identification string |
| `ipd_frac_high_gof` | short |  | Percent of successful-IPD windows with only one peak but high GoF |
| `ipd_frac_multi_peak` | short |  | Percent of successful-IPD windows with more than one peak |
| `ipd_frac_odd_win` | short |  | Percent of transits with truncated windows or multiple gate |
| `ipd_gof_harmonic_amplitude` | float |  | Amplitude of the IPD GoF versus position angle of scan |
| `ipd_gof_harmonic_phase` | float | deg | Phase of the IPD GoF versus position angle of scan |
| `l` | double | deg | Galactic longitude |
| `logg` | float | log(cm.s**-2) | Stellar surface gravity |
| `mh` | float | 'dex' | Stellar metallicity |
| `nu_eff_used_in_astrometry` | float | um**-1 | Effective wavenumber of the source used in the astrometric solution |
| `parallax` | double | mas | Parallax |
| `parallax_error` | float | mas | Standard error of parallax |
| `parallax_over_error` | float |  | Parallax divided by its standard error |
| `parallax_pmdec_corr` | float |  | Correlation between parallax and proper motion in declination |
| `parallax_pmra_corr` | float |  | Correlation between parallax and proper motion in right ascension |
| `parallax_pseudocolour_corr` | float |  | Correlation between parallax and pseudocolour |
| `phot_bp_mean_flux` | double | 'electron'.s**-1 | Integrated BP mean flux |
| `phot_bp_mean_flux_error` | float | 'electron'.s**-1 | Error on the integrated BP mean flux |
| `phot_bp_mean_flux_over_error` | float |  | Integrated BP mean flux divided by its error |
| `phot_bp_mean_mag` | float | mag | Integrated BP mean magnitude |
| `phot_bp_n_obs` | short |  | Number of observations contributing to BP photometry |
| `phot_g_mean_flux` | double | 'electron'.s**-1 | G-band mean flux |
| `phot_g_mean_flux_error` | float | 'electron'.s**-1 | Error on G-band mean flux |
| `phot_g_mean_flux_over_error` | float |  | G-band mean flux divided by its error |
| `phot_g_mean_mag` | float | mag | G-band mean magnitude |
| `phot_g_n_obs` | short |  | Number of observations contributing to G photometry |
| `phot_proc_flag` | short |  | Source-level processing information for photometry |
| `phot_rp_mean_flux` | double | 'electron'.s**-1 | Integrated RP mean flux |
| `phot_rp_mean_flux_error` | float | 'electron'.s**-1 | Error on the integrated RP mean flux |
| `phot_rp_mean_flux_over_error` | float |  | Integrated RP mean flux divided by its error |
| `phot_rp_mean_mag` | float | mag | Integrated RP mean magnitude |
| `phot_rp_n_obs` | short |  | Number of observations contributing to RP photometry |
| `phot_variable_best_class` | char |  | Photometric best variability class |
| `phot_variable_flag` | char |  | Photometric variability flag |
| `phot_variable_score` | float |  | Photometric variability score between 0 and 1 |
| `pm` | float | mas.yr**-1 | Total proper motion |
| `pmdec` | double | mas.yr**-1 | Proper motion in declination direction |
| `pmdec_error` | float | mas.yr**-1 | Standard error of proper motion in declination direction |
| `pmdec_pseudocolour_corr` | float |  | Correlation between proper motion in declination and pseudocolour |
| `pmra` | double | mas.yr**-1 | Proper motion in right ascension direction |
| `pmra_error` | float | mas.yr**-1 | Standard error of proper motion in right ascension direction |
| `pmra_pmdec_corr` | float |  | Correlation between proper motion in RA and proper motion in Dec |
| `pmra_pseudocolour_corr` | float |  | Correlation between proper motion in right asension and pseudocolour |
| `pseudocolour` | float | um**-1 | Astrometrically estimated pseudocolour of the source |
| `pseudocolour_error` | float | um**-1 | Standard error of the pseudocolour of the source |
| `ra` | double | deg | Right ascension |
| `ra_dec_corr` | float |  | Correlation between right ascension and declination |
| `radial_velocity` | float | km.s**-1 | Radial velocity |
| `radial_velocity_error` | float | km.s**-1 | Radial velocity error |
| `radial_velocity_origin` | char |  | Flag indicating which module provided the radial velocity |
| `ra_error` | float | mas | Standard error of right ascension |
| `random_index` | long |  | Random index for use when selecting subsets |
| `ra_parallax_corr` | float |  | Correlation between right ascension and parallax |
| `ra_pmdec_corr` | float |  | Correlation between right ascension and proper motion in declination |
| `ra_pmra_corr` | float |  | Correlation between RA and proper motion in RA |
| `ra_pseudocolour_corr` | float |  | Correlation between right ascension and pseudocolour |
| `ref_epoch` | double | yr | Reference epoch |
| `ruwe` | float |  | Renormalised unit weight error |
| `rv_assumed_sb2` | boolean |  | the star is assumed to be an SB2 |
| `rv_expected_sig_to_noise` | float |  | Expected signal to noise in the spectrum used for radial velocity |
| `rv_invalid_reason` | long |  | The reason why the radial velocity is set as invalid |
| `rv_nb_transits` | short |  | Number of transits used to compute the radial velocity |
| `rv_renormalised_gof` | float |  | Radial velocity renormalised goodness of fit |
| `rv_single_outlier_probability` | float |  | Probability for radial velocity to be an outlier |
| `rvs_spec_sig_to_noise` | float |  | Signal to noise ratio in the mean RVS spectrum |
| `rv_used_in_astrometry` | float | km.s**-1 | Assumed radial velocity used in the astrometric solution |
| `solution_id` | long |  | Solution Identifier |
| `source_id` | long |  | Unique source identifier (unique within a particular Data Release) |
| `teff` | float | K | Stellar effective temperature |
| `tentative_parallax_bias` | double | mas | Parallax bias correction |
| `unreliable_astrometry` | boolean |  | Unreliable AGIS astrometry |
| `unreliable_g_photometry` | boolean |  | Unreliable G-band mean flux |
| `vbroad` | float | km.s**-1 | Spectral line broadening parameter |
| `vbroad_error` | float | km.s**-1 | Uncertainty on the spectral line broadening |
| `vbroad_invalid_reason` | short |  | The reason why vbroad is set as invalid |
| `vbroad_nb_transits` | short |  | Number of transits used to compute vbroad |
| `vbroad_origin` | char |  | Flag indicating which module provided the vbroad for this source |
| `visibility_periods_used` | short |  | Number of visibility periods used in Astrometric solution |
| `winning_source_id_astro` | long |  | Identifier of the source that provided the astrometry |
| `winning_source_id_phot` | long |  | Identifier of the source that provided the G-band photometry |

## `gaiadr4.nss_acceleration_astro` (62 columns)

| Column | Type | Unit | Description |
| --- | --- | --- | --- |
| `acceleration_dec` | double | mas.yr**-2 | Acceleration in DEC |
| `acceleration_dec_error` | float | mas.yr**-2 | Standard error of Acceleration in DEC |
| `acceleration_ra` | double | mas.yr**-2 | Acceleration in RA |
| `acceleration_ra_error` | float | mas.yr**-2 | Standard error of Acceleration in RA |
| `acceleration_rho` | double |  | Coefficient relating, at catalogue epoch, the radius vector to the acceleration |
| `acceleration_rho_error` | float |  | Standard error of the coefficient relating, at catalogue epoch, the radius vector to the acceleration |
| `astrometric_chi2_al` | float |  | AL chi-square value |
| `astrometric_excess_noise` | float | mas | Rescaled Excess noise of the source |
| `astrometric_jitter` | float | mas | Uncorrelated astrometric jitter term |
| `astrometric_n_good_obs_al` | int |  | Total astrometric CCD observations in AL actually used |
| `astrometric_n_obs_al` | int |  | Total astrometric CCD observations in AL considered |
| `astrometric_sigma5d_max` | float |  | The longest semi-major axis of the 5-d error ellipsoid |
| `blended` | short |  | Source update flag indicating use of blended transits |
| `correlations` | float |  | Vector form of the upper triangle of the correlation matrix |
| `d_dec_var_bary` | double | mas | Offset in DEC of the variable star with respect to the barycentre |
| `d_dec_var_bary_error` | float | mas | Standard error of Offset in DEC of the variable star with respect to the barycentre |
| `dec` | double | deg | Declination |
| `dec_error` | float | mas | Standard error of declination |
| `derivative_acceleration_dec` | double | mas.yr**-3 | Time derivative of the accel. in DEC |
| `derivative_acceleration_dec_error` | float | mas.yr**-3 | Standard error of Time derivative of the acceleration in DEC |
| `derivative_acceleration_dec_var` | double | mas.yr**-3 | Time derivative of the acceleration of the variable star in DEC |
| `derivative_acceleration_dec_var_error` | float | mas.yr**-3 | Standard error of Time derivative of the acceleration of the variable star in DEC |
| `derivative_acceleration_ra` | double | mas.yr**-3 | Time derivative of the accel. in RA |
| `derivative_acceleration_ra_error` | float | mas.yr**-3 | Standard error of Time derivative of the acceleration in RA |
| `derivative_acceleration_ra_var` | double | mas.yr**-3 | Time derivative of the acceleration of the variable star in RA |
| `derivative_acceleration_ra_var_error` | float | mas.yr**-3 | Standard error of Time derivative of the acceleration of the variable star in RA |
| `d_ra_var_bary` | double | mas | Offset in RA of the variable star with respect to the barycentre |
| `d_ra_var_bary_error` | float | mas | Standard error of Offset in RA of the variable star with respect to the barycentre |
| `efficiency` | float |  | Significance of the solution (i.e. how worth keeping a model is) |
| `flags` | long |  | Quality flag for the achieved NSS solution |
| `flux_factor_cms_vim` | double |  | Fcms / <Fg> flux factor |
| `flux_factor_cms_vim_error` | float |  | Standard error of reference flux factor |
| `gof` | float |  | Goodness of fit in the Hipparcos sense |
| `matched_observations_used` | short |  | Matched FOV transits used in the AGIS solution |
| `nu_eff_used_in_astrometry` | float | um**-1 | Effective wavenumber of the source used in the astrometric solution |
| `obj_func_value` | float |  | Value of the objective function at the solution |
| `parallax` | double | mas | Parallax |
| `parallax_error` | float | mas | Standard error of parallax |
| `pmdec` | double | mas.yr**-1 | Proper motion in declination direction |
| `pmdec_error` | float | mas.yr**-1 | Standard error of proper motion in declination direction |
| `pm_dec_var_bary` | double | mas.yr**-1 | Proper motion of the variable star in DEC with respect to the barycentre |
| `pm_dec_var_bary_error` | float | mas.yr**-1 | Standard error of Proper motion of the variable star in DEC with respect to the barycentre |
| `pmra` | double | mas.yr**-1 | Proper motion in right ascension direction |
| `pmra_error` | float | mas.yr**-1 | Standard error of proper motion in right ascension direction |
| `pm_ra_var_bary` | double | mas.yr**-1 | Proper motion of the variable star in RA with respect to the barycentre |
| `pm_ra_var_bary_error` | float | mas.yr**-1 | Standard error of Proper motion of the variable star in RA with respect to the barycentre |
| `pseudocolour` | double | um**-1 | Astrometrically determined pseudo-colour of the source |
| `pseudocolour_error` | float | um**-1 | Standard error of the pseudo-colour of the source |
| `ra` | double | deg | Right ascension |
| `ra_error` | float | mas | Standard error of right ascension |
| `ref_flux_g` | float | k'electron'.s**-1 | Reference flux in the G band |
| `ruwe` | float |  | Renormalised unit weight error |
| `rv_used` | short |  | Availability and use of radial velocity |
| `rv_used_in_astrometry` | float | km.s**-1 | Assumed radial velocity of the source used in the astrometric solution |
| `significance` | float |  | The significance of the solution (i.e. how worth keeping a model is) |
| `solution_id` | long |  | Solution Identifier |
| `solution_type` | char |  | NSS model adopted |
| `source_id` | long |  | Source Identifier |
| `tuwe` | float |  | Transit unit-weight error |
| `tuwe_uncertainty_rescaled` | boolean |  | Have the transit-binned uncertainties been multiplied by the TUWE? |
| `visibility_periods_available` | short |  | Number of visibility periods available |
| `visibility_periods_used` | short |  | Number of visibility periods used |

## `gaiadr4.nss_acceleration_astro_supp` (62 columns)

| Column | Type | Unit | Description |
| --- | --- | --- | --- |
| `acceleration_dec` | double | mas.yr**-2 | Acceleration in DEC |
| `acceleration_dec_error` | float | mas.yr**-2 | Standard error of Acceleration in DEC |
| `acceleration_ra` | double | mas.yr**-2 | Acceleration in RA |
| `acceleration_ra_error` | float | mas.yr**-2 | Standard error of Acceleration in RA |
| `acceleration_rho` | double |  | Coefficient relating, at catalogue epoch, the radius vector to the acceleration |
| `acceleration_rho_error` | float |  | Standard error of the coefficient relating, at catalogue epoch, the radius vector to the acceleration |
| `astrometric_chi2_al` | float |  | AL chi-square value |
| `astrometric_excess_noise` | float | mas | Rescaled Excess noise of the source |
| `astrometric_jitter` | float | mas | Uncorrelated astrometric jitter term |
| `astrometric_n_good_obs_al` | int |  | Total astrometric CCD observations in AL actually used |
| `astrometric_n_obs_al` | int |  | Total astrometric CCD observations in AL considered |
| `astrometric_sigma5d_max` | float |  | The longest semi-major axis of the 5-d error ellipsoid |
| `blended` | short |  | Source update flag indicating use of blended transits |
| `correlations` | float |  | Vector form of the upper triangle of the correlation matrix |
| `d_dec_var_bary` | double | mas | Offset in DEC of the variable star with respect to the barycentre |
| `d_dec_var_bary_error` | float | mas | Standard error of Offset in DEC of the variable star with respect to the barycentre |
| `dec` | double | deg | Declination |
| `dec_error` | float | mas | Standard error of declination |
| `derivative_acceleration_dec` | double | mas.yr**-3 | Time derivative of the accel. in DEC |
| `derivative_acceleration_dec_error` | float | mas.yr**-3 | Standard error of Time derivative of the acceleration in DEC |
| `derivative_acceleration_dec_var` | double | mas.yr**-3 | Time derivative of the acceleration of the variable star in DEC |
| `derivative_acceleration_dec_var_error` | float | mas.yr**-3 | Standard error of Time derivative of the acceleration of the variable star in DEC |
| `derivative_acceleration_ra` | double | mas.yr**-3 | Time derivative of the accel. in RA |
| `derivative_acceleration_ra_error` | float | mas.yr**-3 | Standard error of Time derivative of the acceleration in RA |
| `derivative_acceleration_ra_var` | double | mas.yr**-3 | Time derivative of the acceleration of the variable star in RA |
| `derivative_acceleration_ra_var_error` | float | mas.yr**-3 | Standard error of Time derivative of the acceleration of the variable star in RA |
| `d_ra_var_bary` | double | mas | Offset in RA of the variable star with respect to the barycentre |
| `d_ra_var_bary_error` | float | mas | Standard error of Offset in RA of the variable star with respect to the barycentre |
| `efficiency` | float |  | Significance of the solution (i.e. how worth keeping a model is) |
| `flags` | long |  | Quality flag for the achieved NSS solution |
| `flux_factor_cms_vim` | double |  | Fcms / <Fg> flux factor |
| `flux_factor_cms_vim_error` | float |  | Standard error of reference flux factor |
| `gof` | float |  | Goodness of fit in the Hipparcos sense |
| `matched_observations_used` | short |  | Matched FOV transits used in the AGIS solution |
| `nu_eff_used_in_astrometry` | float | um**-1 | Effective wavenumber of the source used in the astrometric solution |
| `obj_func_value` | float |  | Value of the objective function at the solution |
| `parallax` | double | mas | Parallax |
| `parallax_error` | float | mas | Standard error of parallax |
| `pmdec` | double | mas.yr**-1 | Proper motion in declination direction |
| `pmdec_error` | float | mas.yr**-1 | Standard error of proper motion in declination direction |
| `pm_dec_var_bary` | double | mas.yr**-1 | Proper motion of the variable star in DEC with respect to the barycentre |
| `pm_dec_var_bary_error` | float | mas.yr**-1 | Standard error of Proper motion of the variable star in DEC with respect to the barycentre |
| `pmra` | double | mas.yr**-1 | Proper motion in right ascension direction |
| `pmra_error` | float | mas.yr**-1 | Standard error of proper motion in right ascension direction |
| `pm_ra_var_bary` | double | mas.yr**-1 | Proper motion of the variable star in RA with respect to the barycentre |
| `pm_ra_var_bary_error` | float | mas.yr**-1 | Standard error of Proper motion of the variable star in RA with respect to the barycentre |
| `pseudocolour` | double | um**-1 | Astrometrically determined pseudo-colour of the source |
| `pseudocolour_error` | float | um**-1 | Standard error of the pseudo-colour of the source |
| `ra` | double | deg | Right ascension |
| `ra_error` | float | mas | Standard error of right ascension |
| `ref_flux_g` | float | k'electron'.s**-1 | Reference flux in the G band |
| `ruwe` | float |  | Renormalised unit weight error |
| `rv_used` | short |  | Availability and use of radial velocity |
| `rv_used_in_astrometry` | float | km.s**-1 | Assumed radial velocity of the source used in the astrometric solution |
| `significance` | float |  | The significance of the solution (i.e. how worth keeping a model is) |
| `solution_id` | long |  | Solution Identifier |
| `solution_type` | char |  | NSS model adopted |
| `source_id` | long |  | Source Identifier |
| `tuwe` | float |  | Transit unit-weight error |
| `tuwe_uncertainty_rescaled` | boolean |  | Have the transit-binned uncertainties been multiplied by the TUWE? |
| `visibility_periods_available` | short |  | Number of visibility periods available |
| `visibility_periods_used` | short |  | Number of visibility periods used |

## `gaiadr4.nss_masses` (17 columns)

| Column | Type | Unit | Description |
| --- | --- | --- | --- |
| `combination_method` | char |  | Combination of NSS solutions used |
| `correlations` | float |  | correlations |
| `exoplanet_candidate_hrd_proba` | float |  | Exoplanet candidate mass range probability |
| `flag` | char |  | Flag |
| `fluxratio` | float |  | Flux ratio of the secondary to the primary in the G-band |
| `fluxratio_lower` | float |  | Lower value of the flux ratio |
| `fluxratio_upper` | float |  | Upper value of the flux ratio |
| `lowmass_candidate_hrd_proba` | float |  | Brown dwarf candidate mass limit probability |
| `m1` | float | solMass | Primary mass |
| `m1_lower` | float | solMass | Lower confidence level (16th percentile) of the primary mass |
| `m1_ref` | char |  | Reference for the primary mass |
| `m1_upper` | float | solMass | Upper confidence level (84th percentile) of the primary mass |
| `m2` | float | solMass | Secondary mass |
| `m2_lower` | float | solMass | Lower confidence level (16th percentile) of the secondary mass |
| `m2_upper` | float | solMass | Upper confidence level (84th percentile) of the secondary mass |
| `solution_id` | long |  | Solution Identifier |
| `source_id` | long |  | Unique source identifier |

## `gaiadr4.nss_masses_supp` (17 columns)

| Column | Type | Unit | Description |
| --- | --- | --- | --- |
| `combination_method` | char |  | Combination of NSS solutions used |
| `correlations` | float |  | correlations |
| `exoplanet_candidate_hrd_proba` | float |  | Exoplanet candidate mass range probability |
| `flag` | char |  | Flag |
| `fluxratio` | float |  | Flux ratio of the secondary to the primary in the G-band |
| `fluxratio_lower` | float |  | Lower value of the flux ratio |
| `fluxratio_upper` | float |  | Upper value of the flux ratio |
| `lowmass_candidate_hrd_proba` | float |  | Brown dwarf candidate mass limit probability |
| `m1` | float | solMass | Primary mass |
| `m1_lower` | float | solMass | Lower confidence level (16th percentile) of the primary mass |
| `m1_ref` | char |  | Reference for the primary mass |
| `m1_upper` | float | solMass | Upper confidence level (84th percentile) of the primary mass |
| `m2` | float | solMass | Secondary mass |
| `m2_lower` | float | solMass | Lower confidence level (16th percentile) of the secondary mass |
| `m2_upper` | float | solMass | Upper confidence level (84th percentile) of the secondary mass |
| `solution_id` | long |  | Solution Identifier |
| `source_id` | long |  | Unique source identifier |

## `gaiadr4.nss_multiple_orbits` (121 columns)

| Column | Type | Unit | Description |
| --- | --- | --- | --- |
| `acceleration_dec` | double | mas.yr**-2 | Acceleration in DEC |
| `acceleration_dec_error` | float | mas.yr**-2 | Standard error of Acceleration in DEC |
| `acceleration_ra` | double | mas.yr**-2 | Acceleration in RA |
| `acceleration_ra_error` | float | mas.yr**-2 | Standard error of Acceleration in RA |
| `arg_periastron` | double | deg | Argument of periastron |
| `arg_periastron2` | double | km.s**-1 | Argument of periastron of the outer system |
| `arg_periastron2_error` | float | km.s**-1 | Standard error of Argument of periastron of the outer system |
| `arg_periastron_error` | float | deg | Standard error of Argument of periastron |
| `astrometric_jitter` | float | mas | Uncorrelated astrometric jitter term |
| `astrometric_jitter_error` | float | mas | Astrometric jitter standard error |
| `astrometric_n_good_obs_al` | int |  | Total astrometric CCD observations in AL actually used |
| `astrometric_n_obs_al` | int |  | Total astrometric CCD observations in AL considered |
| `a_thiele_innes` | double | mas | Thiele-Innes element A for the first orbit |
| `a_thiele_innes2` | double | mas | Thiele-Innes element A for the second orbit. |
| `a_thiele_innes2_error` | float | mas | Standard error of Thiele-Innes element A for the second orbit. |
| `a_thiele_innes_error` | float | mas | Standard error of Thiele-Innes element A for the first orbit |
| `bic` | float |  | Bayesian Information Criterion |
| `bit_index` | long |  | Boolean mask for the fields in the correlation matrix |
| `bootstrap_probability` | float |  | Probability of the first period being robust to a bootstrap procedure |
| `bootstrap_probability2` | float |  | Probability of the second period being robust to a bootstrap procedure |
| `b_thiele_innes` | double | mas | Thiele-Innes element B for the first orbit |
| `b_thiele_innes2` | double | mas | Thiele-Innes element B for the second orbit. |
| `b_thiele_innes2_error` | float | mas | Standard error of Thiele-Innes element B for the second orbit. |
| `b_thiele_innes_error` | float | mas | Standard error of Thiele-Innes element B for the first orbit |
| `center_of_mass_velocity` | double | km.s**-1 | The velocity of the centre of mass |
| `center_of_mass_velocity_error` | float | km.s**-1 | Standard error of the velocity of the centre of mass |
| `conf_spectro_period` | double |  | the confidence of the spectro period |
| `correlations` | float |  | Vector form of the upper triangle of the correlation matrix |
| `dec` | double | deg | Declination |
| `dec_error` | float | mas | Standard error of declination |
| `degree_of_trend` | int |  | the degree of the trend |
| `derivative_acceleration_dec` | double | mas.yr**-3 | Time derivative of the accel. in DEC |
| `derivative_acceleration_dec_error` | float | mas.yr**-3 | Standard error of Time derivative of the acceleration in DEC |
| `derivative_acceleration_ra` | double | mas.yr**-3 | Time derivative of the accel. in RA |
| `derivative_acceleration_ra_error` | float | mas.yr**-3 | Standard error of Time derivative of the acceleration in RA |
| `eccentricity` | double |  | Orbital eccentricity for the first orbit. |
| `eccentricity2` | double |  | Orbital eccentricity for the second orbit. |
| `eccentricity2_error` | float |  | Standard error of Orbital eccentricity for the first orbit. |
| `eccentricity_error` | float |  | Standard error of Orbital eccentricity for the first orbit. |
| `efficiency` | float |  | Efficiency of the solution |
| `first_derivative_velocity` | double | km.s**-1.d**-1 | First order derivative of the velocity |
| `first_derivative_velocity_error` | float | km.s**-1.d**-1 | Standard error of First order derivative of the velocity |
| `flags` | long |  | Quality flag for the achieved NSS solution |
| `fourth_derivative_velocity` | double | km.s**-1.d**-4 | Fourth order derivative of the velocity |
| `fourth_derivative_velocity_error` | float | km.s**-1.d**-4 | Standard error of Fourth order derivative of the velocity |
| `f_statistics` | float |  | An F-statistic between the solution chi-square and the variance of Vrads |
| `f_thiele_innes` | double | mas | Thiele-Innes element F for the first orbit |
| `f_thiele_innes2` | double | mas | Thiele-Innes element F for the second orbit. |
| `f_thiele_innes2_error` | float | mas | Standard error of Thiele-Innes element F for the second orbit. |
| `f_thiele_innes_error` | float | mas | Standard error of Thiele-Innes element F for the first orbit |
| `gof` | float |  | goodness of fit in the Hipparcos sense |
| `g_thiele_innes` | double | mas | Thiele-Innes element G for the first orbit |
| `g_thiele_innes2` | double | mas | Thiele-Innes element G for the second orbit. |
| `g_thiele_innes2_error` | float | mas | Standard error of Thiele-Innes element G for the second orbit. |
| `g_thiele_innes_error` | float | mas | Standard error of Thiele-Innes element G for the first orbit |
| `highest_peaks_ratio` | float |  | The ratio of two highest significant peaks in the peridogram |
| `inclination` | double | deg | Orbital inclination for the first orbit |
| `inclination2` | double | deg | Orbital inclination for the second orbit |
| `inclination2_error` | float | deg | Standard error of Orbital inclination or the second orbit |
| `inclination_error` | float | deg | Standard error of Orbital inclination for the first orbit |
| `largest_gap_in_phase` | double |  | the width of the largest gap in the phase |
| `mass_function` | float | solMass | The mass function of the SB1 solution |
| `n_edge_observations` | int |  | The number of observations at the edge |
| `n_significant_periods` | int |  | The number of significant peaks in the peridogram |
| `n_sucessive_empty_bins` | int |  | Split Vrads into bins and count the number of empty bins |
| `obj_func_value` | float |  | value of the objective function at the solution |
| `parallax` | double | mas | Parallax |
| `parallax_error` | float | mas | Standard error of parallax |
| `period` | double | d | Orbital period for the first orbit. |
| `period2` | double | d | Orbital period for the second orbit. |
| `period2_error` | float | d | Standard error of Orbital period for the second orbit. |
| `period_error` | float | d | Standard error of Orbital period for the first orbit. |
| `pmdec` | double | mas.yr**-1 | Proper motion in declination direction |
| `pmdec_error` | float | mas.yr**-1 | Standard error of proper motion in declination direction |
| `pmra` | double | mas.yr**-1 | Proper motion in right ascension direction |
| `pmra_error` | float | mas.yr**-1 | Standard error of proper motion in right ascension direction |
| `pos_ascending_node` | double | deg | Position angle of the ascending node for the first orbit |
| `pos_ascending_node2` | double | deg | Position angle of the ascending node for the second orbit |
| `pos_ascending_node2_error` | float | deg | Standard error of the ascending node for the second orbit |
| `pos_ascending_node_error` | float | deg | Standard error of the ascending node for the first orbit |
| `ra` | double | deg | Right ascension |
| `ra_error` | float | mas | Standard error of right ascension |
| `rv_n_good_obs_primary` | int |  | Total number of radial velocities actually used for the primary |
| `rv_n_good_obs_secondary` | int |  | Total number of radial velocities actually used for the secondary in the case of SB2 |
| `rv_n_obs_primary` | int |  | Total number of radial velocities considered for the primary |
| `rv_n_obs_secondary` | int |  | Total number of radial velocities considered for the secondary in the case of SB2 |
| `rv_used` | short |  | Availability and use of radial velocity |
| `sb2_orth_corr_coeff` | float |  | The orthogonal correlation coefficient V2 vs V1 |
| `second_derivative_velocity` | double | km.s**-1.d**-2 | Second order derivative of the velocity |
| `second_derivative_velocity_error` | float | km.s**-1.d**-2 | Standard error of Second order derivative of the velocity |
| `semi_amplitude_primary` | double | km.s**-1 | The semiamplitude of the radial velocity curve for first component of the inner system |
| `semi_amplitude_primary2` | double | km.s**-1 | The semiamplitude of the radial velocity curve of the outer system |
| `semi_amplitude_primary2_error` | float | km.s**-1 | Standard error of the radial velocity curve of the outer system |
| `semi_amplitude_primary_error` | float | km.s**-1 | Standard error of the semiamplitude of the radial velocity curve for first component of the inner system |
| `semi_amplitude_secondary` | double | km.s**-1 | The semiamplitude of the radial velocity curve for second component of the inner system |
| `semi_amplitude_secondary_error` | float | km.s**-1 | Standard error of the semiamplitude of the radial velocity curve for second component of the inner system |
| `semi_major_axis` | double | mas | Angular semi-major axis of the photocentre for the first orbit |
| `semi_major_axis2` | double | mas | Angular semi-major axis of the photocentre for the second orbit |
| `semi_major_axis2_error` | float | mas | Standard error of Angular semi-major axis of the photocentre for the second orbit |
| `semi_major_axis_error` | float | mas | Standard error of Angular semi-major axis of the photocentre for the first orbit |
| `significance` | float |  | The significance of the solution (i.e. how worth keeping a model is) |
| `solution_id` | long |  | Solution Identifier |
| `solution_type` | char |  | NSS model adopted, see on-line documentation for details |
| `source_id` | long |  | Source Identifier |
| `subtype` | char |  | NSS model sub-type. Bit index as text |
| `third_derivative_velocity` | double | km.s**-1.d**-3 | Third order derivative of the velocity |
| `third_derivative_velocity_error` | float | km.s**-1.d**-3 | Standard error of Third order derivative of the velocity |
| `t_periastron` | double | d | Epoch of periastron passage for the first orbit. |
| `t_periastron2` | double | d | Epoch of periastron passage for the second orbit. |
| `t_periastron2_error` | float | d | Standard error of Epoch of periastron passage for the second orbit. |
| `t_periastron_error` | float | d | Standard error of Epoch of periastron passage for the first orbit. |
| `tuwe` | float |  | Transit unit-weight error |
| `tuwe_uncertainty_rescaled` | boolean |  | Have the transit-binned uncertainties been multiplied by the TUWE? |
| `velocity_scan_angle_cosine1` | double | km.s**-1 | Fitted cosine value of the radial velocity scan angle model |
| `velocity_scan_angle_cosine1_error` | float | km.s**-1 | Standard error of fitted cosine value of the RV scan angle model |
| `velocity_scan_angle_cosine2` | double | km.s**-1 | Fitted cosine value of the radial velocity double scan angle model |
| `velocity_scan_angle_cosine2_error` | float | km.s**-1 | Standard error of fitted cosine value of the RV double scan angle model |
| `velocity_scan_angle_sine1` | double | km.s**-1 | Fitted sine value of the radial velocity scan angle model |
| `velocity_scan_angle_sine1_error` | float | km.s**-1 | Standard error of fitted sine value of the RV scan angle model |
| `velocity_scan_angle_sine2` | double | km.s**-1 | Fitted sine value of the radial velocity double scan angle model |
| `velocity_scan_angle_sine2_error` | float | km.s**-1 | Standard error of fitted sine value of the RV double scan angle model |

## `gaiadr4.nss_multiple_orbits_supp` (121 columns)

| Column | Type | Unit | Description |
| --- | --- | --- | --- |
| `acceleration_dec` | double | mas.yr**-2 | Acceleration in DEC |
| `acceleration_dec_error` | float | mas.yr**-2 | Standard error of Acceleration in DEC |
| `acceleration_ra` | double | mas.yr**-2 | Acceleration in RA |
| `acceleration_ra_error` | float | mas.yr**-2 | Standard error of Acceleration in RA |
| `arg_periastron` | double | deg | Argument of periastron |
| `arg_periastron2` | double | km.s**-1 | Argument of periastron of the outer system |
| `arg_periastron2_error` | float | km.s**-1 | Standard error of Argument of periastron of the outer system |
| `arg_periastron_error` | float | deg | Standard error of Argument of periastron |
| `astrometric_jitter` | float | mas | Uncorrelated astrometric jitter term |
| `astrometric_jitter_error` | float | mas | Astrometric jitter standard error |
| `astrometric_n_good_obs_al` | int |  | Total astrometric CCD observations in AL actually used |
| `astrometric_n_obs_al` | int |  | Total astrometric CCD observations in AL considered |
| `a_thiele_innes` | double | mas | Thiele-Innes element A for the first orbit |
| `a_thiele_innes2` | double | mas | Thiele-Innes element A for the second orbit. |
| `a_thiele_innes2_error` | float | mas | Standard error of Thiele-Innes element A for the second orbit. |
| `a_thiele_innes_error` | float | mas | Standard error of Thiele-Innes element A for the first orbit |
| `bic` | float |  | Bayesian Information Criterion |
| `bit_index` | long |  | Boolean mask for the fields in the correlation matrix |
| `bootstrap_probability` | float |  | Probability of the first period being robust to a bootstrap procedure |
| `bootstrap_probability2` | float |  | Probability of the second period being robust to a bootstrap procedure |
| `b_thiele_innes` | double | mas | Thiele-Innes element B for the first orbit |
| `b_thiele_innes2` | double | mas | Thiele-Innes element B for the second orbit. |
| `b_thiele_innes2_error` | float | mas | Standard error of Thiele-Innes element B for the second orbit. |
| `b_thiele_innes_error` | float | mas | Standard error of Thiele-Innes element B for the first orbit |
| `center_of_mass_velocity` | double | km.s**-1 | The velocity of the centre of mass |
| `center_of_mass_velocity_error` | float | km.s**-1 | Standard error of the velocity of the centre of mass |
| `conf_spectro_period` | double |  | the confidence of the spectro period |
| `correlations` | float |  | Vector form of the upper triangle of the correlation matrix |
| `dec` | double | deg | Declination |
| `dec_error` | float | mas | Standard error of declination |
| `degree_of_trend` | int |  | the degree of the trend |
| `derivative_acceleration_dec` | double | mas.yr**-3 | Time derivative of the accel. in DEC |
| `derivative_acceleration_dec_error` | float | mas.yr**-3 | Standard error of Time derivative of the acceleration in DEC |
| `derivative_acceleration_ra` | double | mas.yr**-3 | Time derivative of the accel. in RA |
| `derivative_acceleration_ra_error` | float | mas.yr**-3 | Standard error of Time derivative of the acceleration in RA |
| `eccentricity` | double |  | Orbital eccentricity for the first orbit. |
| `eccentricity2` | double |  | Orbital eccentricity for the second orbit. |
| `eccentricity2_error` | float |  | Standard error of Orbital eccentricity for the first orbit. |
| `eccentricity_error` | float |  | Standard error of Orbital eccentricity for the first orbit. |
| `efficiency` | float |  | Efficiency of the solution |
| `first_derivative_velocity` | double | km.s**-1.d**-1 | First order derivative of the velocity |
| `first_derivative_velocity_error` | float | km.s**-1.d**-1 | Standard error of First order derivative of the velocity |
| `flags` | long |  | Quality flag for the achieved NSS solution |
| `fourth_derivative_velocity` | double | km.s**-1.d**-4 | Fourth order derivative of the velocity |
| `fourth_derivative_velocity_error` | float | km.s**-1.d**-4 | Standard error of Fourth order derivative of the velocity |
| `f_statistics` | float |  | An F-statistic between the solution chi-square and the variance of Vrads |
| `f_thiele_innes` | double | mas | Thiele-Innes element F for the first orbit |
| `f_thiele_innes2` | double | mas | Thiele-Innes element F for the second orbit. |
| `f_thiele_innes2_error` | float | mas | Standard error of Thiele-Innes element F for the second orbit. |
| `f_thiele_innes_error` | float | mas | Standard error of Thiele-Innes element F for the first orbit |
| `gof` | float |  | goodness of fit in the Hipparcos sense |
| `g_thiele_innes` | double | mas | Thiele-Innes element G for the first orbit |
| `g_thiele_innes2` | double | mas | Thiele-Innes element G for the second orbit. |
| `g_thiele_innes2_error` | float | mas | Standard error of Thiele-Innes element G for the second orbit. |
| `g_thiele_innes_error` | float | mas | Standard error of Thiele-Innes element G for the first orbit |
| `highest_peaks_ratio` | float |  | The ratio of two highest significant peaks in the peridogram |
| `inclination` | double | deg | Orbital inclination for the first orbit |
| `inclination2` | double | deg | Orbital inclination for the second orbit |
| `inclination2_error` | float | deg | Standard error of Orbital inclination or the second orbit |
| `inclination_error` | float | deg | Standard error of Orbital inclination for the first orbit |
| `largest_gap_in_phase` | double |  | the width of the largest gap in the phase |
| `mass_function` | float | solMass | The mass function of the SB1 solution |
| `n_edge_observations` | int |  | The number of observations at the edge |
| `n_significant_periods` | int |  | The number of significant peaks in the peridogram |
| `n_sucessive_empty_bins` | int |  | Split Vrads into bins and count the number of empty bins |
| `obj_func_value` | float |  | value of the objective function at the solution |
| `parallax` | double | mas | Parallax |
| `parallax_error` | float | mas | Standard error of parallax |
| `period` | double | d | Orbital period for the first orbit. |
| `period2` | double | d | Orbital period for the second orbit. |
| `period2_error` | float | d | Standard error of Orbital period for the second orbit. |
| `period_error` | float | d | Standard error of Orbital period for the first orbit. |
| `pmdec` | double | mas.yr**-1 | Proper motion in declination direction |
| `pmdec_error` | float | mas.yr**-1 | Standard error of proper motion in declination direction |
| `pmra` | double | mas.yr**-1 | Proper motion in right ascension direction |
| `pmra_error` | float | mas.yr**-1 | Standard error of proper motion in right ascension direction |
| `pos_ascending_node` | double | deg | Position angle of the ascending node for the first orbit |
| `pos_ascending_node2` | double | deg | Position angle of the ascending node for the second orbit |
| `pos_ascending_node2_error` | float | deg | Standard error of the ascending node for the second orbit |
| `pos_ascending_node_error` | float | deg | Standard error of the ascending node for the first orbit |
| `ra` | double | deg | Right ascension |
| `ra_error` | float | mas | Standard error of right ascension |
| `rv_n_good_obs_primary` | int |  | Total number of radial velocities actually used for the primary |
| `rv_n_good_obs_secondary` | int |  | Total number of radial velocities actually used for the secondary in the case of SB2 |
| `rv_n_obs_primary` | int |  | Total number of radial velocities considered for the primary |
| `rv_n_obs_secondary` | int |  | Total number of radial velocities considered for the secondary in the case of SB2 |
| `rv_used` | short |  | Availability and use of radial velocity |
| `sb2_orth_corr_coeff` | float |  | The orthogonal correlation coefficient V2 vs V1 |
| `second_derivative_velocity` | double | km.s**-1.d**-2 | Second order derivative of the velocity |
| `second_derivative_velocity_error` | float | km.s**-1.d**-2 | Standard error of Second order derivative of the velocity |
| `semi_amplitude_primary` | double | km.s**-1 | The semiamplitude of the radial velocity curve for first component of the inner system |
| `semi_amplitude_primary2` | double | km.s**-1 | The semiamplitude of the radial velocity curve of the outer system |
| `semi_amplitude_primary2_error` | float | km.s**-1 | Standard error of the radial velocity curve of the outer system |
| `semi_amplitude_primary_error` | float | km.s**-1 | Standard error of the semiamplitude of the radial velocity curve for first component of the inner system |
| `semi_amplitude_secondary` | double | km.s**-1 | The semiamplitude of the radial velocity curve for second component of the inner system |
| `semi_amplitude_secondary_error` | float | km.s**-1 | Standard error of the semiamplitude of the radial velocity curve for second component of the inner system |
| `semi_major_axis` | double | mas | Angular semi-major axis of the photocentre for the first orbit |
| `semi_major_axis2` | double | mas | Angular semi-major axis of the photocentre for the second orbit |
| `semi_major_axis2_error` | float | mas | Standard error of Angular semi-major axis of the photocentre for the second orbit |
| `semi_major_axis_error` | float | mas | Standard error of Angular semi-major axis of the photocentre for the first orbit |
| `significance` | float |  | The significance of the solution (i.e. how worth keeping a model is) |
| `solution_id` | long |  | Solution Identifier |
| `solution_type` | char |  | NSS model adopted, see on-line documentation for details |
| `source_id` | long |  | Source Identifier |
| `subtype` | char |  | NSS model sub-type. Bit index as text |
| `third_derivative_velocity` | double | km.s**-1.d**-3 | Third order derivative of the velocity |
| `third_derivative_velocity_error` | float | km.s**-1.d**-3 | Standard error of Third order derivative of the velocity |
| `t_periastron` | double | d | Epoch of periastron passage for the first orbit. |
| `t_periastron2` | double | d | Epoch of periastron passage for the second orbit. |
| `t_periastron2_error` | float | d | Standard error of Epoch of periastron passage for the second orbit. |
| `t_periastron_error` | float | d | Standard error of Epoch of periastron passage for the first orbit. |
| `tuwe` | float |  | Transit unit-weight error |
| `tuwe_uncertainty_rescaled` | boolean |  | Have the transit-binned uncertainties been multiplied by the TUWE? |
| `velocity_scan_angle_cosine1` | double | km.s**-1 | Fitted cosine value of the radial velocity scan angle model |
| `velocity_scan_angle_cosine1_error` | float | km.s**-1 | Standard error of fitted cosine value of the RV scan angle model |
| `velocity_scan_angle_cosine2` | double | km.s**-1 | Fitted cosine value of the radial velocity double scan angle model |
| `velocity_scan_angle_cosine2_error` | float | km.s**-1 | Standard error of fitted cosine value of the RV double scan angle model |
| `velocity_scan_angle_sine1` | double | km.s**-1 | Fitted sine value of the radial velocity scan angle model |
| `velocity_scan_angle_sine1_error` | float | km.s**-1 | Standard error of fitted sine value of the RV scan angle model |
| `velocity_scan_angle_sine2` | double | km.s**-1 | Fitted sine value of the radial velocity double scan angle model |
| `velocity_scan_angle_sine2_error` | float | km.s**-1 | Standard error of fitted sine value of the RV double scan angle model |

## `gaiadr4.nss_multiplicity` (4 columns)

| Column | Type | Unit | Description |
| --- | --- | --- | --- |
| `number_of_pairs` | int |  | Number of pairs |
| `related_sources` | long |  | Identifiers of related sources |
| `solution_id` | long |  | Solution identifier |
| `source_id` | long |  | Source Identifier |

## `gaiadr4.nss_non_linear_spectro` (42 columns)

| Column | Type | Unit | Description |
| --- | --- | --- | --- |
| `additive_noise_primary` | double | km.s**-1 | Additive noise for the primary |
| `additive_noise_secondary` | double | km.s**-1 | Additive noise for the secondary |
| `bit_index` | long |  | Boolean mask for the fields in the correlation matrix |
| `correlations` | float |  | Vector form of the upper triangle of the correlation matrix |
| `degree_of_trend` | int |  | the degree of the trend |
| `efficiency` | float |  | Significance of the solution (i.e. how worth keeping a model is) |
| `first_derivative_velocity` | double | km.s**-1.d**-1 | First order derivative of the velocity |
| `first_derivative_velocity_error` | float | km.s**-1.d**-1 | Standard error of First order derivative of the velocity |
| `flags` | long |  | Quality flags for the achieved NSS solution |
| `fourth_derivative_velocity` | double | km.s**-1.d**-4 | Fourth order derivative of the velocity |
| `fourth_derivative_velocity_error` | float | km.s**-1.d**-4 | Standard error of Fourth order derivative of the velocity |
| `f_statistics` | float |  | An F-statistic between the solution chi-square and the variance of Vrads |
| `gof` | float |  | Goodness of fit in the Hipparcos sense |
| `largest_gap_in_pseudo_phase` | double |  | the width of the largest gap in the pseudo phase (time / time baseline) |
| `mean_velocity` | double | km.s**-1 | Mean velocity |
| `mean_velocity_error` | float | km.s**-1 | Standard error of Mean velocity |
| `n_edge_observations` | int |  | The number of observations at the edge to be discarded after the splitting into 30 bins |
| `n_sucessive_empty_bins` | int |  | Split Vrads into 30 bins and count the number of successive empty bins |
| `obj_func_value` | float |  | Value of the objective function at the solution |
| `rv_n_good_obs_primary` | int |  | Total number of radial velocities actually used for the primary |
| `rv_n_obs_primary` | int |  | Total number of radial velocities considered for the primary |
| `sb2_orth_corr_coeff` | float |  | The orthogonal correlation coefficient V2 vs V1 (only double lined solutions) |
| `second_derivative_velocity` | double | km.s**-1.d**-2 | Second order derivative of the velocity |
| `second_derivative_velocity_error` | float | km.s**-1.d**-2 | Standard error of Second order derivative of the velocity |
| `solution_id` | long |  | Solution Identifier |
| `solution_type` | char |  | NSS model adopted |
| `source_id` | long |  | Source Identifier |
| `subtype` | char |  | NSS model sub-type. Bit index as text |
| `third_derivative_velocity` | double | km.s**-1.d**-3 | Third order derivative of the velocity |
| `third_derivative_velocity_error` | float | km.s**-1.d**-3 | Standard error of Third order derivative of the velocity |
| `velocity_offset` | double | km.s**-1 | y Intercept of the fitted line V2 = f(V1) |
| `velocity_offset_error` | float | km.s**-1 | Standard error of yIntercept |
| `velocity_primary_rms` | double | km.s**-1 | RMS of the primary velocity |
| `velocity_scan_angle_cosine1` | double | km.s**-1 | Fitted cosine value of the radial velocity scan angle model |
| `velocity_scan_angle_cosine1_error` | float | km.s**-1 | Standard error of fitted cosine value of the RV scan angle model |
| `velocity_scan_angle_cosine2` | double | km.s**-1 | Fitted cosine value of the radial velocity double scan angle model |
| `velocity_scan_angle_cosine2_error` | float | km.s**-1 | Standard error of fitted cosine value of the RV double scan angle model |
| `velocity_scan_angle_sine1` | double | km.s**-1 | Fitted sine value of the radial velocity scan angle model |
| `velocity_scan_angle_sine1_error` | float | km.s**-1 | Standard error of fitted sine value of the RV scan angle model |
| `velocity_scan_angle_sine2` | double | km.s**-1 | Fitted sine value of the radial velocity double scan angle model |
| `velocity_scan_angle_sine2_error` | float | km.s**-1 | Standard error of fitted sine value of the RV double scan angle model |
| `velocity_secondary_rms` | double | km.s**-1 | RMS of the secondary velocity |

## `gaiadr4.nss_orbital_alternative_validation_criteria_k1_a0` (31 columns)

| Column | Type | Unit | Description |
| --- | --- | --- | --- |
| `c_bright` | float |  | Fraction of systems fainter than the source that belong to the bright component of the mixture model- capped in the data-poor residual tails |
| `c_bright_raw` | float |  | Fraction of systems fainter than the source that belong to the bright component |
| `dbic_k0` | float |  | min(BIC K0A*H*) - BIC model |
| `dbic_k1` | float |  | min(BIC K1A*H*) - BIC model |
| `dbic_k1_hp` | float |  | min(BIC K1A*H+) - BIC model |
| `dfreq_h3` | double | d**-1 | Frequency difference between the highest peaks in the periodogram |
| `gaia_candidate_id` | char |  | Gaia candidate ID in the format Gaia-ASOI-NNNNN |
| `gold_sample` | boolean |  | Whether the target belongs to the gold sample |
| `m1_g_rp_eem` | float | solMass | Primary mass from interpolation in EEM(G-Rp) |
| `m1_origin` | char |  | Origin of the primary mass used to compute dark-inversion companion mass |
| `m2_dark` | float | jupiterMass | Dark-inversion companion mass using photocentric mass function |
| `metallicity_conditionned` | boolean |  | Whether the GSP-Spec metallicity has been used for this source to build the mixture model |
| `model_type` | char |  | Type of the selected model (K1A0) |
| `p_dark` | float |  | Fraction of systems with the same magnitude shift from the main sequence |
| `p_dark_raw` | float |  | Fraction of systems with the same magnitude shift from the main sequence |
| `periodogram_log10fap` | float |  | False alarm probability (log10) of the periodogram |
| `periodogram_period` | float | d | Period of the highest peak in the periodogram |
| `reduced_chi2_with_jitter` | float |  | Reduced chi2 of the model, including the jitter term in the uncertainties |
| `reduced_chi2_without_jitter` | float |  | Reduced chi2 of the model, without the jitter term in the uncertainties |
| `scanangle_ampl_h3` | float | mas | Fitted amplitude of the scan-angle 3rd harmonics in the model |
| `scanangle_ampl_h3_error` | float | mas | Uncertainty on the amplitude of the scan-angle 3rd harmonics |
| `semi_major_axis_h3` | float | mas | Semi-major axis of the Keplerian in the model |
| `semi_major_axis_h3_error` | float | mas | Uncertainty on the semi-major axis of the Keplerian in the scan-angle 3rd harmonics model |
| `solution_origin` | char |  | Origin of the solution in the archive |
| `solution_type` | char |  | NSS model adopted |
| `source_id` | long |  | Source Identifier (DR4) |
| `spectral_range` | char |  | Colour-based spectral range over which the mixture model is built |
| `spectral_type_eem` | char |  | Spectral Type from interpolation in EEM(G-Rp) |
| `strict_sample` | boolean |  | Whether the target belongs to the strict sample |
| `tier` | char |  | Tier (companion mass range) to which the companion belongs |
| `white_dwarf_candidate` | boolean |  | Whether the companion is a white dwarf candidate |

## `gaiadr4.nss_orbital_alternative_validation_criteria_k1_a23` (17 columns)

| Column | Type | Unit | Description |
| --- | --- | --- | --- |
| `dbic_k0` | float |  | min(BIC K0A*H*) - BIC model |
| `dbic_k1_a0_h0` | float |  | BIC K1A0H0 - BIC model |
| `dbic_k1_a2_h0` | float |  | BIC K1A2H0 - BIC model |
| `dbic_k1_hp` | float |  | min(BIC K1A*H+) - BIC model |
| `dfreq_h3` | double | d**-1 | Frequency difference between the highest peaks in the periodogram |
| `model_type` | char |  | Type of the selected model (K1A2 or K1A3) |
| `periodogram_log10fap` | float |  | False alarm probability (log10) of the periodogram |
| `periodogram_period` | float | d | Period of the highest peak in the periodogram |
| `reduced_chi2_with_jitter` | float |  | Reduced chi2 of the model, including the jitter term in the uncertainties |
| `reduced_chi2_without_jitter` | float |  | Reduced chi2 of the model, without the jitter term in the uncertainties |
| `scanangle_ampl_h3` | float | mas | Fitted amplitude of the scan-angle 3rd harmonics in the model |
| `scanangle_ampl_h3_error` | float | mas | Uncertainty on the amplitude of the scan-angle 3rd harmonics |
| `semi_major_axis_h3` | float | mas | Semi-major axis of the Keplerian in the model |
| `semi_major_axis_h3_error` | float | mas | Uncertainty on the semi-major axis of the Keplerian in the scan-angle 3rd harmonics model |
| `solution_origin` | char |  | Origin of the solution in the archive |
| `solution_type` | char |  | NSS model adopted |
| `source_id` | long |  | Source Identifier (DR4) |

## `gaiadr4.nss_orbital_alternative_validation_criteria_k2_a0` (29 columns)

| Column | Type | Unit | Description |
| --- | --- | --- | --- |
| `dbic_k0` | float |  | min(BIC K0A*H*) - BIC model |
| `dbic_k1` | float |  | min(BIC K1A*H*) - BIC model |
| `dbic_k1_hp` | float |  | min(BIC K1A*H+) - BIC model |
| `dbic_k2_hp` | float |  | min(BIC K2A0H+) - BIC model |
| `dfreq2_h3` | double | d**-1 | Frequency difference between the highest peaks in the second periodogram |
| `dfreq_h3` | double | d**-1 | Frequency difference between the highest peaks in the first periodogram |
| `hill_ratio` | float |  | Hill stability criterion |
| `mass_inner` | float | solMass | Mass used for the inner companion to compute the Hill stability criterion |
| `mass_inner_origin` | char |  | Origin of the mass used for the inner companion to compute the Hill stability criterion |
| `mass_outer` | float | solMass | Mass used for the outer companion to compute the Hill stability criterion |
| `mass_outer_origin` | char |  | Origin of the mass used for the outer companion to compute the Hill stability criterion |
| `model_type` | char |  | Type of the selected model (K2A0) |
| `mutual_inclination_posterior` | float |  | Posterior probability for the mutual inclination between both orbits. |
| `periodogram2_log10fap` | float |  | False alarm probability (log10) of the second periodogram |
| `periodogram2_period` | float | d | Period of the highest peak in the second periodogram |
| `periodogram_log10fap` | float |  | False alarm probability (log10) of the first periodogram |
| `periodogram_period` | float | d | Period of the highest peak in the first periodogram |
| `reduced_chi2_with_jitter` | float |  | Reduced chi2 of the model, including the jitter term in the uncertainties |
| `reduced_chi2_without_jitter` | float |  | Reduced chi2 of the model, without the jitter term in the uncertainties |
| `scanangle_ampl_h3` | float | mas | Fitted amplitude of the scan-angle 3rd harmonics in the model |
| `scanangle_ampl_h3_error` | float | mas | Uncertainty on the amplitude of the scan-angle 3rd harmonics |
| `semi_major_axis2_h3` | float | mas | Semi-major axis of the second Keplerian in the model |
| `semi_major_axis2_h3_error` | float | mas | Uncertainty on the semi-major axis of the second Keplerian in the scan-angle 3rd harmonics model |
| `semi_major_axis_h3` | float | mas | Semi-major axis of the first Keplerian in the model |
| `semi_major_axis_h3_error` | float | mas | Uncertainty on the semi-major axis of the first Keplerian in the scan-angle 3rd harmonics model |
| `solution_origin` | char |  | Origin of the solution in the archive |
| `solution_type` | char |  | NSS model adopted |
| `source_id` | long |  | Source Identifier (DR4) |
| `strict_sample` | boolean |  | Whether the target belongs to the strict sample |

## `gaiadr4.nss_resolved_pair` (91 columns)

| Column | Type | Unit | Description |
| --- | --- | --- | --- |
| `acceleration_dec_diff` | float | mas.yr**-2 | Difference in acceleration in declination between the secondary and the primary source |
| `acceleration_dec_diff_error` | float | mas.yr**-2 | Standard error of the difference in acceleration in declination |
| `acceleration_dec_primary` | double | mas.yr**-2 | Acceleration in DEC of the primary source |
| `acceleration_dec_primary_error` | float | mas.yr**-2 | Standard error of Acceleration in DEC of the primary source |
| `acceleration_ra_diff` | float | mas.yr**-2 | Difference in acceleration in right ascension between the secondary and the primary source |
| `acceleration_ra_diff_error` | float | mas.yr**-2 | Standard error of the difference in acceleration in right ascension |
| `acceleration_ra_primary` | double | mas.yr**-2 | Acceleration in RA of the primary source |
| `acceleration_ra_primary_error` | float | mas.yr**-2 | Standard error of Acceleration in RA of the primary source |
| `accelerations_angle` | double | deg | Angle between primary and secondary acceleration vectors at the reference epoch |
| `astrometric_jitter` | float | mas | Uncorrelated astrometric jitter term |
| `astrometric_n_good_obs_al_primary` | int |  | Total astrometric transit observations in AL actually used for the primary source |
| `astrometric_n_good_obs_al_secondary` | int |  | Total astrometric transit observations in AL actually used for the secondary source |
| `astrometric_n_obs_al_primary` | int |  | Total astrometric transit observations in AL considered for the primary source |
| `astrometric_n_obs_al_secondary` | int |  | Total astrometric transit observations in AL considered for the secondary source |
| `bic` | double |  | BIC of the solution |
| `chi2_with_astrometric_jitter` | double |  | chi2 with astrometric jitter for the solution |
| `correlations` | float |  | Vector form of the upper triangle of the correlation matrix |
| `curvature_relative_motion` | double | mas**-1 | Curvature of the relative motion |
| `curvature_relative_motion_significance` | double |  | Significance of the relative-motion curvature |
| `dec_barycentre` | double | deg | Barycentre declination at the reference epoch |
| `dec_diff` | float | deg | Declination offset between the secondary and the primary source |
| `dec_diff_error` | float | mas | Standard error on the declination offset between the secondary and the primary source |
| `dec_offset_diff` | float | mas | Difference in the offsets in declination |
| `dec_offset_diff_error` | float | mas | Standard error of difference of declination offsets beween the secondary and primary sources |
| `dec_primary` | double | deg | Declination of the primary source |
| `dec_primary_error` | float | mas | Standard error of declination of the primary source |
| `dec_primary_offset` | float | mas | Offset in declination between the primary component and its reference position |
| `dec_primary_offset_error` | float | mas | Standard error of declination offset of the primary source |
| `delta_bic_not_retained_models` | double |  | Delta BIC with respect to the other (non-adopted) models |
| `derivative_acceleration_dec_diff` | float | mas.yr**-3 | Difference in time derivative of the acceleration (jerk) in declination between the secondary and the primary source |
| `derivative_acceleration_dec_diff_error` | float | mas.yr**-3 | Standard error of the difference in the time derivative of the acceleration in declination |
| `derivative_acceleration_dec_primary` | double | mas.yr**-3 | Time derivative of the accel. in DEC of the primary source |
| `derivative_acceleration_dec_primary_error` | float | mas.yr**-3 | Standard error of Time derivative of the acceleration (jerk) in declination of the primary source |
| `derivative_acceleration_ra_diff` | float | mas.yr**-3 | Difference in time derivative of the acceleration (jerk) in right ascension between the secondary and the primary source |
| `derivative_acceleration_ra_diff_error` | float | mas.yr**-3 | Standard error of the difference in the time derivative of the acceleration in right ascension |
| `derivative_acceleration_ra_primary` | double | mas.yr**-3 | Time derivative of the accel. in RA of the primary source |
| `derivative_acceleration_ra_primary_error` | float | mas.yr**-3 | Standard error of Time derivative of the acceleration (jerk) in right ascension of the primary source |
| `efficiency` | float |  | The efficiency of the solution, measuring the total amount of correlation between the fitted parameters |
| `flags` | long |  | Quality flags for the achieved NSS solution |
| `fractional_mass_from_acceleration` | double |  | Fractional mass derived from the acceleration |
| `fractional_mass_from_derivative_acceleration` | double |  | Fractional mass derived from the derivative of the acceleration |
| `gof_with_astrometric_jitter` | double |  | Goodness of fit with astrometric jitter |
| `gof_without_astrometric_jitter` | double |  | Goodness of fit without astrometric jitter |
| `n_outliers` | int |  | Number of outliers of the solution |
| `num_used_primary` | int |  | Number of used (binned CCD) along-scan transits used for the primary source |
| `num_used_secondary` | int |  | Number of used (binned CCD) along-scan transits used for the secondary source |
| `obj_func_value` | float |  | Value of the objective function at the solution |
| `parallax` | double | mas | Parallax of the primary source |
| `parallax_error` | float | mas | Standard error of parallax of the primary source |
| `parallax_significance` | double |  | Significance of the parallax |
| `perspective_accel_in_primary` | boolean |  | Set if the input data of the primary component has been modified to account for the perspective acceleration correction |
| `perspective_accel_in_secondary` | boolean |  | Set if the input data of the secondary component has been modified to account for the perspective acceleration correction |
| `physical_flags` | boolean |  | Physical flags characterising the solution |
| `pmdec_barycentre` | double | mas.yr**-1 | Average proper motion of barycentre in declination |
| `pmdec_diff` | float | mas.yr**-1 | Difference in proper motion in declination between the secondary and the primary source |
| `pmdec_diff_error` | float | mas.yr**-1 | Standard error in the difference in proper motion in declination between the secondary and the primary source |
| `pmdec_primary` | double | mas.yr**-1 | Proper motion in declination direction of the primary source |
| `pmdec_primary_error` | float | mas.yr**-1 | Standard error of proper motion in declination direction of the primary source |
| `pmra_barycentre` | double | mas.yr**-1 | Average proper motion of barycentre in right ascension |
| `pmra_diff` | float | mas.yr**-1 | Difference in proper motion in right ascension between the secondary and the primary source |
| `pmra_diff_error` | float | mas.yr**-1 | Standard error in the difference in proper motion in right ascension between the secondary and the primary source |
| `pmra_primary` | double | mas.yr**-1 | Proper motion in right ascension direction of the primary source |
| `pmra_primary_error` | float | mas.yr**-1 | Standard error of proper motion in right ascension direction of the primary source |
| `position_angle` | double | deg | Position angle of the secondary as seen from the primary at the reference epoch |
| `primary_inv_companion_mass_low_lim` | double | solMass | Lower limit on mass of invisible companion to primary |
| `ra_barycentre` | double | deg | Barycentre right ascension at the reference epoch |
| `ra_diff` | float | deg | Right ascension offset between the secondary and the primary source |
| `ra_diff_error` | float | mas | Standard error on the right ascension offset between the secondary and the primary source |
| `radius_vector_acceleration_angle` | double | deg | Angle between separation vector and acceleration vector (of primary) at the reference epoch |
| `ra_offset_diff` | float | mas | Difference in the offsets in right ascension |
| `ra_offset_diff_error` | float | mas | Standard error of difference of right ascension offsets beween the secondary and primary sources |
| `ra_primary` | double | deg | Right ascension of the primary source |
| `ra_primary_error` | float | mas | Standard error of right ascension of the primary source |
| `ra_primary_offset` | float | mas | Offset in right ascension between the primary component and its reference position |
| `ra_primary_offset_error` | float | mas | Standard error of right ascension offset of the primary source |
| `rv_primary_used_in_astrometry` | double | km.s**-1 | Radial velocity used for perspective acceleration correction |
| `rv_secondary_used_in_astrometry` | double | km.s**-1 | Radial velocity used for perspective acceleration correction |
| `rv_used` | short |  | Availability and use of radial velocity |
| `secondary_inv_companion_mass_low_lim` | double | solMass | Lower limit on mass of invisible companion to secondary |
| `separation` | float | mas | Angular separation at the reference epoch |
| `separation_au` | double | AU | Linear separation at the reference epoch |
| `significance_of_additional_parameters` | double |  | significance of parameters added in the present model |
| `solution_id` | long |  | Solution Identifier |
| `solution_type` | char |  | NSS model adopted |
| `source_id` | long |  | Source Identifier for the primary source |
| `source_id_secondary` | long |  | Source Identifier for the secondary source |
| `standard_dev_residual_al_primary` | double | mas | Standard deviation of the AL residuals for component 1 |
| `standard_dev_residual_al_secondary` | double | mas | Standard deviation of the AL residuals for component 2 |
| `total_mass_from_separation_au` | double | solMass | Total mass |
| `tuwe_primary` | double |  | Transit unit-weight error for the primary |
| `tuwe_secondary` | double |  | Transit unit-weight error for the secondary |

## `gaiadr4.nss_resolved_pair_supp` (91 columns)

| Column | Type | Unit | Description |
| --- | --- | --- | --- |
| `acceleration_dec_diff` | float | mas.yr**-2 | Difference in acceleration in declination between the secondary and the primary source |
| `acceleration_dec_diff_error` | float | mas.yr**-2 | Standard error of the difference in acceleration in declination |
| `acceleration_dec_primary` | double | mas.yr**-2 | Acceleration in DEC of the primary source |
| `acceleration_dec_primary_error` | float | mas.yr**-2 | Standard error of Acceleration in DEC of the primary source |
| `acceleration_ra_diff` | float | mas.yr**-2 | Difference in acceleration in right ascension between the secondary and the primary source |
| `acceleration_ra_diff_error` | float | mas.yr**-2 | Standard error of the difference in acceleration in right ascension |
| `acceleration_ra_primary` | double | mas.yr**-2 | Acceleration in RA of the primary source |
| `acceleration_ra_primary_error` | float | mas.yr**-2 | Standard error of Acceleration in RA of the primary source |
| `accelerations_angle` | double | deg | Angle between primary and secondary acceleration vectors at the reference epoch |
| `astrometric_jitter` | float | mas | Uncorrelated astrometric jitter term |
| `astrometric_n_good_obs_al_primary` | int |  | Total astrometric transit observations in AL actually used for the primary source |
| `astrometric_n_good_obs_al_secondary` | int |  | Total astrometric transit observations in AL actually used for the secondary source |
| `astrometric_n_obs_al_primary` | int |  | Total astrometric transit observations in AL considered for the primary source |
| `astrometric_n_obs_al_secondary` | int |  | Total astrometric transit observations in AL considered for the secondary source |
| `bic` | double |  | BIC of the solution |
| `chi2_with_astrometric_jitter` | double |  | chi2 with astrometric jitter for the solution |
| `correlations` | float |  | Vector form of the upper triangle of the correlation matrix |
| `curvature_relative_motion` | double | mas**-1 | Curvature of the relative motion |
| `curvature_relative_motion_significance` | double |  | Significance of the relative-motion curvature |
| `dec_barycentre` | double | deg | Barycentre declination at the reference epoch |
| `dec_diff` | float | deg | Declination offset between the secondary and the primary source |
| `dec_diff_error` | float | mas | Standard error on the declination offset between the secondary and the primary source |
| `dec_offset_diff` | float | mas | Difference in the offsets in declination |
| `dec_offset_diff_error` | float | mas | Standard error of difference of declination offsets beween the secondary and primary sources |
| `dec_primary` | double | deg | Declination of the primary source |
| `dec_primary_error` | float | mas | Standard error of declination of the primary source |
| `dec_primary_offset` | float | mas | Offset in declination between the primary component and its reference position |
| `dec_primary_offset_error` | float | mas | Standard error of declination offset of the primary source |
| `delta_bic_not_retained_models` | double |  | Delta BIC with respect to the other (non-adopted) models |
| `derivative_acceleration_dec_diff` | float | mas.yr**-3 | Difference in time derivative of the acceleration (jerk) in declination between the secondary and the primary source |
| `derivative_acceleration_dec_diff_error` | float | mas.yr**-3 | Standard error of the difference in the time derivative of the acceleration in declination |
| `derivative_acceleration_dec_primary` | double | mas.yr**-3 | Time derivative of the accel. in DEC of the primary source |
| `derivative_acceleration_dec_primary_error` | float | mas.yr**-3 | Standard error of Time derivative of the acceleration (jerk) in declination of the primary source |
| `derivative_acceleration_ra_diff` | float | mas.yr**-3 | Difference in time derivative of the acceleration (jerk) in right ascension between the secondary and the primary source |
| `derivative_acceleration_ra_diff_error` | float | mas.yr**-3 | Standard error of the difference in the time derivative of the acceleration in right ascension |
| `derivative_acceleration_ra_primary` | double | mas.yr**-3 | Time derivative of the accel. in RA of the primary source |
| `derivative_acceleration_ra_primary_error` | float | mas.yr**-3 | Standard error of Time derivative of the acceleration (jerk) in right ascension of the primary source |
| `efficiency` | float |  | The efficiency of the solution, measuring the total amount of correlation between the fitted parameters |
| `flags` | long |  | Quality flags for the achieved NSS solution |
| `fractional_mass_from_acceleration` | double |  | Fractional mass derived from the acceleration |
| `fractional_mass_from_derivative_acceleration` | double |  | Fractional mass derived from the derivative of the acceleration |
| `gof_with_astrometric_jitter` | double |  | Goodness of fit with astrometric jitter |
| `gof_without_astrometric_jitter` | double |  | Goodness of fit without astrometric jitter |
| `n_outliers` | int |  | Number of outliers of the solution |
| `num_used_primary` | int |  | Number of used (binned CCD) along-scan transits used for the primary source |
| `num_used_secondary` | int |  | Number of used (binned CCD) along-scan transits used for the secondary source |
| `obj_func_value` | float |  | Value of the objective function at the solution |
| `parallax` | double | mas | Parallax of the primary source |
| `parallax_error` | float | mas | Standard error of parallax of the primary source |
| `parallax_significance` | double |  | Significance of the parallax |
| `perspective_accel_in_primary` | boolean |  | Set if the input data of the primary component has been modified to account for the perspective acceleration correction |
| `perspective_accel_in_secondary` | boolean |  | Set if the input data of the secondary component has been modified to account for the perspective acceleration correction |
| `physical_flags` | boolean |  | Physical flags characterising the solution |
| `pmdec_barycentre` | double | mas.yr**-1 | Average proper motion of barycentre in declination |
| `pmdec_diff` | float | mas.yr**-1 | Difference in proper motion in declination between the secondary and the primary source |
| `pmdec_diff_error` | float | mas.yr**-1 | Standard error in the difference in proper motion in declination between the secondary and the primary source |
| `pmdec_primary` | double | mas.yr**-1 | Proper motion in declination direction of the primary source |
| `pmdec_primary_error` | float | mas.yr**-1 | Standard error of proper motion in declination direction of the primary source |
| `pmra_barycentre` | double | mas.yr**-1 | Average proper motion of barycentre in right ascension |
| `pmra_diff` | float | mas.yr**-1 | Difference in proper motion in right ascension between the secondary and the primary source |
| `pmra_diff_error` | float | mas.yr**-1 | Standard error in the difference in proper motion in right ascension between the secondary and the primary source |
| `pmra_primary` | double | mas.yr**-1 | Proper motion in right ascension direction of the primary source |
| `pmra_primary_error` | float | mas.yr**-1 | Standard error of proper motion in right ascension direction of the primary source |
| `position_angle` | double | deg | Position angle of the secondary as seen from the primary at the reference epoch |
| `primary_inv_companion_mass_low_lim` | double | solMass | Lower limit on mass of invisible companion to primary |
| `ra_barycentre` | double | deg | Barycentre right ascension at the reference epoch |
| `ra_diff` | float | deg | Right ascension offset between the secondary and the primary source |
| `ra_diff_error` | float | mas | Standard error on the right ascension offset between the secondary and the primary source |
| `radius_vector_acceleration_angle` | double | deg | Angle between separation vector and acceleration vector (of primary) at the reference epoch |
| `ra_offset_diff` | float | mas | Difference in the offsets in right ascension |
| `ra_offset_diff_error` | float | mas | Standard error of difference of right ascension offsets beween the secondary and primary sources |
| `ra_primary` | double | deg | Right ascension of the primary source |
| `ra_primary_error` | float | mas | Standard error of right ascension of the primary source |
| `ra_primary_offset` | float | mas | Offset in right ascension between the primary component and its reference position |
| `ra_primary_offset_error` | float | mas | Standard error of right ascension offset of the primary source |
| `rv_primary_used_in_astrometry` | double | km.s**-1 | Radial velocity used for perspective acceleration correction |
| `rv_secondary_used_in_astrometry` | double | km.s**-1 | Radial velocity used for perspective acceleration correction |
| `rv_used` | short |  | Availability and use of radial velocity |
| `secondary_inv_companion_mass_low_lim` | double | solMass | Lower limit on mass of invisible companion to secondary |
| `separation` | float | mas | Angular separation at the reference epoch |
| `separation_au` | double | AU | Linear separation at the reference epoch |
| `significance_of_additional_parameters` | double |  | significance of parameters added in the present model |
| `solution_id` | long |  | Solution Identifier |
| `solution_type` | char |  | NSS model adopted |
| `source_id` | long |  | Source Identifier for the primary source |
| `source_id_secondary` | long |  | Source Identifier for the secondary source |
| `standard_dev_residual_al_primary` | double | mas | Standard deviation of the AL residuals for component 1 |
| `standard_dev_residual_al_secondary` | double | mas | Standard deviation of the AL residuals for component 2 |
| `total_mass_from_separation_au` | double | solMass | Total mass |
| `tuwe_primary` | double |  | Transit unit-weight error for the primary |
| `tuwe_secondary` | double |  | Transit unit-weight error for the secondary |

## `gaiadr4.nss_two_body_orbit` (114 columns)

| Column | Type | Unit | Description |
| --- | --- | --- | --- |
| `arg_periastron` | double | deg | Argument of periastron |
| `arg_periastron_error` | float | deg | Standard error of Argument of periastron |
| `astrometric_jitter` | float | mas | Astrometric jitter term |
| `astrometric_jitter_error` | float | mas | Astrometric jitter standard error |
| `astrometric_n_good_obs_al` | int |  | Total astrometric CCD observations in AL actually used |
| `astrometric_n_obs_al` | int |  | Total astrometric CCD observations in AL considered |
| `a_thiele_innes` | double | mas | Thiele-Innes element A |
| `a_thiele_innes_error` | float | mas | Standard error of Thiele-Innes element A |
| `bic` | float |  | Bayesian Information Criterion |
| `bit_index` | long |  | boolean mask for the fields in the correlation matrix |
| `bootstrap_probability` | float |  | Probability of the period being robust to a bootstrap procedure |
| `bp_rank` | float |  | Rank of the BP-band solution |
| `b_thiele_innes` | double | mas | Thiele-Innes element B |
| `b_thiele_innes_error` | float | mas | Standard error of Thiele-Innes element B |
| `center_of_mass_velocity` | double | km.s**-1 | The velocity of the centre of mass |
| `center_of_mass_velocity_error` | float | km.s**-1 | Standard error of the velocity of the centre of mass |
| `conf_spectro_period` | float |  | The probability of the period for not being due to (gaussian white) noise. |
| `correlations` | float |  | Vector form of the upper triangle of the correlation matrix (column-major ordered) |
| `dec` | double | deg | Declination |
| `dec_error` | float | mas | Standard error of declination |
| `eccentricity` | double |  | eccentricity |
| `eccentricity_error` | float |  | Standard error of eccentricity |
| `eclipse_duration_primary` | double | d | Duration of primary eclipse assuming spherical components |
| `eclipse_duration_secondary` | double | d | Duration of secondary eclipse assuming spherical components |
| `eclipse_time_primary` | double | d | Time of mid-eclipse of the primary by the secondary |
| `eclipse_time_secondary` | double | d | Time of mid-eclipse of the secondary by the primary |
| `ecosw` | double |  | Eccentricity times the cosinus of the argument of periastron |
| `ecosw_error` | float |  | Standard error on ecosw |
| `efficiency` | float |  | Efficiency of the solution |
| `esinw` | double |  | Eccentricity times the sinus of the argument of periastron |
| `esinw_error` | float |  | Standard error on esinw |
| `fill_factor_primary` | double |  | Fill factor of primary |
| `fill_factor_primary_error` | float |  | Standard error of Fill factor of primary |
| `fill_factor_secondary` | double |  | Fill factor of secondary |
| `fill_factor_secondary_error` | float |  | Standard error of Fill factor of secondary |
| `flags` | long |  | Quality flag for the achieved NSS solution |
| `flux_factor_cms_vim` | double |  | Fcms / Fg flux factor |
| `flux_factor_cms_vim_error` | float |  | Standard error of reference flux factor |
| `f_statistics` | float |  | An F-statistic between the solution chi-square and the variance of Vrads |
| `f_thiele_innes` | double | mas | Thiele-Innes element F |
| `f_thiele_innes_error` | float | mas | Standard error of Thiele-Innes element F |
| `g_luminosity_ratio` | float |  | Ratio of the G-band luminosity of the secondary over the primary |
| `gof` | float |  | goodness of fit in the Hipparcos sense |
| `g_rank` | float |  | Rank of the G-band solution |
| `g_thiele_innes` | double | mas | Thiele-Innes element G |
| `g_thiele_innes_error` | float | mas | Standard error of Thiele-Innes element G |
| `highest_peaks_ratio` | float |  | The ratio of two highest significant peaks in the peridogram |
| `inclination` | double | deg | Orbital inclination |
| `inclination_error` | float | deg | Standard error of Orbital inclination |
| `largest_gap_in_phase` | double |  | The width of the largest gap in the phase |
| `mass_function` | float | solMass | The spectroscopic mass function of the SB1 solution |
| `mass_ratio` | double |  | Mass ratio |
| `mass_ratio_error` | float |  | Standard error of Mass ratio |
| `n_edge_observations` | int |  | The number of observations at the edge |
| `n_significant_periods` | int |  | The number of significant peaks in the peridogram |
| `n_sucessive_empty_bins` | int |  | The number of empty bins when splitting RV into bins |
| `obj_func_value` | float |  | value of the objective function at the solution |
| `original_solution_types` | char |  | Original types of the solutions before combination |
| `parallax` | double | mas | Parallax |
| `parallax_error` | float | mas | Standard error of parallax |
| `period` | double | d | Orbital Period |
| `period_error` | float | d | Standard error of Orbital Period |
| `phot_g_n_good_obs` | int |  | Total number of G photometry measurements actually used |
| `phot_g_n_obs` | int |  | Total number of G photometry measurements considered |
| `pmdec` | double | mas.yr**-1 | Proper motion in declination direction |
| `pmdec_error` | float | mas.yr**-1 | Standard error of proper motion in declination direction |
| `pmra` | double | mas.yr**-1 | Proper motion in right ascension direction |
| `pmra_error` | float | mas.yr**-1 | Standard error of proper motion in right ascension direction |
| `pos_ascending_node` | double | deg | Position angle of the ascending node |
| `pos_ascending_node_error` | float | deg | Standard error of the ascending node |
| `ra` | double | deg | Right ascension |
| `ra_error` | float | mas | Standard error of right ascension |
| `ref_flux_g` | float | k'electron'.s**-1 | Reference flux in the G band |
| `r_l1_point_sum` | double |  | L1-pointing radii of primary and secondary (in units of the semi-major axis) |
| `r_pole_sum` | double |  | Sum of the polar radii of primary and secondary (in units of the semi-major axis) |
| `rp_rank` | float |  | Rank of the RP-band solution |
| `r_sphere_sum` | double |  | Sum of the radii of sphere having the same volume as the primary and secondary (in units of the semi-major axis |
| `rv_n_good_obs_primary` | int |  | Total number of radial velocities actually used for the primary |
| `rv_n_good_obs_secondary` | int |  | Total number of radial velocities actually used for the secondary in the case of SB2 |
| `rv_n_obs_primary` | int |  | Total number of radial velocities considered for the primary |
| `rv_n_obs_secondary` | int |  | Total number of radial velocities considered for the secondary in the case of SB2 |
| `rv_used` | short |  | Availability and use of radial velocity |
| `rv_used_in_astrometry` | float | km.s**-1 | Assumed radial velocity of the source used in the astrometric solution |
| `sb2_orth_corr_coeff` | float |  | The orthogonal correlation coefficient V2 vs V1 |
| `semi_amplitude_primary` | double | km.s**-1 | Semi-amplitude of the radial velocity curve for first component |
| `semi_amplitude_primary_error` | float | km.s**-1 | Standard error of semi-amplitude of the primary |
| `semi_amplitude_secondary` | double | km.s**-1 | The semiamplitude of the radial velocity curve for second component |
| `semi_amplitude_secondary_error` | float | km.s**-1 | Standard error of The semiamplitude of the radial velocity curve for second component |
| `semi_major_axis` | double | mas | Angular semi-major axis of the photocentre or of the variable component |
| `semi_major_axis_error` | float | mas | Standard error of Angular semi-major axis of the photocentre or of the variable component |
| `significance` | float |  | The significance of the solution (i.e. how worth keeping a model is) |
| `solution_id` | long |  | Solution Identifier |
| `solution_type` | char |  | NSS model adopted |
| `source_id` | long |  | Source Identifier |
| `subtype` | char |  | NSS model sub-type |
| `temperature_primary` | double | K | Effective temperature of primary |
| `temperature_primary_error` | float | K | Standard error of effective temperature of primary |
| `temperature_ratio` | double |  | Ratio of the effective temperatures |
| `temperature_ratio_definition` | short |  | Code defining which fitting scenario did apply to the effective temperature |
| `temperature_ratio_error` | float |  | Standard error of the ratio of the effective temperatures |
| `temperature_secondary` | double | K | Effective temperature of secondary |
| `temperature_secondary_error` | float | K | Standard error of effective temperature of secondary |
| `t_periastron` | double | d | Periastron epoch |
| `t_periastron_error` | float | d | Standard error of Periastron epoch |
| `tuwe` | float |  | Transit unit-weight error |
| `tuwe_uncertainty_rescaled` | boolean |  | Have the transit-binned uncertainties been multiplied by the TUWE? |
| `velocity_scan_angle_cosine1` | double | km.s**-1 | Fitted cosine value of the radial velocity scan angle model |
| `velocity_scan_angle_cosine1_error` | float | km.s**-1 | Standard error of fitted cosine value of the RV scan angle model |
| `velocity_scan_angle_cosine2` | double | km.s**-1 | Fitted cosine value of the radial velocity double scan angle model |
| `velocity_scan_angle_cosine2_error` | float | km.s**-1 | Standard error of fitted cosine value of the RV double scan angle model |
| `velocity_scan_angle_sine1` | double | km.s**-1 | Fitted sine value of the radial velocity scan angle model |
| `velocity_scan_angle_sine1_error` | float | km.s**-1 | Standard error of fitted sine value of the RV scan angle model |
| `velocity_scan_angle_sine2` | double | km.s**-1 | Fitted sine value of the radial velocity double scan angle model |
| `velocity_scan_angle_sine2_error` | float | km.s**-1 | Standard error of fitted sine value of the RV double scan angle model |

## `gaiadr4.nss_two_body_orbit_supp` (114 columns)

| Column | Type | Unit | Description |
| --- | --- | --- | --- |
| `arg_periastron` | double | deg | Argument of periastron |
| `arg_periastron_error` | float | deg | Standard error of Argument of periastron |
| `astrometric_jitter` | float | mas | Astrometric jitter term |
| `astrometric_jitter_error` | float | mas | Astrometric jitter standard error |
| `astrometric_n_good_obs_al` | int |  | Total astrometric CCD observations in AL actually used |
| `astrometric_n_obs_al` | int |  | Total astrometric CCD observations in AL considered |
| `a_thiele_innes` | double | mas | Thiele-Innes element A |
| `a_thiele_innes_error` | float | mas | Standard error of Thiele-Innes element A |
| `bic` | float |  | Bayesian Information Criterion |
| `bit_index` | long |  | boolean mask for the fields in the correlation matrix |
| `bootstrap_probability` | float |  | Probability of the period being robust to a bootstrap procedure |
| `bp_rank` | float |  | Rank of the BP-band solution |
| `b_thiele_innes` | double | mas | Thiele-Innes element B |
| `b_thiele_innes_error` | float | mas | Standard error of Thiele-Innes element B |
| `center_of_mass_velocity` | double | km.s**-1 | The velocity of the centre of mass |
| `center_of_mass_velocity_error` | float | km.s**-1 | Standard error of the velocity of the centre of mass |
| `conf_spectro_period` | float |  | The probability of the period for not being due to (gaussian white) noise. |
| `correlations` | float |  | Vector form of the upper triangle of the correlation matrix (column-major ordered) |
| `dec` | double | deg | Declination |
| `dec_error` | float | mas | Standard error of declination |
| `eccentricity` | double |  | eccentricity |
| `eccentricity_error` | float |  | Standard error of eccentricity |
| `eclipse_duration_primary` | double | d | Duration of primary eclipse assuming spherical components |
| `eclipse_duration_secondary` | double | d | Duration of secondary eclipse assuming spherical components |
| `eclipse_time_primary` | double | d | Time of mid-eclipse of the primary by the secondary |
| `eclipse_time_secondary` | double | d | Time of mid-eclipse of the secondary by the primary |
| `ecosw` | double |  | Eccentricity times the cosinus of the argument of periastron |
| `ecosw_error` | float |  | Standard error on ecosw |
| `efficiency` | float |  | Efficiency of the solution |
| `esinw` | double |  | Eccentricity times the sinus of the argument of periastron |
| `esinw_error` | float |  | Standard error on esinw |
| `fill_factor_primary` | double |  | Fill factor of primary |
| `fill_factor_primary_error` | float |  | Standard error of Fill factor of primary |
| `fill_factor_secondary` | double |  | Fill factor of secondary |
| `fill_factor_secondary_error` | float |  | Standard error of Fill factor of secondary |
| `flags` | long |  | Quality flag for the achieved NSS solution |
| `flux_factor_cms_vim` | double |  | Fcms / Fg flux factor |
| `flux_factor_cms_vim_error` | float |  | Standard error of reference flux factor |
| `f_statistics` | float |  | An F-statistic between the solution chi-square and the variance of Vrads |
| `f_thiele_innes` | double | mas | Thiele-Innes element F |
| `f_thiele_innes_error` | float | mas | Standard error of Thiele-Innes element F |
| `g_luminosity_ratio` | float |  | Ratio of the G-band luminosity of the secondary over the primary |
| `gof` | float |  | goodness of fit in the Hipparcos sense |
| `g_rank` | float |  | Rank of the G-band solution |
| `g_thiele_innes` | double | mas | Thiele-Innes element G |
| `g_thiele_innes_error` | float | mas | Standard error of Thiele-Innes element G |
| `highest_peaks_ratio` | float |  | The ratio of two highest significant peaks in the peridogram |
| `inclination` | double | deg | Orbital inclination |
| `inclination_error` | float | deg | Standard error of Orbital inclination |
| `largest_gap_in_phase` | double |  | The width of the largest gap in the phase |
| `mass_function` | float | solMass | The spectroscopic mass function of the SB1 solution |
| `mass_ratio` | double |  | Mass ratio |
| `mass_ratio_error` | float |  | Standard error of Mass ratio |
| `n_edge_observations` | int |  | The number of observations at the edge |
| `n_significant_periods` | int |  | The number of significant peaks in the peridogram |
| `n_sucessive_empty_bins` | int |  | The number of empty bins when splitting RV into bins |
| `obj_func_value` | float |  | value of the objective function at the solution |
| `original_solution_types` | char |  | Original types of the solutions before combination |
| `parallax` | double | mas | Parallax |
| `parallax_error` | float | mas | Standard error of parallax |
| `period` | double | d | Orbital Period |
| `period_error` | float | d | Standard error of Orbital Period |
| `phot_g_n_good_obs` | int |  | Total number of G photometry measurements actually used |
| `phot_g_n_obs` | int |  | Total number of G photometry measurements considered |
| `pmdec` | double | mas.yr**-1 | Proper motion in declination direction |
| `pmdec_error` | float | mas.yr**-1 | Standard error of proper motion in declination direction |
| `pmra` | double | mas.yr**-1 | Proper motion in right ascension direction |
| `pmra_error` | float | mas.yr**-1 | Standard error of proper motion in right ascension direction |
| `pos_ascending_node` | double | deg | Position angle of the ascending node |
| `pos_ascending_node_error` | float | deg | Standard error of the ascending node |
| `ra` | double | deg | Right ascension |
| `ra_error` | float | mas | Standard error of right ascension |
| `ref_flux_g` | float | k'electron'.s**-1 | Reference flux in the G band |
| `r_l1_point_sum` | double |  | L1-pointing radii of primary and secondary (in units of the semi-major axis) |
| `r_pole_sum` | double |  | Sum of the polar radii of primary and secondary (in units of the semi-major axis) |
| `rp_rank` | float |  | Rank of the RP-band solution |
| `r_sphere_sum` | double |  | Sum of the radii of sphere having the same volume as the primary and secondary (in units of the semi-major axis |
| `rv_n_good_obs_primary` | int |  | Total number of radial velocities actually used for the primary |
| `rv_n_good_obs_secondary` | int |  | Total number of radial velocities actually used for the secondary in the case of SB2 |
| `rv_n_obs_primary` | int |  | Total number of radial velocities considered for the primary |
| `rv_n_obs_secondary` | int |  | Total number of radial velocities considered for the secondary in the case of SB2 |
| `rv_used` | short |  | Availability and use of radial velocity |
| `rv_used_in_astrometry` | float | km.s**-1 | Assumed radial velocity of the source used in the astrometric solution |
| `sb2_orth_corr_coeff` | float |  | The orthogonal correlation coefficient V2 vs V1 |
| `semi_amplitude_primary` | double | km.s**-1 | Semi-amplitude of the radial velocity curve for first component |
| `semi_amplitude_primary_error` | float | km.s**-1 | Standard error of semi-amplitude of the primary |
| `semi_amplitude_secondary` | double | km.s**-1 | The semiamplitude of the radial velocity curve for second component |
| `semi_amplitude_secondary_error` | float | km.s**-1 | Standard error of The semiamplitude of the radial velocity curve for second component |
| `semi_major_axis` | double | mas | Angular semi-major axis of the photocentre or of the variable component |
| `semi_major_axis_error` | float | mas | Standard error of Angular semi-major axis of the photocentre or of the variable component |
| `significance` | float |  | The significance of the solution (i.e. how worth keeping a model is) |
| `solution_id` | long |  | Solution Identifier |
| `solution_type` | char |  | NSS model adopted |
| `source_id` | long |  | Source Identifier |
| `subtype` | char |  | NSS model sub-type |
| `temperature_primary` | double | K | Effective temperature of primary |
| `temperature_primary_error` | float | K | Standard error of effective temperature of primary |
| `temperature_ratio` | double |  | Ratio of the effective temperatures |
| `temperature_ratio_definition` | short |  | Code defining which fitting scenario did apply to the effective temperature |
| `temperature_ratio_error` | float |  | Standard error of the ratio of the effective temperatures |
| `temperature_secondary` | double | K | Effective temperature of secondary |
| `temperature_secondary_error` | float | K | Standard error of effective temperature of secondary |
| `t_periastron` | double | d | Periastron epoch |
| `t_periastron_error` | float | d | Standard error of Periastron epoch |
| `tuwe` | float |  | Transit unit-weight error |
| `tuwe_uncertainty_rescaled` | boolean |  | Have the transit-binned uncertainties been multiplied by the TUWE? |
| `velocity_scan_angle_cosine1` | double | km.s**-1 | Fitted cosine value of the radial velocity scan angle model |
| `velocity_scan_angle_cosine1_error` | float | km.s**-1 | Standard error of fitted cosine value of the RV scan angle model |
| `velocity_scan_angle_cosine2` | double | km.s**-1 | Fitted cosine value of the radial velocity double scan angle model |
| `velocity_scan_angle_cosine2_error` | float | km.s**-1 | Standard error of fitted cosine value of the RV double scan angle model |
| `velocity_scan_angle_sine1` | double | km.s**-1 | Fitted sine value of the radial velocity scan angle model |
| `velocity_scan_angle_sine1_error` | float | km.s**-1 | Standard error of fitted sine value of the RV scan angle model |
| `velocity_scan_angle_sine2` | double | km.s**-1 | Fitted sine value of the radial velocity double scan angle model |
| `velocity_scan_angle_sine2_error` | float | km.s**-1 | Standard error of fitted sine value of the RV double scan angle model |

## `gaiadr4.nss_vim_fl` (34 columns)

| Column | Type | Unit | Description |
| --- | --- | --- | --- |
| `astrometric_jitter` | float | mas | Uncorrelated astrometric jitter term |
| `astrometric_n_good_obs_al` | int |  | Total astrometric CCD observations in AL actually used |
| `astrometric_n_obs_al` | int |  | Total astrometric CCD observations in AL considered |
| `correlations` | float |  | Vector form of the upper triangle of the correlation matrix |
| `dec` | double | deg | Declination |
| `dec_error` | float | mas | Standard error of declination |
| `derivative_vim_d_dec` | double | mas.yr**-1 | Time derivative of VIM coordinate offset in DEC |
| `derivative_vim_d_dec_error` | float | mas.yr**-1 | Standard error of Time derivative of VIM coordinate offset in DEC |
| `derivative_vim_d_ra` | double | mas.yr**-1 | Time derivative of VIM coordinate offset in RA |
| `derivative_vim_d_ra_error` | float | mas.yr**-1 | Standard error of Time derivative of VIM coordinate offset in RA |
| `efficiency` | float |  | Significance of the solution (i.e. how worth keeping a model is) |
| `flags` | long |  | Quality flags for the achieved NSS solution |
| `gof` | float |  | Goodness of fit in the Hipparcos sense |
| `obj_func_value` | float |  | Value of the objective function at the solution |
| `parallax` | double | mas | Parallax |
| `parallax_error` | float | mas | Standard error of parallax |
| `pmdec` | double | mas.yr**-1 | Proper motion in declination direction |
| `pmdec_error` | float | mas.yr**-1 | Standard error of proper motion in declination direction |
| `pmra` | double | mas.yr**-1 | Proper motion in right ascension direction |
| `pmra_error` | float | mas.yr**-1 | Standard error of proper motion in right ascension direction |
| `ra` | double | deg | Right ascension |
| `ra_error` | float | mas | Standard error of right ascension |
| `ref_flux_g` | float | 'electron'.s**-1 | Reference flux in the G band |
| `rv_used` | short |  | Availability and use of radial velocity |
| `significance` | float |  | The significance of the solution (i.e. how worth keeping a model is) |
| `solution_id` | long |  | Solution Identifier |
| `solution_type` | char |  | NSS model adopted |
| `source_id` | long |  | Source Identifier |
| `tuwe` | float |  | Transit unit-weight error |
| `tuwe_uncertainty_rescaled` | boolean |  | Have the transit-binned uncertainties been multiplied by the TUWE? |
| `vim_d_dec` | double | mas | VIM coordinate offset in DEC |
| `vim_d_dec_error` | float | mas | Standard error of VIM coordinate offset in Dec |
| `vim_d_ra` | double | mas | VIM coordinate offset in RA |
| `vim_d_ra_error` | float | mas | Standard error of VIM coordinate offset in RA |

## `gaiadr4.optical_pairs` (0 columns)

_No columns returned from TAP_SCHEMA.columns (check table name or TAP availability)._
