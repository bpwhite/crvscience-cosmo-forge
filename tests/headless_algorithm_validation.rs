#![forbid(unsafe_code)]

use cosmoforge_studio::agency_harvester::SpaceArchiveEndpoint;
use cosmoforge_studio::cosmology::{
    evaluate_cosmo_likelihood, matter_power_spectrum_pk, run_affine_ensemble_mcmc, CosmoParams,
};
use cosmoforge_studio::digest::{build_cross_domain_digest, digest_to_json};
use cosmoforge_studio::fits_io::{measure_aperture_photometry, FitsImage2D};
use cosmoforge_studio::infrared_jwst::{
    compute_smacs0723_lensing_field, fit_jades_lya_redshift, jades_gs_z14_0_nircam_sed,
};
use cosmoforge_studio::models::{
    desi_2024_dr1_bao_catalog, HaloProfileKind, ModuleId, ResearchDomain, WorksetState,
};
use cosmoforge_studio::multimessenger_gaia::{
    analyze_gw170817_standard_siren, compute_galactic_rotation_curve, transform_gaia_dr3_astrometry,
};
use cosmoforge_studio::planetary_exo::{
    analyze_mars_mola_and_sharad, mars_mola_landmarks, retrieve_wasp39b_transmission_spectrum,
};
use cosmoforge_studio::xray_heasarc::{analyze_bullet_cluster, scan_xray_sterile_neutrino_line};
use std::path::PathBuf;

#[test]
fn validate_c1_hubble_bao_and_cosmic_chronometer() {
    let cp = CosmoParams::default();
    let catalog = desi_2024_dr1_bao_catalog();
    assert!(!catalog.is_empty());
    let fit = evaluate_cosmo_likelihood(&cp, cosmoforge_studio::models::CosmoDatasetCombo::Planck2018Base, &catalog);
    assert!(fit.chi2_total.is_finite() && fit.chi2_total > 0.0);
    assert!(fit.hubble_tension_sigma_vs_shoes > 4.0);
    assert!(fit.age_universe_gyr > 13.0 && fit.age_universe_gyr < 14.5);
}

#[test]
fn validate_c2_matter_power_spectrum_and_mcmc() {
    let cp = CosmoParams::default();
    let pk: Vec<(f64, f64)> = (0..32)
        .map(|i| {
            let k = 10.0_f64.powf(-3.0 + (i as f64) * 0.12);
            (k, matter_power_spectrum_pk(&cp, k, 0.5))
        })
        .collect();
    assert_eq!(pk.len(), 32);
    assert!(pk.iter().all(|&(k, p)| k > 0.0 && p.is_finite() && p >= 0.0));
    let res = run_affine_ensemble_mcmc(
        &cp,
        cosmoforge_studio::models::CosmoDatasetCombo::DesiCmbPantheonPlus,
        24,
        60,
    );
    assert!(res.acceptance_rate > 0.05 && res.acceptance_rate < 0.95);
    assert!(res.mean[0] > 60.0 && res.mean[0] < 78.0);
}

#[test]
fn validate_i1_jades_cosmic_dawn_sed() {
    let bands = jades_gs_z14_0_nircam_sed();
    assert!(bands.len() >= 6);
    let fit = fit_jades_lya_redshift(0.92, -2.15);
    assert!((fit.best_z - 14.18).abs() < 1.5, "best_z={}", fit.best_z);
    assert!(fit.lya_break_obs_um > 1.5 && fit.lya_break_obs_um < 2.2);
}

#[test]
fn validate_i2_smacs0723_strong_weak_lensing() {
    let res = compute_smacs0723_lensing_field(64, 23.97, 0.28, 0.8, -0.5);
    assert_eq!(res.grid_n, 64);
    assert_eq!(res.convergence_kappa.len(), 64 * 64);
    assert_eq!(res.ks_reconstructed_kappa.len(), 64 * 64);
    assert!(res.peak_magnification > 5.0);
    assert!(res.enclosed_mass_1e13_msun > 5.0);
}

#[test]
fn validate_x1_bullet_cluster_bow_shock_and_sidm() {
    let res = analyze_bullet_cluster(17.4, 2.95, 150.0, 0.25);
    assert!(res.density_jump_ratio > 2.5 && res.density_jump_ratio <= 4.0);
    assert!(res.temperature_jump_ratio > 2.5);
    assert!(res.sidm_upper_bound_cm2_g > 0.1 && res.sidm_upper_bound_cm2_g < 1.5);
    assert!(res.mond_falsification_snr >= 8.0);
}

#[test]
fn validate_x2_sterile_neutrino_cash_stat_scan() {
    let res = scan_xray_sterile_neutrino_line(6.5, 0.0179, 7.1, 7.0);
    assert_eq!(res.channels.len(), 120);
    assert!(res.line_energy_obs_kev > 3.4 && res.line_energy_obs_kev < 3.6);
    assert!(res.delta_c_stat.is_finite());
}

#[test]
fn validate_p1_mars_mola_and_sharad_geophysics() {
    let landmarks = mars_mola_landmarks();
    assert!(landmarks.len() >= 5);
    let res = analyze_mars_mola_and_sharad(2900.0, 3500.0, 4.2, 320.0);
    assert!(res.crustal_dichotomy_step_km > 15.0);
    assert!(res.sharad_relative_permittivity > 1.0);
    assert!(res.inferred_ice_volume_fraction >= 0.0 && res.inferred_ice_volume_fraction <= 1.0);
}

#[test]
fn validate_p2_wasp39b_exoplanet_transmission_spectrum() {
    let res = retrieve_wasp39b_transmission_spectrum(1100.0, 7.8, 4.5, 1.0, 1.8);
    assert_eq!(res.spectrum.len(), 18);
    assert!(res.co2_peak_ppm > 500.0);
    assert!(res.so2_detection_sigma > 2.0);
    assert!(res.chi2.is_finite());
}

#[test]
fn validate_g1_gw170817_standard_siren_h0() {
    let res = analyze_gw170817_standard_siren(1.188, 40.0, 145.0, 3017.0, 150.0);
    assert!(!res.inspiral_track.is_empty());
    assert!(!res.h0_posterior.is_empty());
    assert!(res.h0_map_km_s_mpc > 60.0 && res.h0_map_km_s_mpc < 85.0);
    assert!(res.matched_filter_snr > 20.0);
}

#[test]
fn validate_g2_gaia_dr3_and_halo_rotation() {
    let star = transform_gaia_dr3_astrometry(266.4, -29.0, 0.125, -2.5, -5.1, -18.0);
    assert!((star.distance_kpc - 8.0).abs() < 0.01);
    let nfw = compute_galactic_rotation_curve(HaloProfileKind::NfwCuspy, 215.0, 18.0, 6.2);
    let burk = compute_galactic_rotation_curve(HaloProfileKind::BurkertCored, 215.0, 18.0, 6.2);
    assert_eq!(nfw.samples.len(), 10);
    assert!(nfw.v_circ_at_sun_km_s > 190.0 && nfw.v_circ_at_sun_km_s < 260.0);
    assert!(burk.chi2.is_finite());
}

#[test]
fn validate_a1_space_archive_endpoints_completeness() {
    assert_eq!(SpaceArchiveEndpoint::ALL.len(), 6);
    assert_eq!(ResearchDomain::ALL.len(), 6);
    assert_eq!(ModuleId::ALL.len(), 12);
    for ep in SpaceArchiveEndpoint::ALL {
        assert!(ep.base_url().starts_with("https://"));
        assert!(!ep.label().is_empty());
        assert!(!ep.sample_adql_or_query().is_empty());
    }
}

#[test]
fn validate_a2_fits_2880_photometry_and_wcs() {
    let img = FitsImage2D::synthetic_jades_f200w_stamp(64);
    let phot = measure_aperture_photometry(&img, 32.0, 32.0, 6.5, 10.0, 15.0, 28.08);
    assert!(phot.snr > 5.0);
    assert!(phot.ab_magnitude < 29.0 && phot.ab_magnitude > 15.0);
}

#[test]
fn write_headless_validation_summary_json() {
    let state = WorksetState::default();
    let digest = build_cross_domain_digest(&state, 24, 60);
    assert_eq!(digest.modules.len(), 12);
    assert_eq!(digest.composite_sha256.len(), 64);

    let json = digest_to_json(&digest);
    assert!(json.len() < 384 * 1024);

    let val_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("validation");
    std::fs::create_dir_all(&val_dir).expect("create validation directory");
    let out_path = val_dir.join("cosmoforge_studio_validation_summary.json");
    std::fs::write(&out_path, &json).expect("write validation summary JSON");
    assert!(out_path.exists());
}
