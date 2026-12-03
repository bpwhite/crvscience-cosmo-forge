// Copyright (C) 2026 CRV Science Network (https://crvscience.com)
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// This program is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with this program.  If not, see <https://gnu.org>.

#![forbid(unsafe_code)]
//! Unit tests validating cosmological distances, MCMC posteriors, Kaiser-Squires FFT lensing,
//! Bullet Cluster shock physics, Mars SHARAD ice permittivity, WASP-39b spectroscopy,
//! GW170817 standard sirens, Gaia DR3 6D dynamics, and round-trip 2880-byte FITS I/O.

use crate::cosmology::{
    evaluate_cosmo_likelihood, matter_power_spectrum_pk, run_affine_ensemble_mcmc, CosmoParams,
};
use crate::fits_io::{measure_aperture_photometry, FitsImage2D};
use crate::infrared_jwst::{compute_smacs0723_lensing_field, fit_jades_lya_redshift};
use crate::models::{desi_2024_dr1_bao_catalog, CosmoDatasetCombo, HaloProfileKind, WorksetState};
use crate::multimessenger_gaia::{
    analyze_gw170817_standard_siren, compute_galactic_rotation_curve, transform_gaia_dr3_astrometry,
};
use crate::planetary_exo::{analyze_mars_mola_and_sharad, retrieve_wasp39b_transmission_spectrum};
use crate::storage::WorkstationDb;
use crate::xray_heasarc::{analyze_bullet_cluster, scan_xray_sterile_neutrino_line};

#[test]
fn test_planck_2018_distances_and_age() {
    let p = CosmoParams::default();
    let age = p.age_gyr_at_z(0.0);
    assert!((13.6..=14.0).contains(&age), "Planck 2018 cosmic age = {age}");
    assert!((0.825..=0.840).contains(&p.s8()), "Planck 2018 S8 = {}", p.s8());
    let fit = evaluate_cosmo_likelihood(&p, CosmoDatasetCombo::Planck2018Base, &desi_2024_dr1_bao_catalog());
    assert!(fit.hubble_tension_sigma_vs_shoes > 4.2);
}

#[test]
fn test_affine_mcmc_and_neutrino_suppression() {
    let seed = CosmoParams::default();
    let post = run_affine_ensemble_mcmc(&seed, CosmoDatasetCombo::DesiCmbPantheonPlus, 16, 40);
    assert!(!post.samples.is_empty());
    assert!((60.0..=76.0).contains(&post.mean[0]));

    let mut heavy_nu = seed;
    heavy_nu.sum_mnu_ev = 0.30;
    let pk_light = matter_power_spectrum_pk(&seed, 0.5, 0.0);
    let pk_heavy = matter_power_spectrum_pk(&heavy_nu, 0.5, 0.0);
    assert!(pk_heavy < pk_light);
}

#[test]
fn test_jwst_jades_and_smacs0723_kaiser_squires() {
    let jades = fit_jades_lya_redshift(0.65, -2.20);
    assert!((13.6..=14.8).contains(&jades.best_z));
    let lens = compute_smacs0723_lensing_field(64, 23.97, 0.24, 2.2, -1.4);
    assert_eq!(lens.ks_reconstructed_kappa.len(), 64 * 64);
    assert!(lens.peak_magnification > 5.0);
}

#[test]
fn test_bullet_cluster_and_xray_cash_stat() {
    let b = analyze_bullet_cluster(17.4, 2.95, 150.0, 0.28);
    assert!(b.density_jump_ratio > 2.8 && b.density_jump_ratio < 4.0);
    assert!(b.shock_velocity_km_s > 4000.0);
    assert!(b.sidm_upper_bound_cm2_g < 1.2);
    let scan = scan_xray_sterile_neutrino_line(6.5, 0.0179, 7.10, 4.5);
    assert_eq!(scan.channels.len(), 120);
}

#[test]
fn test_mars_sharad_and_wasp39b_so2() {
    let mars = analyze_mars_mola_and_sharad(2900.0, 3500.0, 8.40, 710.0);
    assert!((2.8..=3.6).contains(&mars.sharad_relative_permittivity));
    assert!(mars.inferred_ice_volume_fraction > 0.80);

    let exo = retrieve_wasp39b_transmission_spectrum(1100.0, 7.8, 4.5, 1.0, 2.5);
    assert!(exo.so2_detection_sigma > 2.5);
    assert!(exo.co2_peak_ppm > 900.0);
}

#[test]
fn test_gw170817_siren_and_gaia_rotation() {
    let gw = analyze_gw170817_standard_siren(1.188, 40.0, 152.0, 3017.0, 150.0);
    assert!((64.0..=78.0).contains(&gw.h0_map_km_s_mpc));
    let star = transform_gaia_dr3_astrometry(266.4, -29.0, 1.0, -2.5, -4.0, 15.0);
    assert!(star.distance_kpc > 0.99 && star.distance_kpc < 1.01);
    let nfw = compute_galactic_rotation_curve(HaloProfileKind::NfwCuspy, 198.0, 16.5, 5.2);
    assert!((0.20..=0.65).contains(&nfw.local_rho_dm_gev_cm3));
}

#[test]
fn test_fits_2880_roundtrip_and_sqlite_slots() {
    let orig = FitsImage2D::synthetic_jades_f200w_stamp(48);
    let bytes = orig.to_fits_f32_bytes();
    assert_eq!(bytes.len() % 2880, 0);
    let parsed = FitsImage2D::from_bytes(&bytes).expect("roundtrip FITS parse");
    assert_eq!(parsed.width, 48);
    assert_eq!(parsed.height, 48);
    let phot = measure_aperture_photometry(&parsed, 24.0, 24.0, 6.0, 10.0, 15.0, 28.08);
    assert!(phot.snr > 12.0);

    let db = WorkstationDb::open_or_memory(None).expect("sqlite mem");
    let mut ws = WorksetState::default();
    db.save_slot(2, &mut ws).expect("save slot 2");
    let loaded = db.load_slot(2).expect("load slot 2").expect("present");
    assert_eq!(loaded.sha256_digest, ws.sha256_digest);
}

#[test]
fn test_mcmc_convergence_diagnostics_and_csv_export() {
    use crate::cosmology::{format_mcmc_posterior_csv, run_affine_ensemble_mcmc, CosmoParams};
    use crate::models::CosmoDatasetCombo;

    let seed = CosmoParams {
        h0: 67.97,
        omega_m: 0.307,
        w0: -0.83,
        wa: -0.75,
        ..CosmoParams::default()
    };
    let post = run_affine_ensemble_mcmc(&seed, CosmoDatasetCombo::DesiCmbPantheonPlus, 24, 100);
    for d in 0..4 {
        assert!(post.split_r_hat[d].is_finite() && post.split_r_hat[d] >= 1.0);
        assert!(post.effective_sample_size[d].is_finite() && post.effective_sample_size[d] >= 1.0);
        assert!(post.q16[d] <= post.q50[d] && post.q50[d] <= post.q84[d]);
        assert!((post.corr_matrix[d][d] - 1.0).abs() < 1e-12);
        for j in 0..4 {
            assert!((post.corr_matrix[d][j] - post.corr_matrix[j][d]).abs() < 1e-12);
            assert!((-1.0..=1.0).contains(&post.corr_matrix[d][j]));
        }
    }
    assert!(post.pivot_redshift_zp.is_finite() && post.pivot_redshift_zp >= 0.0);
    assert!(post.pivot_w_p.is_finite());

    let csv = format_mcmc_posterior_csv(&post);
    assert!(csv.starts_with("parameter,mean,std_dev,q16,q50,q84,"));
    assert_eq!(csv.lines().count(), 5);
}

#[test]
fn test_cosmology_distances_and_lcdm_vs_cpl_comparison() {
    use crate::cosmology::{
        compute_cosmology_model_comparison, format_cosmo_comparison_csv,
        format_cosmo_comparison_json, CosmoParams,
    };

    let lcdm = CosmoParams::default();
    // Flat LCDM deceleration parameter q0 = 0.5 * Omega_m - Omega_Lambda ~ -0.5275
    let q0 = lcdm.deceleration_q(0.0);
    assert!((-0.65..=-0.45).contains(&q0), "Expected accelerating LCDM q0, got {q0}");
    // Etherington distance duality: D_L(z) = (1 + z)^2 * D_A(z)
    let z = 1.0;
    let dl = lcdm.dl_mpc(z);
    let da = lcdm.da_mpc(z);
    assert!((dl - (1.0 + z).powi(2) * da).abs() < 1e-6);
    let lb = lcdm.lookback_time_gyr(1.0);
    assert!(lb > 7.0 && lb < 8.6, "Expected z=1 lookback time ~7.9 Gyr, got {lb}");

    let cpl = CosmoParams {
        h0: 67.97,
        omega_m: 0.307,
        w0: -0.83,
        wa: -0.75,
        ..CosmoParams::default()
    };
    let audit = compute_cosmology_model_comparison(&cpl);
    assert_eq!(audit.rows.len(), 5);
    assert!(audit.max_wilks_sigma > 0.0);
    let json = format_cosmo_comparison_json(&audit);
    assert!(json.contains("\"wilks_preference_sigma\""));
    let csv = format_cosmo_comparison_csv(&audit);
    assert_eq!(csv.lines().count(), 6);
}
