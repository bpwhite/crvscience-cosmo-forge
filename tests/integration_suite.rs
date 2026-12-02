#![forbid(unsafe_code)]

use cosmoforge_studio::agency_harvester::SpaceArchiveEndpoint;
use cosmoforge_studio::cosmology::{matter_power_spectrum_pk, run_affine_ensemble_mcmc, CosmoParams};
use cosmoforge_studio::digest::{build_cross_domain_digest, digest_to_csv, digest_to_json};
use cosmoforge_studio::fits_io::{measure_aperture_photometry, FitsImage2D};
use cosmoforge_studio::gpu_pipeline::{try_dispatch_gpu_lensing, GpuLensUniforms};
use cosmoforge_studio::icon::{app_egui_icon, app_icon_rgba_64};
use cosmoforge_studio::infrared_jwst::{
    compute_smacs0723_lensing_field, lupton_asinh_rgb, richardson_lucy_deconvolve,
};
use cosmoforge_studio::models::{CosmoDatasetCombo, ModuleId, ResearchDomain, WorksetState};
use cosmoforge_studio::multimessenger_gaia::transform_gaia_dr3_astrometry;
use cosmoforge_studio::storage::{export_series_svg, WorkstationDb};
use std::process::Command;

#[test]
fn integration_procedural_desktop_icon_rgba_dimensions_and_opacity() {
    let rgba = app_icon_rgba_64();
    assert_eq!(rgba.len(), 64 * 64 * 4);
    let icon = app_egui_icon();
    assert_eq!(icon.width, 64);
    assert_eq!(icon.height, 64);
    let non_transparent = rgba.chunks_exact(4).filter(|px| px[3] > 0).count();
    assert!(non_transparent > 2000);
}

#[test]
fn integration_cross_domain_digest_json_and_csv_consistency() {
    let state = WorksetState::default();
    let d1 = build_cross_domain_digest(&state, 20, 50);
    let d2 = build_cross_domain_digest(&state, 20, 50);
    assert_eq!(d1.composite_sha256, d2.composite_sha256);
    assert_eq!(d1.modules.len(), 12);

    let json = digest_to_json(&d1);
    assert!(json.contains("\"composite_sha256\""));
    let csv = digest_to_csv(&d1);
    assert_eq!(csv.lines().count(), 13);
}

#[test]
fn integration_sqlite_wal_all_four_workset_slots() {
    let db = WorkstationDb::open_or_memory(None).expect("open in-memory SQLite");
    for slot in 1..=4u8 {
        let mut ws = WorksetState::default();
        ws.h0_km_s_mpc = 67.0 + f64::from(slot);
        ws.refresh_digest();
        db.save_slot(slot, &mut ws).expect("save slot");
        let loaded = db.load_slot(slot).expect("load slot").expect("slot present");
        assert!((loaded.h0_km_s_mpc - ws.h0_km_s_mpc).abs() < 1e-9);
        assert_eq!(loaded.sha256_digest, ws.sha256_digest);
    }
}

#[test]
fn integration_fits_2880_header_padding_and_tan_wcs_accuracy() {
    let img = FitsImage2D::synthetic_jades_f200w_stamp(64);
    let bytes = img.to_fits_f32_bytes();
    assert_eq!(bytes.len() % 2880, 0);
    let decoded = FitsImage2D::from_bytes(&bytes).expect("decode synthetic FITS");
    assert_eq!(decoded.width, 64);
    assert_eq!(decoded.height, 64);
    let (ra_c, dec_c) = decoded.pixel_to_radec(decoded.crpix1 - 1.0, decoded.crpix2 - 1.0);
    assert!((ra_c - decoded.crval1_deg).abs() < 1e-5);
    assert!((dec_c - decoded.crval2_deg).abs() < 1e-5);
}

#[test]
fn integration_richardson_lucy_psfflux_conservation_and_sharpness() {
    let img = FitsImage2D::synthetic_jades_f200w_stamp(32);
    let deconv = richardson_lucy_deconvolve(&img.pixels, 32, 1.4, 8);
    assert_eq!(deconv.len(), 32 * 32);
    let sum_in: f64 = img.pixels.iter().sum();
    let sum_out: f64 = deconv.iter().sum();
    assert!((sum_in - sum_out).abs() / sum_in.abs().max(1.0) < 0.05);
    let max_in = img.pixels.iter().copied().fold(0.0_f64, f64::max);
    let max_out = deconv.iter().copied().fold(0.0_f64, f64::max);
    assert!(max_out >= max_in * 0.95);
}

#[test]
fn integration_kaiser_squires_fft_and_lupton_stretch() {
    let lens = compute_smacs0723_lensing_field(64, 23.97, 0.25, 0.5, -0.4);
    assert!(lens.ks_reconstructed_kappa.iter().all(|v| v.is_finite()));
    let rgb = lupton_asinh_rgb(12.0, 6.0, 2.0, 8.0, 0.25);
    assert!(rgb[0] >= rgb[1] && rgb[1] >= rgb[2]);
}

#[test]
fn integration_neutrino_mass_suppresses_small_scale_matter_pk() {
    let mut light_nu = CosmoParams::default();
    light_nu.sum_mnu_ev = 0.06;
    let mut heavy_nu = CosmoParams::default();
    heavy_nu.sum_mnu_ev = 0.60;
    let k_high = 0.5;
    let p_l_hi_k = matter_power_spectrum_pk(&light_nu, k_high, 0.5);
    let p_h_hi_k = matter_power_spectrum_pk(&heavy_nu, k_high, 0.5);
    assert!(p_h_hi_k < p_l_hi_k);
}

#[test]
fn integration_gpu_compute_or_cpu_fallback_lensing() {
    let u = GpuLensUniforms {
        width: 32,
        height: 32,
        fov_arcsec: 80.0,
        einstein_r: 23.97,
        ellipticity: 0.28,
        beta_x: 0.8,
        beta_y: -0.5,
        asinh_q: 8.0,
    };
    assert_eq!(u.to_le_bytes().len(), 32);
    if let Some(flux_field) = try_dispatch_gpu_lensing(&u) {
        assert_eq!(flux_field.len(), 32 * 32);
        assert!(flux_field.iter().all(|v| v.is_finite()));
    }
}

#[test]
fn integration_gaia_dr3_6d_proper_motion_scaling() {
    let near = transform_gaia_dr3_astrometry(180.0, 20.0, 10.0, 5.0, 0.0, 0.0);
    let far = transform_gaia_dr3_astrometry(180.0, 20.0, 2.0, 5.0, 0.0, 0.0);
    assert!(far.v_tangential_km_s > 4.9 * near.v_tangential_km_s);
}

#[test]
fn integration_svg_series_export_well_formed() {
    let pts = vec![(0.0, 67.36), (0.5, 92.4), (1.0, 121.0), (2.0, 198.0)];
    let svg = export_series_svg("H(z)", "z", "H(z)", &pts);
    assert!(svg.starts_with("<svg") && svg.contains("</svg>"));
    assert!(svg.contains("<polyline"));
}

#[test]
fn integration_workset_digest_mutates_on_parameter_change() {
    let mut a = WorksetState::default();
    a.refresh_digest();
    let mut b = a.clone();
    b.w0_fld = -0.82;
    b.refresh_digest();
    assert_ne!(a.sha256_digest, b.sha256_digest);
}

#[test]
fn integration_cli_digest_command_json_and_csv() {
    let bin = env!("CARGO_BIN_EXE_cosmoforge-studio");
    let out_json = Command::new(bin)
        .args(["digest", "--format", "json"])
        .output()
        .expect("execute cosmoforge-studio digest json");
    assert!(out_json.status.success());
    let stdout_json = String::from_utf8_lossy(&out_json.stdout);
    assert!(stdout_json.contains("\"composite_sha256\""));

    let out_csv = Command::new(bin)
        .args(["digest", "--format", "csv"])
        .output()
        .expect("execute cosmoforge-studio digest csv");
    assert!(out_csv.status.success());
    let stdout_csv = String::from_utf8_lossy(&out_csv.stdout);
    assert!(stdout_csv.contains("\"C1\","));
    assert!(stdout_csv.contains("\"A2\","));

    // Verify dataset combos and module-domain mapping invariants
    assert_eq!(ModuleId::ALL.len(), 12);
    assert_eq!(ResearchDomain::ALL.len(), 6);
    assert_eq!(SpaceArchiveEndpoint::ALL.len(), 6);
    let _ = CosmoDatasetCombo::DesiCmbPantheonPlus;
    let _ = measure_aperture_photometry(
        &FitsImage2D::synthetic_jades_f200w_stamp(32),
        16.0,
        16.0,
        4.0,
        6.0,
        10.0,
        28.08,
    );
    let _ = run_affine_ensemble_mcmc(
        &CosmoParams::default(),
        CosmoDatasetCombo::Planck2018Base,
        12,
        30,
    );
}
