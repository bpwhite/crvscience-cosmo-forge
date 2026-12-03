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
//! `cosmoforge-studio` v1.0.0 — Entry point supporting both the `eframe`/`egui` `0.31`
//! graduate desktop workstation and headless `clap` `4.5` research CLI pipelines.

use clap::{Parser, Subcommand};
use cosmoforge_studio::agency_harvester::{execute_live_archive_query, SpaceArchiveEndpoint};
use cosmoforge_studio::cosmology::{
    compute_cosmology_model_comparison, evaluate_cosmo_likelihood, format_cosmo_comparison_csv,
    format_cosmo_comparison_json, format_mcmc_posterior_csv, run_affine_ensemble_mcmc, CosmoParams,
};
use cosmoforge_studio::digest::{build_cross_domain_digest, digest_to_csv, digest_to_json};
use cosmoforge_studio::fits_io::{measure_aperture_photometry, FitsImage2D};
use cosmoforge_studio::gpu_pipeline::{try_dispatch_gpu_lensing, GpuLensUniforms};
use cosmoforge_studio::gui::CosmoForgeApp;
use cosmoforge_studio::icon::app_egui_icon;
use cosmoforge_studio::infrared_jwst::compute_smacs0723_lensing_field;
use cosmoforge_studio::models::{
    desi_2024_dr1_bao_catalog, CosmoDatasetCombo, ModuleId, WorksetState,
};
use cosmoforge_studio::multimessenger_gaia::analyze_gw170817_standard_siren;
use cosmoforge_studio::planetary_exo::retrieve_wasp39b_transmission_spectrum;
use cosmoforge_studio::xray_heasarc::analyze_bullet_cluster;
use std::path::PathBuf;
use std::time::Instant;

#[derive(Parser, Debug)]
#[command(
    name = "cosmoforge-studio",
    version = "1.0.0",
    about = "Graduate-level safe-Rust multi-messenger astrophysics, cosmology, X-ray/IR telescope & planetary science workbench"
)]
struct Cli {
    #[arg(long)]
    skip_hub: bool,
    #[command(subcommand)]
    command: Option<Commands>,
}

#[derive(Subcommand, Debug)]
enum Commands {
    Gui { #[arg(long)] skip_hub: bool },
    List,
    Mcmc {
        #[arg(long, default_value_t = 48)]
        walkers: usize,
        #[arg(long, default_value_t = 300)]
        steps: usize,
        #[arg(long, default_value = "desi-cmb-pantheon")]
        dataset: String,
        #[arg(long)]
        export_json: Option<PathBuf>,
        #[arg(long)]
        export_csv: Option<PathBuf>,
    },
    /// Compare flat LCDM (w0=-1, wa=0) vs CPL w0waCDM across all 5 canonical cosmological datasets.
    CosmoCompare {
        #[arg(long, default_value_t = -0.83)]
        w0: f64,
        #[arg(long, default_value_t = -0.75)]
        wa: f64,
        #[arg(long, default_value = "json")]
        format: String,
        #[arg(long)]
        out: Option<PathBuf>,
    },
    Lens {
        #[arg(long, default_value_t = 128)]
        grid: usize,
        #[arg(long, default_value_t = 23.97)]
        einstein_arcsec: f64,
    },
    Xray {
        #[arg(long, default_value_t = 17.4)]
        kt_kev: f64,
        #[arg(long, default_value_t = 2.95)]
        mach: f64,
    },
    Exoplanet {
        #[arg(long, default_value_t = 1100.0)]
        temp_k: f64,
        #[arg(long, default_value_t = 7.8)]
        metallicity: f64,
        #[arg(long, default_value_t = 4.5)]
        so2_ppm: f64,
    },
    Siren {
        #[arg(long, default_value_t = 1.188)]
        chirp_mass: f64,
        #[arg(long, default_value_t = 40.0)]
        distance_mpc: f64,
    },
    FitsInspect {
        #[arg(long)]
        input: Option<PathBuf>,
        #[arg(long, default_value_t = 6.5)]
        aperture: f64,
        #[arg(long)]
        export_fits: Option<PathBuf>,
    },
    Ingest {
        #[arg(long, default_value = "gwosc")]
        archive: String,
    },
    Bench,
    Digest {
        #[arg(long, default_value = "json")]
        format: String,
        #[arg(long)]
        out: Option<PathBuf>,
    },
}

fn launch_gui(skip_hub: bool) -> Result<(), eframe::Error> {
    let options = eframe::NativeOptions {
        viewport: egui::ViewportBuilder::default()
            .with_inner_size([1440.0, 880.0])
            .with_min_inner_size([1024.0, 680.0])
            .with_icon(app_egui_icon())
            .with_title("CosmoForge Studio v1.0.0 — Graduate Astrophysics & Cosmology Workbench"),
        ..Default::default()
    };
    eframe::run_native(
        "CosmoForge Studio v1.0.0",
        options,
        Box::new(move |cc| Ok(Box::new(CosmoForgeApp::new(cc, skip_hub)))),
    )
}

fn main() {
    let cli = Cli::parse();
    match cli.command {
        None => {
            if let Err(e) = launch_gui(cli.skip_hub) {
                eprintln!("GUI initialization error: {e}");
            }
        }
        Some(Commands::Gui { skip_hub }) => {
            if let Err(e) = launch_gui(skip_hub || cli.skip_hub) {
                eprintln!("GUI initialization error: {e}");
            }
        }
        Some(Commands::List) => {
            println!("CosmoForge Studio v1.0.0 — 12 Graduate Analytical Modules");
            for m in ModuleId::ALL {
                println!("  [{:<2}] {:<48} | {}", m.code(), m.title(), m.open_problem());
            }
        }
        Some(Commands::Mcmc { walkers, steps, dataset, export_json, export_csv }) => {
            let combo = match dataset.as_str() {
                "planck" => CosmoDatasetCombo::Planck2018Base,
                "desi-only" => CosmoDatasetCombo::DesiDr1BaoOnly,
                "desi-cmb-desy5" => CosmoDatasetCombo::DesiCmbDesSn5Yr,
                "shoes" => CosmoDatasetCombo::ShoesDirectPrior,
                _ => CosmoDatasetCombo::DesiCmbPantheonPlus,
            };
            let seed = CosmoParams { h0: 67.97, omega_m: 0.307, w0: -0.83, wa: -0.75, ..CosmoParams::default() };
            let t0 = Instant::now();
            let post = run_affine_ensemble_mcmc(&seed, combo, walkers, steps);
            let fit = evaluate_cosmo_likelihood(&seed, combo, &desi_2024_dr1_bao_catalog());
            println!("Dataset: {} ({:.2} ms, acc {:.1}%)", combo.label(), t0.elapsed().as_secs_f64() * 1000.0, post.acceptance_rate * 100.0);
            println!(
                "H0 = {:.2} +/- {:.2} [68% {:.2}..{:.2}, R_hat={:.3}, ESS={:.0}] | Omega_m = {:.4} +/- {:.4} | w0 = {:.3} +/- {:.3} | wa = {:.3} +/- {:.3} | r(w0,wa) = {:.3} | z_p = {:.2} (w_p = {:.3}) | BAO chi^2 = {:.2}",
                post.mean[0], post.std_dev[0], post.q16[0], post.q84[0], post.split_r_hat[0], post.effective_sample_size[0],
                post.mean[1], post.std_dev[1],
                post.mean[2], post.std_dev[2],
                post.mean[3], post.std_dev[3],
                post.corr_matrix[2][3], post.pivot_redshift_zp, post.pivot_w_p, fit.chi2_bao
            );
            if let Some(path) = export_json {
                if let Ok(js) = serde_json::to_string_pretty(&post) {
                    let _ = std::fs::write(&path, js);
                }
            }
            if let Some(path) = export_csv {
                let _ = std::fs::write(&path, format_mcmc_posterior_csv(&post));
            }
        }
        Some(Commands::CosmoCompare { w0, wa, format, out }) => {
            let params = CosmoParams { h0: 67.97, omega_m: 0.307, w0, wa, ..CosmoParams::default() };
            let audit = compute_cosmology_model_comparison(&params);
            let payload = if format.eq_ignore_ascii_case("csv") {
                format_cosmo_comparison_csv(&audit)
            } else {
                format_cosmo_comparison_json(&audit)
            };
            if let Some(path) = out {
                if let Err(e) = std::fs::write(&path, &payload) {
                    eprintln!("Failed to write cosmo comparison '{}': {e}", path.display());
                    std::process::exit(1);
                }
                println!(
                    "Wrote LCDM vs w0waCDM comparison ({} datasets, max Wilks {:.2} sigma) to {}",
                    audit.rows.len(),
                    audit.max_wilks_sigma,
                    path.display()
                );
            } else {
                println!("{payload}");
            }
        }
        Some(Commands::Lens { grid, einstein_arcsec }) => {
            let u = GpuLensUniforms {
                width: grid as u32, height: grid as u32, fov_arcsec: 80.0,
                einstein_r: einstein_arcsec as f32, ellipticity: 0.24, beta_x: 2.2, beta_y: -1.4, asinh_q: 8.5,
            };
            let gpu_hit = try_dispatch_gpu_lensing(&u).is_some();
            let res = compute_smacs0723_lensing_field(grid, einstein_arcsec, 0.24, 2.2, -1.4);
            println!("SMACS 0723 Lensing ({}x{}, wgpu={}): Peak mu = {:.2}x, M(<R_E) = {:.2}e13 M_sun", res.grid_n, res.grid_n, gpu_hit, res.peak_magnification, res.enclosed_mass_1e13_msun);
        }
        Some(Commands::Xray { kt_kev, mach }) => {
            let res = analyze_bullet_cluster(kt_kev, mach, 150.0, 0.28);
            println!("Bullet Cluster: v_shock = {:.0} km/s, rho2/rho1 = {:.2}, SIDM sigma/m < {:.2} cm^2/g", res.shock_velocity_km_s, res.density_jump_ratio, res.sidm_upper_bound_cm2_g);
        }
        Some(Commands::Exoplanet { temp_k, metallicity, so2_ppm }) => {
            let res = retrieve_wasp39b_transmission_spectrum(temp_k, metallicity, so2_ppm, 1.0, 2.5);
            println!("WASP-39b: H = {:.1} km | chi^2 = {:.2}/{} dof | SO2 = {:.2} sigma", res.scale_height_km, res.chi2, res.dof, res.so2_detection_sigma);
        }
        Some(Commands::Siren { chirp_mass, distance_mpc }) => {
            let res = analyze_gw170817_standard_siren(chirp_mass, distance_mpc, 152.0, 3017.0, 150.0);
            println!("GW170817 + NGC 4993: SNR = {:.1} | H0 = {:.1} [{:.1}, {:.1}] km/s/Mpc", res.matched_filter_snr, res.h0_map_km_s_mpc, res.h0_ci68_low, res.h0_ci68_high);
        }
        Some(Commands::FitsInspect { input, aperture, export_fits }) => {
            let img = match input {
                Some(p) => match std::fs::read(&p) {
                    Ok(bytes) => match FitsImage2D::from_bytes(&bytes) {
                        Ok(parsed) => parsed,
                        Err(e) => {
                            eprintln!("FITS parse error for '{}': {e}", p.display());
                            std::process::exit(1);
                        }
                    },
                    Err(e) => {
                        eprintln!("Failed to read FITS file '{}': {e}", p.display());
                        std::process::exit(1);
                    }
                },
                None => FitsImage2D::synthetic_jades_f200w_stamp(64),
            };
            let phot = measure_aperture_photometry(&img, (img.width as f64) * 0.5, (img.height as f64) * 0.5, aperture, 10.0, 15.0, 28.08);
            println!("FITS '{}' ({}x{}): RA={:.5}, Dec={:.5} | SNR={:.2} | m_AB={:.2}", img.object_name, img.width, img.height, phot.ra_deg, phot.dec_deg, phot.snr, phot.ab_magnitude);
            if let Some(out_p) = export_fits {
                if let Err(e) = std::fs::write(&out_p, img.to_fits_f32_bytes()) {
                    eprintln!("Failed to write FITS file '{}': {e}", out_p.display());
                    std::process::exit(1);
                }
            }
        }
        Some(Commands::Ingest { archive }) => {
            let ep = match archive.as_str() {
                "gaia" => SpaceArchiveEndpoint::EsaGaiaTap,
                "exoplanet" => SpaceArchiveEndpoint::NasaExoplanetTap,
                "mast" => SpaceArchiveEndpoint::NasaMastJwst,
                "xmm" => SpaceArchiveEndpoint::EsaXmmNewtonXsa,
                _ => SpaceArchiveEndpoint::GwoscGwtcJson,
            };
            match execute_live_archive_query(ep) {
                Ok(r) => println!("{} -> HTTP {} ({} bytes)\n{}", r.endpoint, r.http_status, r.bytes_received, r.payload_preview),
                Err(e) => eprintln!("Live query error: {e}"),
            }
        }
        Some(Commands::Bench) => {
            let cp = CosmoParams::default();
            for &walkers in &[16usize, 32, 64, 128] {
                let t0 = Instant::now();
                let _ = run_affine_ensemble_mcmc(&cp, CosmoDatasetCombo::DesiCmbPantheonPlus, walkers, 160);
                println!("Walkers = {:>3} | {:>10.0} evals/sec", walkers, ((walkers * 160) as f64) / t0.elapsed().as_secs_f64().max(1e-6));
            }
        }
        Some(Commands::Digest { format, out }) => {
            let state = WorksetState::default();
            let digest = build_cross_domain_digest(&state, 24, 60);
            let payload = if format.eq_ignore_ascii_case("csv") {
                digest_to_csv(&digest)
            } else {
                digest_to_json(&digest)
            };
            if let Some(path) = out {
                if let Err(e) = std::fs::write(&path, &payload) {
                    eprintln!("Failed to write digest '{}': {e}", path.display());
                    std::process::exit(1);
                }
                println!(
                    "Wrote cross-domain SHA-256 digest ({}) to {} [{}]",
                    digest.composite_sha256,
                    path.display(),
                    format
                );
            } else {
                println!("{payload}");
            }
        }
    }
}
