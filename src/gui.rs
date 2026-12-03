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
//! Native Desktop Graduate Workstation UI built on `eframe` / `egui` `0.31`
//! (`CornerRadius::same(u8)` / `CornerRadius::ZERO`, persistent menu bar, 6-Domain Launcher Hub,
//! `Ctrl+K` Command Palette, `B` Parallel Scaling Benchmark, `Z` Zen Mode, `F1` Equations Guide).

use crate::agency_harvester::{execute_live_archive_query, SpaceArchiveEndpoint};
use crate::cosmology::{
    compute_cosmology_model_comparison, evaluate_cosmo_likelihood, format_cosmo_comparison_csv,
    format_cosmo_comparison_json, format_mcmc_posterior_csv, matter_power_spectrum_pk,
    run_affine_ensemble_mcmc, BaoFitSummary, CosmoParams, McmcPosteriorResult,
};
use crate::digest::{build_cross_domain_digest, digest_to_csv, digest_to_json};
use crate::fits_io::{measure_aperture_photometry, AperturePhotometryResult, FitsImage2D};
use crate::infrared_jwst::{
    compute_smacs0723_lensing_field, fit_jades_lya_redshift, jades_gs_z14_0_nircam_sed,
    CosmicDawnFitResult, LensingFieldResult,
};
use crate::models::{
    desi_2024_dr1_bao_catalog, HaloProfileKind, ModuleId, ResearchDomain, WorksetState,
};
use crate::multimessenger_gaia::{
    analyze_gw170817_standard_siren, compute_galactic_rotation_curve, GalacticHaloFit,
    StandardSirenResult,
};
use crate::planetary_exo::{
    analyze_mars_mola_and_sharad, mars_mola_landmarks, retrieve_wasp39b_transmission_spectrum,
    MarsGeophysicsResult, Wasp39bRetrievalSummary,
};
use crate::storage::{export_series_svg, WorkstationDb};
use crate::xray_heasarc::{
    analyze_bullet_cluster, scan_xray_sterile_neutrino_line, BulletClusterAnalysis,
    SterileNeutrinoScanResult,
};
use egui::{Color32, CornerRadius, Pos2, Rect, RichText, Stroke, StrokeKind, Vec2};
use std::path::Path;
use std::time::Instant;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AppScreen {
    LauncherHub,
    Workstation,
}

pub struct CosmoForgeApp {
    pub screen: AppScreen,
    pub state: WorksetState,
    pub db: WorkstationDb,
    pub show_left_dock: bool,
    pub show_right_dock: bool,
    pub zen_mode: bool,
    pub show_cmd_palette: bool,
    pub cmd_query: String,
    pub cmd_selected: usize,
    pub show_bench_modal: bool,
    pub bench_results: Vec<(usize, f64)>,
    pub show_help_modal: bool,
    pub selected_endpoint: SpaceArchiveEndpoint,
    pub status_banner: String,
    pub cosmo_fit: BaoFitSummary,
    pub mcmc_post: McmcPosteriorResult,
    pub jades_fit: CosmicDawnFitResult,
    pub lens_field: LensingFieldResult,
    pub bullet_res: BulletClusterAnalysis,
    pub xray_scan: SterileNeutrinoScanResult,
    pub mars_res: MarsGeophysicsResult,
    pub wasp39_res: Wasp39bRetrievalSummary,
    pub siren_res: StandardSirenResult,
    pub halo_res: GalacticHaloFit,
    pub fits_stamp: FitsImage2D,
    pub phot_res: AperturePhotometryResult,
    pub last_tap_preview: String,
}

impl CosmoForgeApp {
    pub fn new(_cc: &eframe::CreationContext<'_>, skip_hub: bool) -> Self {
        let db = WorkstationDb::open_or_memory(Some(Path::new("cosmoforge_studio.sqlite3")))
            .unwrap_or_else(|_| WorkstationDb::open_or_memory(None).expect("in-memory sqlite"));
        let state = WorksetState::default();
        let fits_stamp = FitsImage2D::synthetic_jades_f200w_stamp(64);
        let phot_res = measure_aperture_photometry(
            &fits_stamp,
            32.0,
            32.0,
            state.aperture_radius_px,
            state.annulus_inner_px,
            state.annulus_outer_px,
            28.08,
        );
        let cosmo_p = Self::cosmo_params_from(&state);
        let catalog = desi_2024_dr1_bao_catalog();
        let cosmo_fit = evaluate_cosmo_likelihood(&cosmo_p, state.cosmo_combo, &catalog);
        let mcmc_post = run_affine_ensemble_mcmc(&cosmo_p, state.cosmo_combo, 24, 80);

        let mut app = Self {
            screen: if skip_hub {
                AppScreen::Workstation
            } else {
                AppScreen::LauncherHub
            },
            jades_fit: fit_jades_lya_redshift(state.jades_x_hi, state.jades_uv_slope_beta),
            lens_field: compute_smacs0723_lensing_field(
                64,
                state.smacs_einstein_arcsec,
                state.smacs_ellipticity,
                state.source_beta_x_arcsec,
                state.source_beta_y_arcsec,
            ),
            bullet_res: analyze_bullet_cluster(
                state.bullet_kt_kev,
                state.bullet_mach,
                state.bullet_offset_kpc,
                state.bullet_surface_density_g_cm2,
            ),
            xray_scan: scan_xray_sterile_neutrino_line(
                state.bullet_kt_kev,
                0.0179,
                state.sterile_mass_kev,
                state.sterile_sin2_2theta_1e11,
            ),
            mars_res: analyze_mars_mola_and_sharad(
                state.mars_crust_density_kg_m3,
                state.mars_mantle_density_kg_m3,
                state.sharad_two_way_us,
                state.sharad_layer_depth_m,
            ),
            wasp39_res: retrieve_wasp39b_transmission_spectrum(
                state.wasp39_temp_k,
                state.wasp39_metallicity_solar,
                state.wasp39_so2_ppm,
                state.wasp39_co2_scale,
                state.wasp39_cloud_mbar,
            ),
            siren_res: analyze_gw170817_standard_siren(
                state.gw_chirp_mass_msun,
                state.gw_distance_mpc,
                state.gw_inclination_deg,
                state.ngc4993_v_rec_km_s,
                state.ngc4993_sigma_pec_km_s,
            ),
            halo_res: compute_galactic_rotation_curve(
                state.halo_kind,
                state.halo_vmax_km_s,
                state.halo_rs_kpc,
                state.disk_mass_1e10_msun,
            ),
            state,
            db,
            show_left_dock: true,
            show_right_dock: true,
            zen_mode: false,
            show_cmd_palette: false,
            cmd_query: String::new(),
            cmd_selected: 0,
            show_bench_modal: false,
            bench_results: Vec::new(),
            show_help_modal: false,
            selected_endpoint: SpaceArchiveEndpoint::GwoscGwtcJson,
            status_banner: "Ready — Grounded Planck 2018 + DESI 2024 DR1 + JWST + Chandra + MOLA + LVK baseline active.".to_string(),
            cosmo_fit,
            mcmc_post,
            fits_stamp,
            phot_res,
            last_tap_preview: String::new(),
        };
        app.recompute_active_fast();
        app
    }

    fn cosmo_params_from(s: &WorksetState) -> CosmoParams {
        CosmoParams {
            h0: s.h0_km_s_mpc,
            omega_m: s.omega_m,
            omega_b_h2: s.omega_b_h2,
            omega_k: 0.0,
            w0: s.w0_fld,
            wa: s.wa_fld,
            rd_mpc: s.rd_mpc,
            sigma8: s.sigma8_0,
            sum_mnu_ev: s.sum_mnu_ev,
        }
    }

    pub fn recompute_active_fast(&mut self) {
        self.state.refresh_digest();
        let cp = Self::cosmo_params_from(&self.state);
        self.cosmo_fit =
            evaluate_cosmo_likelihood(&cp, self.state.cosmo_combo, &desi_2024_dr1_bao_catalog());
        self.jades_fit =
            fit_jades_lya_redshift(self.state.jades_x_hi, self.state.jades_uv_slope_beta);
        self.lens_field = compute_smacs0723_lensing_field(
            64,
            self.state.smacs_einstein_arcsec,
            self.state.smacs_ellipticity,
            self.state.source_beta_x_arcsec,
            self.state.source_beta_y_arcsec,
        );
        self.bullet_res = analyze_bullet_cluster(
            self.state.bullet_kt_kev,
            self.state.bullet_mach,
            self.state.bullet_offset_kpc,
            self.state.bullet_surface_density_g_cm2,
        );
        self.xray_scan = scan_xray_sterile_neutrino_line(
            self.state.bullet_kt_kev,
            0.0179,
            self.state.sterile_mass_kev,
            self.state.sterile_sin2_2theta_1e11,
        );
        self.mars_res = analyze_mars_mola_and_sharad(
            self.state.mars_crust_density_kg_m3,
            self.state.mars_mantle_density_kg_m3,
            self.state.sharad_two_way_us,
            self.state.sharad_layer_depth_m,
        );
        self.wasp39_res = retrieve_wasp39b_transmission_spectrum(
            self.state.wasp39_temp_k,
            self.state.wasp39_metallicity_solar,
            self.state.wasp39_so2_ppm,
            self.state.wasp39_co2_scale,
            self.state.wasp39_cloud_mbar,
        );
        self.siren_res = analyze_gw170817_standard_siren(
            self.state.gw_chirp_mass_msun,
            self.state.gw_distance_mpc,
            self.state.gw_inclination_deg,
            self.state.ngc4993_v_rec_km_s,
            self.state.ngc4993_sigma_pec_km_s,
        );
        self.halo_res = compute_galactic_rotation_curve(
            self.state.halo_kind,
            self.state.halo_vmax_km_s,
            self.state.halo_rs_kpc,
            self.state.disk_mass_1e10_msun,
        );
        self.phot_res = measure_aperture_photometry(
            &self.fits_stamp,
            (self.fits_stamp.width as f64) * 0.5,
            (self.fits_stamp.height as f64) * 0.5,
            self.state.aperture_radius_px,
            self.state.annulus_inner_px,
            self.state.annulus_outer_px,
            28.08,
        );
    }

    fn run_mcmc_chains(&mut self) {
        let t0 = Instant::now();
        let cp = Self::cosmo_params_from(&self.state);
        self.mcmc_post = run_affine_ensemble_mcmc(
            &cp,
            self.state.cosmo_combo,
            self.state.mcmc_walkers,
            self.state.mcmc_steps,
        );
        self.status_banner = format!(
            "Affine Ensemble MCMC completed in {:.1} ms — H0 = {:.2} +/- {:.2} km/s/Mpc, w0 = {:.3}, wa = {:.3} (acc {:.0}%)",
            t0.elapsed().as_secs_f64() * 1000.0,
            self.mcmc_post.mean[0],
            self.mcmc_post.std_dev[0],
            self.mcmc_post.mean[2],
            self.mcmc_post.mean[3],
            self.mcmc_post.acceptance_rate * 100.0
        );
    }

    fn handle_hotkeys(&mut self, ctx: &egui::Context) {
        ctx.input(|i| {
            if (i.modifiers.command || i.modifiers.ctrl) && i.key_pressed(egui::Key::K) {
                self.show_cmd_palette = !self.show_cmd_palette;
                if self.show_cmd_palette {
                    self.cmd_selected = 0;
                }
            }
            if !i.modifiers.any() {
                if i.key_pressed(egui::Key::H) {
                    self.screen = match self.screen {
                        AppScreen::LauncherHub => AppScreen::Workstation,
                        AppScreen::Workstation => AppScreen::LauncherHub,
                    };
                }
                if i.key_pressed(egui::Key::Z) {
                    self.zen_mode = !self.zen_mode;
                }
                if i.key_pressed(egui::Key::B) {
                    self.show_bench_modal = !self.show_bench_modal;
                }
                if i.key_pressed(egui::Key::F1) {
                    self.show_help_modal = !self.show_help_modal;
                }
                if i.key_pressed(egui::Key::F5) {
                    let _ = self.db.save_slot(1, &mut self.state);
                    self.status_banner = "Saved workset to SQLite WAL Slot 1 (F5).".to_string();
                }
                if i.key_pressed(egui::Key::F9) {
                    if let Ok(Some(ws)) = self.db.load_slot(1) {
                        self.state = ws;
                        self.recompute_active_fast();
                        self.status_banner = "Restored workset from SQLite WAL Slot 1 (F9).".to_string();
                    }
                }
            }
        });
    }

    fn draw_series_canvas(
        ui: &mut egui::Ui,
        title: &str,
        pts: &[(f64, f64)],
        accent: Color32,
        obs_pts: &[(f64, f64, f64)],
    ) {
        let desired = Vec2::new(ui.available_width().max(320.0), 320.0);
        let (rect, _resp) = ui.allocate_exact_size(desired, egui::Sense::hover());
        let painter = ui.painter_at(rect);
        painter.rect_filled(rect, CornerRadius::same(8), Color32::from_rgb(11, 17, 30));
        painter.rect_stroke(
            rect,
            CornerRadius::same(8),
            Stroke::new(1.0_f32, Color32::from_rgb(45, 62, 90)),
            StrokeKind::Inside,
        );

        let plot = Rect::from_min_max(
            Pos2::new(rect.left() + 52.0, rect.top() + 34.0),
            Pos2::new(rect.right() - 20.0, rect.bottom() - 32.0),
        );

        painter.text(
            Pos2::new(rect.left() + 14.0, rect.top() + 10.0),
            egui::Align2::LEFT_TOP,
            title,
            egui::FontId::proportional(14.0),
            Color32::from_rgb(226, 232, 240),
        );

        if pts.is_empty() {
            return;
        }
        let mut min_x = pts.iter().map(|p| p.0).fold(f64::INFINITY, f64::min);
        let mut max_x = pts.iter().map(|p| p.0).fold(f64::NEG_INFINITY, f64::max);
        let mut min_y = pts.iter().map(|p| p.1).fold(f64::INFINITY, f64::min);
        let mut max_y = pts.iter().map(|p| p.1).fold(f64::NEG_INFINITY, f64::max);
        for &(ox, oy, oe) in obs_pts {
            min_x = min_x.min(ox);
            max_x = max_x.max(ox);
            min_y = min_y.min(oy - oe);
            max_y = max_y.max(oy + oe);
        }
        let dx = (max_x - min_x).abs().max(1e-9);
        let dy = (max_y - min_y).abs().max(1e-9) * 1.08;
        let y0 = min_y - 0.04 * dy;

        let map = |x: f64, y: f64| -> Pos2 {
            let px = plot.left() + (((x - min_x) / dx) as f32) * plot.width();
            let py = plot.bottom() - (((y - y0) / dy) as f32) * plot.height();
            Pos2::new(px, py)
        };

        for g in 0..=4 {
            let gy = plot.top() + ((g as f32) / 4.0) * plot.height();
            painter.line_segment(
                [Pos2::new(plot.left(), gy), Pos2::new(plot.right(), gy)],
                Stroke::new(0.8_f32, Color32::from_rgb(25, 36, 56)),
            );
        }

        let line_pts: Vec<Pos2> = pts.iter().map(|&(x, y)| map(x, y)).collect();
        painter.add(egui::Shape::line(line_pts, Stroke::new(2.2_f32, accent)));

        for &(ox, oy, oe) in obs_pts {
            let c = map(ox, oy);
            painter.line_segment(
                [map(ox, oy + oe), map(ox, oy - oe)],
                Stroke::new(1.3_f32, Color32::from_rgb(251, 191, 36)),
            );
            painter.circle_filled(c, 3.6, Color32::from_rgb(251, 191, 36));
        }
    }

    fn draw_heatmap_canvas(
        ui: &mut egui::Ui,
        title: &str,
        grid: &[f64],
        n: usize,
        palette_xray: bool,
    ) {
        let desired = Vec2::new(ui.available_width().max(320.0), 330.0);
        let (rect, _resp) = ui.allocate_exact_size(desired, egui::Sense::hover());
        let painter = ui.painter_at(rect);
        painter.rect_filled(rect, CornerRadius::same(8), Color32::from_rgb(10, 14, 24));
        painter.rect_stroke(
            rect,
            CornerRadius::same(8),
            Stroke::new(1.0_f32, Color32::from_rgb(45, 62, 90)),
            StrokeKind::Inside,
        );
        painter.text(
            Pos2::new(rect.left() + 14.0, rect.top() + 8.0),
            egui::Align2::LEFT_TOP,
            title,
            egui::FontId::proportional(14.0),
            Color32::from_rgb(226, 232, 240),
        );
        if grid.len() < n * n || n == 0 {
            return;
        }
        let side = (rect.height() - 44.0).min(rect.width() - 32.0).max(120.0);
        let origin = Pos2::new(rect.center().x - side * 0.5, rect.top() + 34.0);
        let cell = side / (n as f32);
        let max_v = grid.iter().copied().fold(1e-9_f64, f64::max);
        let min_v = grid.iter().copied().fold(f64::INFINITY, f64::min);
        let span = (max_v - min_v).max(1e-9);

        for y in 0..n {
            for x in 0..n {
                let t = (((grid[y * n + x] - min_v) / span).clamp(0.0, 1.0)).sqrt() as f32;
                let col = if palette_xray {
                    Color32::from_rgb(
                        (255.0 * t.powf(0.85)) as u8,
                        (120.0 * t.powf(1.4)) as u8,
                        (235.0 * (0.35 + 0.65 * t)) as u8,
                    )
                } else {
                    Color32::from_rgb(
                        (250.0 * t.powf(1.2)) as u8,
                        (195.0 * t) as u8,
                        (90.0 + 165.0 * t.sqrt()) as u8,
                    )
                };
                let r = Rect::from_min_size(
                    Pos2::new(origin.x + (x as f32) * cell, origin.y + (y as f32) * cell),
                    Vec2::new(cell + 0.6, cell + 0.6),
                );
                painter.rect_filled(r, CornerRadius::ZERO, col);
            }
        }
    }
}

impl eframe::App for CosmoForgeApp {
    fn update(&mut self, ctx: &egui::Context, _frame: &mut eframe::Frame) {
        let mut visuals = egui::Visuals::dark();
        visuals.panel_fill = Color32::from_rgb(13, 19, 33);
        visuals.window_fill = Color32::from_rgb(17, 24, 39);
        ctx.set_visuals(visuals);

        self.handle_hotkeys(ctx);

        egui::TopBottomPanel::top("top_menu_bar").show(ctx, |ui| {
            egui::menu::bar(ui, |ui| {
                ui.label(
                    RichText::new("COSMOFORGE STUDIO v1.0")
                        .strong()
                        .color(Color32::from_rgb(56, 189, 248)),
                );
                ui.separator();

                ui.menu_button("File", |ui| {
                    if ui.button("Reset Baseline Workset").clicked() {
                        self.state = WorksetState::default();
                        self.recompute_active_fast();
                        ui.close_menu();
                    }
                    ui.separator();
                    for slot in 1..=4u8 {
                        if ui.button(format!("Save SQLite Slot {}", slot)).clicked() {
                            let _ = self.db.save_slot(slot, &mut self.state);
                            self.status_banner = format!("Saved workset to SQLite WAL Slot {}.", slot);
                            ui.close_menu();
                        }
                        if ui.button(format!("Load SQLite Slot {}", slot)).clicked() {
                            if let Ok(Some(ws)) = self.db.load_slot(slot) {
                                self.state = ws;
                                self.recompute_active_fast();
                                self.status_banner = format!("Loaded SQLite WAL Slot {}.", slot);
                            }
                            ui.close_menu();
                        }
                    }
                    ui.separator();
                    if ui.button("Export Workset (.cfworkset.json)").clicked() {
                        if let Ok(js) = serde_json::to_string_pretty(&self.state) {
                            let _ = std::fs::write("cosmoforge_export.cfworkset.json", js);
                            self.status_banner = "Wrote cosmoforge_export.cfworkset.json".to_string();
                        }
                        ui.close_menu();
                    }
                    if ui.button("Export Synthetic JWST FITS Stamp (.fits)").clicked() {
                        let bytes = self.fits_stamp.to_fits_f32_bytes();
                        let _ = std::fs::write("jades_gs_z14_0_stamp.fits", bytes);
                        self.status_banner = "Wrote 2880-byte FITS file jades_gs_z14_0_stamp.fits".to_string();
                        ui.close_menu();
                    }
                    if ui.button("Export Active Plot (.svg)").clicked() {
                        let pts: Vec<(f64, f64)> = (0..60)
                            .map(|i| {
                                let z = (i as f64) * 0.05;
                                (z, Self::cosmo_params_from(&self.state).hubble_z(z))
                            })
                            .collect();
                        let svg = export_series_svg("CosmoForge H(z) Expansion", "Redshift z", "H(z) [km/s/Mpc]", &pts);
                        let _ = std::fs::write("cosmoforge_plot.svg", svg);
                        self.status_banner = "Exported publication vector plot cosmoforge_plot.svg".to_string();
                        ui.close_menu();
                    }
                    if ui.button("Export Cross-Domain SHA-256 Digest (.json)").clicked() {
                        let d = build_cross_domain_digest(&self.state, 24, 60);
                        let js = digest_to_json(&d);
                        let _ = std::fs::write("cosmoforge_digest.json", js);
                        self.status_banner = format!("Wrote cosmoforge_digest.json (SHA-256 {})", &d.composite_sha256[..12]);
                        ui.close_menu();
                    }
                    if ui.button("Export Cross-Domain Digest (.csv)").clicked() {
                        let d = build_cross_domain_digest(&self.state, 24, 60);
                        let csv = digest_to_csv(&d);
                        let _ = std::fs::write("cosmoforge_digest.csv", csv);
                        self.status_banner = "Wrote cosmoforge_digest.csv (all 12 modules)".to_string();
                        ui.close_menu();
                    }
                    if ui.button("Export LCDM vs w0waCDM Model Comparison (.json)").clicked() {
                        let cp = Self::cosmo_params_from(&self.state);
                        let audit = compute_cosmology_model_comparison(&cp);
                        let _ = std::fs::write("cosmoforge_cosmo_compare.json", format_cosmo_comparison_json(&audit));
                        self.status_banner = format!("Wrote cosmoforge_cosmo_compare.json (max Wilks {:.2} sigma)", audit.max_wilks_sigma);
                        ui.close_menu();
                    }
                    if ui.button("Export LCDM vs w0waCDM Model Comparison (.csv)").clicked() {
                        let cp = Self::cosmo_params_from(&self.state);
                        let audit = compute_cosmology_model_comparison(&cp);
                        let _ = std::fs::write("cosmoforge_cosmo_compare.csv", format_cosmo_comparison_csv(&audit));
                        self.status_banner = "Wrote cosmoforge_cosmo_compare.csv (5 datasets)".to_string();
                        ui.close_menu();
                    }
                    if ui.button("Export MCMC Posterior & Diagnostics (.csv)").clicked() {
                        let _ = std::fs::write("cosmoforge_mcmc_posterior.csv", format_mcmc_posterior_csv(&self.mcmc_post));
                        self.status_banner = "Wrote cosmoforge_mcmc_posterior.csv (R_hat, ESS, quantiles)".to_string();
                        ui.close_menu();
                    }
                });

                ui.menu_button("Domains", |ui| {
                    for dom in ResearchDomain::ALL {
                        ui.menu_button(format!("[{}] {}", dom.code(), dom.title()), |ui| {
                            for m in ModuleId::ALL.into_iter().filter(|m| m.domain() == dom) {
                                if ui.button(format!("{} — {}", m.code(), m.title())).clicked() {
                                    self.state.active_module = m;
                                    self.screen = AppScreen::Workstation;
                                    ui.close_menu();
                                }
                            }
                        });
                    }
                });

                ui.menu_button("View", |ui| {
                    if ui.button("Toggle Research Campaign Hub (H)").clicked() {
                        self.screen = match self.screen {
                            AppScreen::LauncherHub => AppScreen::Workstation,
                            AppScreen::Workstation => AppScreen::LauncherHub,
                        };
                        ui.close_menu();
                    }
                    ui.checkbox(&mut self.show_left_dock, "Left Parameter & Prior Dock");
                    ui.checkbox(&mut self.show_right_dock, "Right Posterior & Residual Dock");
                    ui.checkbox(&mut self.zen_mode, "Zen Full-Canvas Mode (Z)");
                });

                ui.menu_button("Compute", |ui| {
                    if ui.button("Run Parallel Affine Ensemble MCMC").clicked() {
                        self.run_mcmc_chains();
                        ui.close_menu();
                    }
                    if ui.button("Multithreaded Scaling Benchmark (B)").clicked() {
                        self.show_bench_modal = true;
                        ui.close_menu();
                    }
                });

                ui.menu_button("Help", |ui| {
                    if ui.button("Fuzzy Command Palette (Ctrl+K)").clicked() {
                        self.show_cmd_palette = true;
                        ui.close_menu();
                    }
                    if ui.button("Equations, Shortcuts & CLI Guide (F1)").clicked() {
                        self.show_help_modal = true;
                        ui.close_menu();
                    }
                });

                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    if ui.button("Hub (H)").clicked() {
                        self.screen = if self.screen == AppScreen::LauncherHub {
                            AppScreen::Workstation
                        } else {
                            AppScreen::LauncherHub
                        };
                    }
                    ui.label(
                        RichText::new(format!("Active: {}", self.state.active_module.code()))
                            .color(Color32::from_rgb(167, 243, 208)),
                    );
                });
            });
        });

        egui::TopBottomPanel::bottom("status_footer").show(ctx, |ui| {
            ui.horizontal(|ui| {
                ui.label(RichText::new(&self.status_banner).size(12.0).color(Color32::from_rgb(148, 163, 184)));
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    let short_sha: String = self.state.sha256_digest.chars().take(12).collect();
                    ui.label(RichText::new(format!("SHA-256: {}", short_sha)).monospace().size(11.0));
                });
            });
        });

        if self.screen == AppScreen::LauncherHub {
            egui::CentralPanel::default().show(ctx, |ui| {
                ui.heading("CosmoForge Studio — Graduate Astrophysics, Cosmology & Planetary Science Hub");
                ui.label("Select a research module grounded in NASA, ESA, DESI, and LIGO-Virgo-KAGRA public mission data:");
                ui.add_space(10.0);
                egui::ScrollArea::vertical().show(ui, |ui| {
                    for dom in ResearchDomain::ALL {
                        ui.label(
                            RichText::new(format!("Domain {} — {}", dom.code(), dom.title()))
                                .size(16.0)
                                .strong()
                                .color(Color32::from_rgb(56, 189, 248)),
                        );
                        ui.horizontal_wrapped(|ui| {
                            for m in ModuleId::ALL.into_iter().filter(|m| m.domain() == dom) {
                                egui::Frame::canvas(ui.style())
                                    .fill(Color32::from_rgb(20, 29, 47))
                                    .corner_radius(CornerRadius::same(8))
                                    .inner_margin(10.0)
                                    .show(ui, |ui| {
                                        ui.set_width(360.0);
                                        ui.label(RichText::new(format!("[{}] {}", m.code(), m.title())).strong());
                                        ui.label(RichText::new(m.open_problem()).size(12.0).color(Color32::from_rgb(148, 163, 184)));
                                        if ui.button("Launch Workbench ->").clicked() {
                                            self.state.active_module = m;
                                            self.screen = AppScreen::Workstation;
                                        }
                                    });
                            }
                        });
                        ui.add_space(8.0);
                    }
                });
            });
            return;
        }

        if self.show_left_dock && !self.zen_mode {
            egui::SidePanel::left("left_param_dock")
                .default_width(300.0)
                .show(ctx, |ui| {
                    ui.heading(format!("{} Parameters", self.state.active_module.code()));
                    ui.separator();
                    let mut changed = false;
                    match self.state.active_module {
                        ModuleId::C1HubbleDarkEnergy | ModuleId::C2S8NeutrinoGrowth => {
                            changed |= ui.add(egui::Slider::new(&mut self.state.h0_km_s_mpc, 60.0..=78.0).text("H0 [km/s/Mpc]")).changed();
                            changed |= ui.add(egui::Slider::new(&mut self.state.omega_m, 0.20..=0.45).text("Omega_m")).changed();
                            changed |= ui.add(egui::Slider::new(&mut self.state.w0_fld, -1.60..=-0.40).text("w0 (Dark Energy)")).changed();
                            changed |= ui.add(egui::Slider::new(&mut self.state.wa_fld, -2.20..=0.60).text("wa (CPL Evolution)")).changed();
                            changed |= ui.add(egui::Slider::new(&mut self.state.sigma8_0, 0.70..=0.90).text("sigma_8")).changed();
                            changed |= ui.add(egui::Slider::new(&mut self.state.sum_mnu_ev, 0.00..=0.40).text("Sum m_nu [eV]")).changed();
                            changed |= ui.add(egui::Slider::new(&mut self.state.agn_baryon_feedback, 0.0..=1.0).text("AGN Baryon Feedback")).changed();
                            ui.separator();
                            if ui.button("Run Parallel Goodman-Weare MCMC").clicked() {
                                self.run_mcmc_chains();
                            }
                        }
                        ModuleId::I1CosmicDawnSed | ModuleId::I2StrongWeakLensing => {
                            changed |= ui.add(egui::Slider::new(&mut self.state.jades_z_trial, 8.0..=16.5).text("Trial Redshift z")).changed();
                            changed |= ui.add(egui::Slider::new(&mut self.state.jades_x_hi, 0.0..=1.0).text("Neutral IGM x_HI")).changed();
                            changed |= ui.add(egui::Slider::new(&mut self.state.jades_uv_slope_beta, -2.8..=-1.2).text("UV Slope beta")).changed();
                            changed |= ui.add(egui::Slider::new(&mut self.state.smacs_einstein_arcsec, 8.0..=36.0).text("Einstein R_E [\"]")).changed();
                            changed |= ui.add(egui::Slider::new(&mut self.state.smacs_ellipticity, 0.0..=0.55).text("Cluster Ellipticity")).changed();
                            changed |= ui.add(egui::Slider::new(&mut self.state.source_beta_x_arcsec, -12.0..=12.0).text("Source beta_x [\"]")).changed();
                            changed |= ui.add(egui::Slider::new(&mut self.state.source_beta_y_arcsec, -12.0..=12.0).text("Source beta_y [\"]")).changed();
                        }
                        ModuleId::X1BulletClusterSidm | ModuleId::X2SterileNeutrinoLine => {
                            changed |= ui.add(egui::Slider::new(&mut self.state.bullet_kt_kev, 4.0..=26.0).text("ICM Mean kT [keV]")).changed();
                            changed |= ui.add(egui::Slider::new(&mut self.state.bullet_mach, 1.1..=4.5).text("Bow-Shock Mach M")).changed();
                            changed |= ui.add(egui::Slider::new(&mut self.state.bullet_offset_kpc, 40.0..=300.0).text("Gas-DM Offset [kpc]")).changed();
                            changed |= ui.add(egui::Slider::new(&mut self.state.sterile_mass_kev, 4.0..=14.0).text("Sterile m_s [keV]")).changed();
                            changed |= ui.add(egui::Slider::new(&mut self.state.sterile_sin2_2theta_1e11, 0.0..=20.0).text("sin^2(2theta) [10^-11]")).changed();
                        }
                        ModuleId::P1MarsMolaRadar | ModuleId::P2ExoplanetRetrieval => {
                            changed |= ui.add(egui::Slider::new(&mut self.state.mars_crust_density_kg_m3, 2550.0..=3200.0).text("Mars rho_crust [kg/m^3]")).changed();
                            changed |= ui.add(egui::Slider::new(&mut self.state.sharad_two_way_us, 2.0..=16.0).text("SHARAD 2-Way dt [us]")).changed();
                            changed |= ui.add(egui::Slider::new(&mut self.state.sharad_layer_depth_m, 250.0..=1400.0).text("Reflector Depth [m]")).changed();
                            changed |= ui.add(egui::Slider::new(&mut self.state.wasp39_temp_k, 750.0..=1500.0).text("WASP-39b T_eq [K]")).changed();
                            changed |= ui.add(egui::Slider::new(&mut self.state.wasp39_metallicity_solar, 0.5..=50.0).text("Metallicity [x Solar]")).changed();
                            changed |= ui.add(egui::Slider::new(&mut self.state.wasp39_so2_ppm, 0.0..=25.0).text("Photochem SO2 [ppm]")).changed();
                        }
                        ModuleId::G1StandardSirenGw | ModuleId::G2GaiaHaloRotation => {
                            changed |= ui.add(egui::Slider::new(&mut self.state.gw_chirp_mass_msun, 0.90..=2.20).text("Chirp Mass M_c [M_sun]")).changed();
                            changed |= ui.add(egui::Slider::new(&mut self.state.gw_distance_mpc, 18.0..=68.0).text("GW Distance d_L [Mpc]")).changed();
                            changed |= ui.add(egui::Slider::new(&mut self.state.gw_inclination_deg, 95.0..=178.0).text("Inclination iota [deg]")).changed();
                            changed |= ui.add(egui::Slider::new(&mut self.state.halo_vmax_km_s, 130.0..=260.0).text("Halo V_max [km/s]")).changed();
                            changed |= ui.add(egui::Slider::new(&mut self.state.halo_rs_kpc, 5.0..=35.0).text("Halo Scale r_s [kpc]")).changed();
                            ui.horizontal(|ui| {
                                changed |= ui.radio_value(&mut self.state.halo_kind, HaloProfileKind::NfwCuspy, "NFW").changed();
                                changed |= ui.radio_value(&mut self.state.halo_kind, HaloProfileKind::BurkertCored, "Burkert").changed();
                                changed |= ui.radio_value(&mut self.state.halo_kind, HaloProfileKind::EinastoCurved, "Einasto").changed();
                            });
                        }
                        ModuleId::A1AgencyTapHarvester | ModuleId::A2FitsWcsPhotometry => {
                            for ep in SpaceArchiveEndpoint::ALL {
                                ui.radio_value(&mut self.selected_endpoint, ep, ep.label());
                            }
                            if ui.button("Execute Live HTTP / IVOA TAP Query").clicked() {
                                match execute_live_archive_query(self.selected_endpoint) {
                                    Ok(r) => {
                                        let _ = self.db.cache_tap_payload(r.endpoint.as_str(), self.selected_endpoint.base_url(), &r.payload_preview);
                                        self.status_banner = format!("HTTP {} ({} bytes) from {}", r.http_status, r.bytes_received, r.endpoint);
                                        self.last_tap_preview = r.payload_preview;
                                    }
                                    Err(e) => {
                                        self.status_banner = format!("Archive offline/unreachable ({})", e);
                                    }
                                }
                            }
                            ui.separator();
                            changed |= ui.add(egui::Slider::new(&mut self.state.aperture_radius_px, 2.0..=12.0).text("Aperture Radius [px]")).changed();
                            changed |= ui.add(egui::Slider::new(&mut self.state.annulus_inner_px, 8.0..=16.0).text("Sky Inner [px]")).changed();
                            changed |= ui.add(egui::Slider::new(&mut self.state.annulus_outer_px, 12.0..=24.0).text("Sky Outer [px]")).changed();
                        }
                    }
                    if changed {
                        self.recompute_active_fast();
                    }
                });
        }

        if self.show_right_dock && !self.zen_mode {
            egui::SidePanel::right("right_diag_dock")
                .default_width(310.0)
                .show(ctx, |ui| {
                    ui.heading("Quantitative Telemetry");
                    ui.separator();
                    ui.label(format!("DESI DR1 BAO chi^2: {:.2} ({} dof)", self.cosmo_fit.chi2_bao, self.cosmo_fit.dof));
                    ui.label(format!("Total AIC / BIC: {:.2} / {:.2}", self.cosmo_fit.aic, self.cosmo_fit.bic));
                    ui.label(format!("Hubble Tension vs SH0ES: {:.2} sigma", self.cosmo_fit.hubble_tension_sigma_vs_shoes));
                    ui.label(format!("S_8 = {:.3} ({:.2} sigma vs KiDS+DES)", self.cosmo_fit.s8_value, self.cosmo_fit.s8_tension_sigma_vs_kids_des));
                    ui.label(format!("Cosmic Age t_0: {:.3} Gyr", self.cosmo_fit.age_universe_gyr));
                    let max_rhat = self.mcmc_post.split_r_hat.iter().copied().fold(1.0_f64, f64::max);
                    let min_ess = self.mcmc_post.effective_sample_size.iter().copied().fold(f64::INFINITY, f64::min);
                    ui.label(format!(
                        "MCMC split-R_hat: {:.3} | min ESS: {:.0} | r(w0,wa): {:.2}",
                        max_rhat,
                        if min_ess.is_finite() { min_ess } else { 0.0 },
                        self.mcmc_post.corr_matrix[2][3]
                    ));
                    ui.label(format!(
                        "DETF Pivot z_p = {:.2} | w_p = {:.3} | H0 68% [{:.2}, {:.2}]",
                        self.mcmc_post.pivot_redshift_zp,
                        self.mcmc_post.pivot_w_p,
                        self.mcmc_post.q16[0],
                        self.mcmc_post.q84[0]
                    ));
                    ui.separator();
                    ui.label(format!("JADES-GS-z14-0 Best z: {:.3} (Ly-a {:.3} um)", self.jades_fit.best_z, self.jades_fit.lya_break_obs_um));
                    ui.label(format!("SMACS 0723 Peak mu: {:.1}x | M(<R_E): {:.2}e13 M_sun", self.lens_field.peak_magnification, self.lens_field.enclosed_mass_1e13_msun));
                    ui.separator();
                    ui.label(format!("Bullet Shock Velocity: {:.0} km/s", self.bullet_res.shock_velocity_km_s));
                    ui.label(format!("SIDM sigma/m Bound: < {:.2} cm^2/g", self.bullet_res.sidm_upper_bound_cm2_g));
                    ui.label(format!("3.55 keV Line Delta C-stat: {:.2} ({:.2} sigma)", self.xray_scan.delta_c_stat, self.xray_scan.detection_significance_sigma));
                    ui.separator();
                    ui.label(format!("SHARAD Permittivity eps_r: {:.2} ({:.0}% ice)", self.mars_res.sharad_relative_permittivity, self.mars_res.inferred_ice_volume_fraction * 100.0));
                    ui.label(format!("WASP-39b SO2 Signif: {:.2} sigma | H = {:.0} km", self.wasp39_res.so2_detection_sigma, self.wasp39_res.scale_height_km));
                    ui.label(format!("GW170817 H0 = {:.1} [{:.1}, {:.1}] km/s/Mpc", self.siren_res.h0_map_km_s_mpc, self.siren_res.h0_ci68_low, self.siren_res.h0_ci68_high));
                    ui.label(format!("Local DM rho_0: {:.3} GeV/cm^3", self.halo_res.local_rho_dm_gev_cm3));
                    ui.label(format!("Aperture SNR: {:.1} | m_AB = {:.2}", self.phot_res.snr, self.phot_res.ab_magnitude));
                });
        }

        egui::CentralPanel::default().show(ctx, |ui| {
            ui.label(
                RichText::new(format!(
                    "[{}] {} — {}",
                    self.state.active_module.code(),
                    self.state.active_module.title(),
                    self.state.active_module.open_problem()
                ))
                .strong(),
            );
            ui.add_space(6.0);

            match self.state.active_module {
                ModuleId::C1HubbleDarkEnergy => {
                    let cp = Self::cosmo_params_from(&self.state);
                    let curve: Vec<(f64, f64)> = (1..=60)
                        .map(|i| {
                            let z = (i as f64) * 0.045;
                            (z, cp.dm_mpc(z) / cp.rd_mpc)
                        })
                        .collect();
                    let obs: Vec<(f64, f64, f64)> = desi_2024_dr1_bao_catalog()
                        .into_iter()
                        .filter_map(|b| b.dm_over_rd.map(|(v, e)| (b.z_eff, v, e)))
                        .collect();
                    Self::draw_series_canvas(
                        ui,
                        "DESI 2024 DR1 Transverse BAO Distance D_M(z) / r_d vs Redshift z",
                        &curve,
                        Color32::from_rgb(56, 189, 248),
                        &obs,
                    );
                }
                ModuleId::C2S8NeutrinoGrowth => {
                    let cp = Self::cosmo_params_from(&self.state);
                    let curve: Vec<(f64, f64)> = (0..80)
                        .map(|i| {
                            let lk = -3.0 + (i as f64) * 0.045;
                            let k = 10.0_f64.powf(lk);
                            (lk, matter_power_spectrum_pk(&cp, k, self.state.agn_baryon_feedback).log10())
                        })
                        .collect();
                    Self::draw_series_canvas(
                        ui,
                        "Matter Power Spectrum log10 P(k) vs log10(k [h/Mpc]) with Neutrino & AGN Suppression",
                        &curve,
                        Color32::from_rgb(167, 139, 250),
                        &[],
                    );
                }
                ModuleId::I1CosmicDawnSed => {
                    let curve: Vec<(f64, f64)> = (0..120)
                        .map(|i| {
                            let lam = 0.8 + (i as f64) * 0.035;
                            (
                                lam,
                                crate::infrared_jwst::cosmic_dawn_model_flux_njy(
                                    lam,
                                    self.state.jades_z_trial,
                                    self.state.jades_x_hi,
                                    self.state.jades_uv_slope_beta,
                                    44.5,
                                ),
                            )
                        })
                        .collect();
                    let obs: Vec<(f64, f64, f64)> = jades_gs_z14_0_nircam_sed()
                        .into_iter()
                        .map(|b| (b.pivot_um, b.obs_flux_njy, b.obs_err_njy))
                        .collect();
                    Self::draw_series_canvas(
                        ui,
                        "JWST NIRCam JADES-GS-z14-0 Lyman-alpha Break Flux [nJy] vs Wavelength [um]",
                        &curve,
                        Color32::from_rgb(248, 113, 113),
                        &obs,
                    );
                }
                ModuleId::I2StrongWeakLensing => {
                    Self::draw_heatmap_canvas(
                        ui,
                        "SMACS J0723.3-7327 Strong Lensing Ray-Shot Einstein Arcs & Substructure",
                        &self.lens_field.lensed_intensity,
                        self.lens_field.grid_n,
                        false,
                    );
                }
                ModuleId::X1BulletClusterSidm | ModuleId::X2SterileNeutrinoLine => {
                    let curve: Vec<(f64, f64)> = self
                        .xray_scan
                        .channels
                        .iter()
                        .map(|c| (c.energy_kev, c.total_model_counts.log10()))
                        .collect();
                    Self::draw_series_canvas(
                        ui,
                        "Chandra/XMM Stacked Cluster log10(Counts) vs Energy [keV] (Fe-Kalpha + 3.55 keV Scanner)",
                        &curve,
                        Color32::from_rgb(232, 121, 249),
                        &[],
                    );
                }
                ModuleId::P1MarsMolaRadar => {
                    let pts: Vec<(f64, f64)> = mars_mola_landmarks()
                        .into_iter()
                        .enumerate()
                        .map(|(i, m)| (i as f64, m.elevation_m / 1000.0))
                        .collect();
                    Self::draw_series_canvas(
                        ui,
                        "Mars Global Surveyor MOLA Benchmark Landmark Elevations [km wrt Mars Areoid]",
                        &pts,
                        Color32::from_rgb(251, 146, 60),
                        &[],
                    );
                }
                ModuleId::P2ExoplanetRetrieval => {
                    let curve: Vec<(f64, f64)> = self
                        .wasp39_res
                        .spectrum
                        .iter()
                        .map(|s| (s.wavelength_um, s.model_transit_ppm))
                        .collect();
                    let obs: Vec<(f64, f64, f64)> = self
                        .wasp39_res
                        .spectrum
                        .iter()
                        .map(|s| (s.wavelength_um, s.observed_transit_ppm, s.error_ppm))
                        .collect();
                    Self::draw_series_canvas(
                        ui,
                        "JWST WASP-39b Transmission Spectrum (R_p/R_*)^2 [ppm] vs Wavelength [um]",
                        &curve,
                        Color32::from_rgb(52, 211, 153),
                        &obs,
                    );
                }
                ModuleId::G1StandardSirenGw => {
                    Self::draw_series_canvas(
                        ui,
                        "GW170817 + NGC 4993 Standard Siren Marginalized H0 Posterior",
                        &self.siren_res.h0_posterior,
                        Color32::from_rgb(96, 165, 250),
                        &[],
                    );
                }
                ModuleId::G2GaiaHaloRotation => {
                    let curve: Vec<(f64, f64)> = self
                        .halo_res
                        .samples
                        .iter()
                        .map(|s| (s.r_kpc, s.v_total_km_s))
                        .collect();
                    let obs: Vec<(f64, f64, f64)> = self
                        .halo_res
                        .samples
                        .iter()
                        .map(|s| (s.r_kpc, s.v_gaia_obs_km_s, s.v_gaia_err_km_s))
                        .collect();
                    Self::draw_series_canvas(
                        ui,
                        "ESA Gaia DR3 Milky Way Circular Velocity V_c(R) [km/s] vs Galactocentric R [kpc]",
                        &curve,
                        Color32::from_rgb(45, 212, 191),
                        &obs,
                    );
                }
                ModuleId::A1AgencyTapHarvester => {
                    ui.label(RichText::new("IVOA TAP ADQL / REST Query Specification:").strong());
                    ui.code(self.selected_endpoint.sample_adql_or_query());
                    ui.separator();
                    ui.label("Live Response Preview / Local Cache:");
                    egui::ScrollArea::vertical().max_height(240.0).show(ui, |ui| {
                        if self.last_tap_preview.is_empty() {
                            ui.label("Click 'Execute Live HTTP / IVOA TAP Query' in the left dock to fetch live archive records.");
                        } else {
                            ui.code(&self.last_tap_preview);
                        }
                    });
                }
                ModuleId::A2FitsWcsPhotometry => {
                    Self::draw_heatmap_canvas(
                        ui,
                        "2880-Byte FITS Primary HDU Stamp (JADES-GS-z14-0 + Foreground ID 183349)",
                        &self.fits_stamp.pixels,
                        self.fits_stamp.width,
                        true,
                    );
                }
            }
        });

        if self.show_cmd_palette {
            let mut close_palette = false;
            let q = self.cmd_query.to_lowercase();
            #[derive(Clone, Copy)]
            enum PaletteAction {
                Module(ModuleId),
                ExportCosmoCompareJson,
                ExportCosmoCompareCsv,
                ExportMcmcCsv,
                RunMcmc,
            }
            let mut entries: Vec<(String, PaletteAction)> = ModuleId::ALL
                .into_iter()
                .map(|m| (format!("{} — {}", m.code(), m.title()), PaletteAction::Module(m)))
                .collect();
            entries.push((
                "Action — Run Parallel Affine Ensemble MCMC".to_string(),
                PaletteAction::RunMcmc,
            ));
            entries.push((
                "Export — LCDM vs w0waCDM Model Comparison (.json)".to_string(),
                PaletteAction::ExportCosmoCompareJson,
            ));
            entries.push((
                "Export — LCDM vs w0waCDM Model Comparison (.csv)".to_string(),
                PaletteAction::ExportCosmoCompareCsv,
            ));
            entries.push((
                "Export — MCMC Posterior, Split-R_hat & ESS (.csv)".to_string(),
                PaletteAction::ExportMcmcCsv,
            ));

            let matches: Vec<(String, PaletteAction)> = entries
                .into_iter()
                .filter(|(label, _)| q.is_empty() || label.to_lowercase().contains(&q))
                .collect();

            if !matches.is_empty() && self.cmd_selected >= matches.len() {
                self.cmd_selected = matches.len() - 1;
            }
            let mut chosen: Option<PaletteAction> = None;
            ctx.input(|i| {
                if i.key_pressed(egui::Key::Escape) {
                    close_palette = true;
                }
                if !matches.is_empty() {
                    if i.key_pressed(egui::Key::ArrowDown) {
                        self.cmd_selected = (self.cmd_selected + 1) % matches.len();
                    }
                    if i.key_pressed(egui::Key::ArrowUp) {
                        self.cmd_selected = if self.cmd_selected == 0 {
                            matches.len() - 1
                        } else {
                            self.cmd_selected - 1
                        };
                    }
                    if i.key_pressed(egui::Key::Enter) {
                        chosen = Some(matches[self.cmd_selected].1);
                        close_palette = true;
                    }
                }
            });

            let mut open = !close_palette;
            egui::Window::new("Command Palette (Ctrl+K)")
                .collapsible(false)
                .open(&mut open)
                .show(ctx, |ui| {
                    let resp = ui.text_edit_singleline(&mut self.cmd_query);
                    if resp.changed() {
                        self.cmd_selected = 0;
                    }
                    for (idx, (line, action)) in matches.iter().enumerate() {
                        let is_sel = idx == self.cmd_selected;
                        if ui.selectable_label(is_sel, line).clicked() {
                            chosen = Some(*action);
                            close_palette = true;
                        }
                    }
                });
            if let Some(act) = chosen {
                match act {
                    PaletteAction::Module(m) => {
                        self.state.active_module = m;
                        self.screen = AppScreen::Workstation;
                    }
                    PaletteAction::RunMcmc => {
                        self.run_mcmc_chains();
                    }
                    PaletteAction::ExportCosmoCompareJson => {
                        let cp = Self::cosmo_params_from(&self.state);
                        let audit = compute_cosmology_model_comparison(&cp);
                        let _ = std::fs::write("cosmoforge_cosmo_compare.json", format_cosmo_comparison_json(&audit));
                        self.status_banner = format!("Wrote cosmoforge_cosmo_compare.json (max Wilks {:.2} sigma)", audit.max_wilks_sigma);
                    }
                    PaletteAction::ExportCosmoCompareCsv => {
                        let cp = Self::cosmo_params_from(&self.state);
                        let audit = compute_cosmology_model_comparison(&cp);
                        let _ = std::fs::write("cosmoforge_cosmo_compare.csv", format_cosmo_comparison_csv(&audit));
                        self.status_banner = "Wrote cosmoforge_cosmo_compare.csv (5 datasets)".to_string();
                    }
                    PaletteAction::ExportMcmcCsv => {
                        let _ = std::fs::write("cosmoforge_mcmc_posterior.csv", format_mcmc_posterior_csv(&self.mcmc_post));
                        self.status_banner = "Wrote cosmoforge_mcmc_posterior.csv (R_hat, ESS, quantiles)".to_string();
                    }
                }
            }
            self.show_cmd_palette = open && !close_palette;
        }

        if self.show_bench_modal {
            egui::Window::new("Rayon Parallel MCMC & FFT Scaling Benchmark (B)")
                .collapsible(false)
                .open(&mut self.show_bench_modal)
                .show(ctx, |ui| {
                    if ui.button("Run Ensemble MCMC Throughput Benchmark").clicked() {
                        self.bench_results.clear();
                        let cp = Self::cosmo_params_from(&self.state);
                        for &walkers in &[16usize, 32, 64, 128] {
                            let t0 = Instant::now();
                            let _ = run_affine_ensemble_mcmc(&cp, self.state.cosmo_combo, walkers, 120);
                            let evals_per_sec = ((walkers * 120) as f64) / t0.elapsed().as_secs_f64().max(1e-6);
                            self.bench_results.push((walkers, evals_per_sec));
                        }
                    }
                    for &(w, rate) in &self.bench_results {
                        ui.label(format!("Walkers = {:>3} -> {:>9.0} Friedmann + BAO likelihood evals/sec", w, rate));
                    }
                });
        }

        if self.show_help_modal {
            egui::Window::new("Graduate Reference, Shortcuts & Headless CLI (F1)")
                .collapsible(false)
                .open(&mut self.show_help_modal)
                .show(ctx, |ui| {
                    ui.label("Hotkeys: H (Campaign Hub), Ctrl+K (Command Palette), B (Parallel Benchmark), Z (Zen Mode), F5/F9 (SQLite Slot 1 Save/Load).");
                    ui.separator();
                    ui.code("cargo run --release -- list\ncargo run --release -- mcmc --walkers 64 --steps 500 --dataset desi-cmb-pantheon\ncargo run --release -- fits-inspect --aperture 6.5 --export-fits jades.fits");
                });
        }
    }
}
