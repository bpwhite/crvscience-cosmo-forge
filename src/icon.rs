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
//! Procedural native desktop icon for CosmoForge Studio (`CosmoForge` gravitational-lensing
//! Einstein ring + deep-space dark indigo badge).

use eframe::egui;

/// Generates a crisp 64x64 RGBA emblem: deep-space indigo badge, cyan Einstein ring arc,
/// warm amber lensed background galaxy caustic, and 4-point JWST diffraction spike star.
pub fn app_icon_rgba_64() -> Vec<u8> {
    let w = 64usize;
    let h = 64usize;
    let mut rgba = vec![0u8; w * h * 4];
    let cx = 31.5f64;
    let cy = 31.5f64;

    for y in 0..h {
        for x in 0..w {
            let fx = x as f64;
            let fy = y as f64;
            let dx = fx - cx;
            let dy = fy - cy;
            let r = dx.hypot(dy);
            let angle = dy.atan2(dx);

            // Rounded-square SDF background
            let sx = dx.abs() - 22.0;
            let sy = dy.abs() - 22.0;
            let box_sdf = sx.max(0.0).hypot(sy.max(0.0)) + sx.max(sy).min(0.0) - 6.0;
            let bg_alpha = (0.5 - box_sdf).clamp(0.0, 1.0);

            // Base deep cosmic navy-indigo gradient
            let radial_t = (1.0 - (r / 42.0).clamp(0.0, 1.0)).powf(1.4);
            let mut cr = 11.0 + 18.0 * radial_t;
            let mut cg = 18.0 + 28.0 * radial_t;
            let mut cb = 38.0 + 52.0 * radial_t;

            // Subtle slate rim
            let border = (-((box_sdf + 1.0).powi(2)) / 1.2).exp();
            cr += 56.0 * border;
            cg += 88.0 * border;
            cb += 135.0 * border;

            // Central dark matter halo potential glow (violet-indigo)
            let core_halo = (-(r / 8.5).powi(2)).exp();
            cr += 68.0 * core_halo;
            cg += 44.0 * core_halo;
            cb += 140.0 * core_halo;

            // Gravitational Einstein Ring arcs at r ~ 16.5 px
            let ring_dist = (r - 16.5).abs();
            let ring_env = (-(ring_dist * ring_dist) / 3.4).exp();
            let arc_mod = 0.45 + 0.55 * (2.0 * angle + 0.7).cos().powi(2);
            let amber_arc = (-(ring_dist * ring_dist) / 2.4).exp()
                * (-(angle - 0.55).sin().powi(2) / 0.35).exp();

            cr += 48.0 * ring_env * arc_mod + 205.0 * amber_arc;
            cg += 188.0 * ring_env * arc_mod + 150.0 * amber_arc;
            cb += 242.0 * ring_env * arc_mod + 35.0 * amber_arc;

            // Secondary outer orbital sweep / caustic
            let orbit_dist = (r - 22.8).abs();
            let orbit_env = (-(orbit_dist * orbit_dist) / 1.1).exp() * 0.38;
            cr += 40.0 * orbit_env;
            cg += 150.0 * orbit_env;
            cb += 220.0 * orbit_env;

            // Bright central BCG core + JWST-style 6-point tiny glint
            let glint_core = (-(r * r) / 7.5).exp();
            let spike_v = (-dx.abs() * 0.9).exp() * (-dy.abs() * 0.14).exp();
            let spike_h = (-dy.abs() * 0.9).exp() * (-dx.abs() * 0.14).exp();
            let glint = (glint_core + 0.45 * (spike_v + spike_h)).clamp(0.0, 1.0);
            cr += 210.0 * glint;
            cg += 225.0 * glint;
            cb += 245.0 * glint;

            let idx = (y * w + x) * 4;
            rgba[idx] = cr.clamp(0.0, 255.0).round() as u8;
            rgba[idx + 1] = cg.clamp(0.0, 255.0).round() as u8;
            rgba[idx + 2] = cb.clamp(0.0, 255.0).round() as u8;
            rgba[idx + 3] = (bg_alpha * 255.0).round() as u8;
        }
    }

    rgba
}

/// Returns the `egui::IconData` for the native desktop window taskbar & title bar.
pub fn app_egui_icon() -> egui::IconData {
    egui::IconData {
        rgba: app_icon_rgba_64(),
        width: 64,
        height: 64,
    }
}
