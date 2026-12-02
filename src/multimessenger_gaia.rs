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
//! Domain G: Gravitational-Wave Multi-Messenger Standard Sirens (`GW170817` + `NGC 4993`)
//! and ESA Gaia DR3 6D Phase-Space Astrometry & Galactic Dark Matter Halo Rotation Curves.

use crate::models::{HaloProfileKind, G_KPC_KMS2_MSUN};
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct StandardSirenResult {
    pub chirp_mass_msun: f64,
    pub matched_filter_snr: f64,
    pub h0_map_km_s_mpc: f64,
    pub h0_ci68_low: f64,
    pub h0_ci68_high: f64,
    pub inspiral_track: Vec<(f64, f64, f64)>,
    pub h0_posterior: Vec<(f64, f64)>,
}

pub fn analyze_gw170817_standard_siren(
    chirp_mass_msun: f64,
    luminosity_dist_mpc: f64,
    inclination_deg: f64,
    host_v_rec_km_s: f64,
    sigma_pec_km_s: f64,
) -> StandardSirenResult {
    let tau_mc = chirp_mass_msun.max(0.4) * 4.925_490_947e-6;
    let inc_rad = inclination_deg.to_radians();
    let pol_factor = (0.5 * (1.0 + inc_rad.cos().powi(2))).hypot(inc_rad.cos()).max(0.15);

    let mut inspiral_track = Vec::with_capacity(120);
    for i in 0..120 {
        let dt = 12.0 * (1.0 - (i as f64) / 120.5).powi(2) + 0.015;
        let f_hz = (1.0 / PI) * (5.0 / (256.0 * dt)).powf(0.375) * tau_mc.powf(-0.625);
        let phase = -2.0 * (dt / (5.0 * tau_mc)).powf(0.625);
        let amp_1e22 = 2.45
            * (chirp_mass_msun / 1.188).powf(5.0 / 3.0)
            * (f_hz / 100.0).powf(2.0 / 3.0)
            * (40.0 / luminosity_dist_mpc.max(1.0))
            * (pol_factor / 1.32);
        inspiral_track.push((-dt, f_hz, amp_1e22 * phase.cos()));
    }

    let matched_filter_snr = 32.4
        * (chirp_mass_msun / 1.188).powf(5.0 / 6.0)
        * (40.0 / luminosity_dist_mpc.max(2.0))
        * (pol_factor / 1.32);

    let dl_sigma_mpc = (0.145 * luminosity_dist_mpc).max(2.5);
    let mut h0_posterior = Vec::with_capacity(121);
    let mut max_p = 0.0_f64;
    let mut h0_map = 70.0;

    for i in 0..=120 {
        let h0 = 45.0 + (i as f64) * 0.5;
        let mut p_h0 = 0.0;
        for j in 0..80 {
            let d = 15.0 + (j as f64) * 0.75;
            let ll_gw = -0.5 * ((d - luminosity_dist_mpc) / dl_sigma_mpc).powi(2);
            let ll_v = -0.5 * ((host_v_rec_km_s - h0 * d) / sigma_pec_km_s.max(40.0)).powi(2);
            p_h0 += d * d * (ll_gw + ll_v).exp();
        }
        if p_h0 > max_p {
            max_p = p_h0;
            h0_map = h0;
        }
        h0_posterior.push((h0, p_h0));
    }

    let sum_p: f64 = h0_posterior.iter().map(|x| x.1).sum::<f64>().max(1e-30);
    let mut cdf = 0.0;
    let mut ci_low = 62.0;
    let mut ci_high = 82.0;
    let mut got_low = false;
    let mut got_high = false;

    for item in &mut h0_posterior {
        let p_norm = item.1 / sum_p;
        cdf += p_norm;
        if !got_low && cdf >= 0.16 {
            ci_low = item.0;
            got_low = true;
        }
        if !got_high && cdf >= 0.84 {
            ci_high = item.0;
            got_high = true;
        }
        item.1 /= max_p.max(1e-30);
    }

    StandardSirenResult {
        chirp_mass_msun,
        matched_filter_snr,
        h0_map_km_s_mpc: h0_map,
        h0_ci68_low: ci_low,
        h0_ci68_high: ci_high,
        inspiral_track,
        h0_posterior,
    }
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct Gaia6dStarState {
    pub distance_kpc: f64,
    pub galactocentric_r_kpc: f64,
    pub galactocentric_z_kpc: f64,
    pub v_tangential_km_s: f64,
    pub v_galactocentric_3d_km_s: f64,
}

pub fn transform_gaia_dr3_astrometry(
    ra_deg: f64,
    dec_deg: f64,
    parallax_mas: f64,
    pm_ra_mas_yr: f64,
    pm_dec_mas_yr: f64,
    rv_km_s: f64,
) -> Gaia6dStarState {
    let dist_kpc = 1.0 / parallax_mas.max(0.02);
    let v_tan = 4.740_47 * dist_kpc * pm_ra_mas_yr.hypot(pm_dec_mas_yr);

    let ra = ra_deg.to_radians();
    let dec = dec_deg.to_radians();
    let ix = dec.cos() * ra.cos();
    let iy = dec.cos() * ra.sin();
    let iz = dec.sin();

    let gx = -0.054_875_56 * ix - 0.873_437_09 * iy - 0.483_835_02 * iz;
    let gy = 0.494_109_43 * ix - 0.444_829_63 * iy + 0.746_982_25 * iz;
    let gz = -0.867_666_15 * ix - 0.198_076_37 * iy + 0.455_983_78 * iz;

    let x_gc = -8.178 + dist_kpc * gx;
    let y_gc = dist_kpc * gy;
    let z_gc = 0.0208 + dist_kpc * gz;

    let v_helio_3d = v_tan.hypot(rv_km_s);
    let v_gc_3d = ((v_helio_3d * gy + 245.0).powi(2)
        + (v_helio_3d * gx + 11.1).powi(2)
        + (v_helio_3d * gz + 7.25).powi(2))
    .sqrt();

    Gaia6dStarState {
        distance_kpc: dist_kpc,
        galactocentric_r_kpc: x_gc.hypot(y_gc),
        galactocentric_z_kpc: z_gc,
        v_tangential_km_s: v_tan,
        v_galactocentric_3d_km_s: v_gc_3d,
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RotationCurveSample {
    pub r_kpc: f64,
    pub v_baryon_km_s: f64,
    pub v_dm_km_s: f64,
    pub v_total_km_s: f64,
    pub v_gaia_obs_km_s: f64,
    pub v_gaia_err_km_s: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GalacticHaloFit {
    pub chi2: f64,
    pub local_rho_dm_gev_cm3: f64,
    pub v_circ_at_sun_km_s: f64,
    pub samples: Vec<RotationCurveSample>,
}

pub fn compute_galactic_rotation_curve(
    profile: HaloProfileKind,
    v_max_dm_km_s: f64,
    r_scale_kpc: f64,
    disk_mass_1e10_msun: f64,
) -> GalacticHaloFit {
    let m_bulge = 0.9e10;
    let a_bulge = 0.6;
    let m_disk = disk_mass_1e10_msun.max(0.2) * 1.0e10;
    let r_disk = 2.6;

    let obs_pts: &[(f64, f64, f64)] = &[
        (1.5, 212.0, 9.5), (3.0, 224.0, 7.0), (5.0, 232.5, 5.0),
        (6.5, 234.0, 4.2), (8.18, 232.8, 3.5), (10.5, 226.5, 4.5),
        (13.0, 220.0, 5.8), (16.0, 212.0, 7.5), (20.0, 203.5, 9.5),
        (25.0, 194.0, 12.5),
    ];

    let dm_vel = |r: f64| -> f64 {
        let x = (r / r_scale_kpc.max(1.0)).max(1e-4);
        match profile {
            HaloProfileKind::NfwCuspy => {
                let f_x = ((1.0 + x).ln() - x / (1.0 + x)) / x;
                v_max_dm_km_s * (f_x / 0.216_217).max(0.0).sqrt()
            }
            HaloProfileKind::BurkertCored => {
                let m_dim = 0.5 * (1.0 + x * x).ln() + (1.0 + x).ln() - x.atan();
                v_max_dm_km_s * ((m_dim / x) / 0.2735).max(0.0).sqrt()
            }
            HaloProfileKind::EinastoCurved => {
                let log_ratio = (r / (2.0 * r_scale_kpc.max(1.0))).ln();
                v_max_dm_km_s * (-0.34 * log_ratio * log_ratio).exp()
            }
        }
    };

    let mut chi2 = 0.0;
    let mut samples = Vec::with_capacity(obs_pts.len());
    for &(r, v_obs, v_err) in obs_pts {
        let v2_bulge = G_KPC_KMS2_MSUN * m_bulge * r / (r + a_bulge).powi(2);
        let y = r / r_disk;
        let f_disk = 1.0 - (1.0 + y) * (-y).exp();
        let v2_disk = G_KPC_KMS2_MSUN * m_disk * f_disk / r;
        let v_bar = (v2_bulge + v2_disk).max(0.0).sqrt();
        let v_dm = dm_vel(r);
        let v_tot = v_bar.hypot(v_dm);
        chi2 += ((v_tot - v_obs) / v_err).powi(2);

        samples.push(RotationCurveSample {
            r_kpc: r,
            v_baryon_km_s: v_bar,
            v_dm_km_s: v_dm,
            v_total_km_s: v_tot,
            v_gaia_obs_km_s: v_obs,
            v_gaia_err_km_s: v_err,
        });
    }

    let r_sun = 8.178;
    let dr = 0.05;
    let m1 = (r_sun - dr) * dm_vel(r_sun - dr).powi(2) / G_KPC_KMS2_MSUN;
    let m2 = (r_sun + dr) * dm_vel(r_sun + dr).powi(2) / G_KPC_KMS2_MSUN;
    let rho_msun_kpc3 = ((m2 - m1) / (2.0 * dr)) / (4.0 * PI * r_sun * r_sun);
    let local_rho_dm_gev_cm3 = (rho_msun_kpc3 * 3.7966e-8).max(0.0);

    let v_circ_at_sun_km_s = samples
        .iter()
        .find(|s| (s.r_kpc - 8.18).abs() < 0.1)
        .map(|s| s.v_total_km_s)
        .unwrap_or(232.0);

    GalacticHaloFit {
        chi2,
        local_rho_dm_gev_cm3,
        v_circ_at_sun_km_s,
        samples,
    }
}
