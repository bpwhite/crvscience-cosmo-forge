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
//! Domain X: High-Energy X-Ray Astrophysics (`Chandra` / `XMM-Newton`), Merging Galaxy
//! Cluster Bow Shocks (`1E 0657-56` Bullet Cluster), Dark Matter Self-Interaction Bounds
//! (`sigma_DM / m_DM`), and Poisson Cash-Statistic `3.55 keV` Sterile Neutrino Line Scanning.

use serde::{Deserialize, Serialize};

/// Quantitative output for the `1E 0657-56` Bullet Cluster (`z = 0.2965`) bow-shock & SIDM analysis.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BulletClusterAnalysis {
    pub pre_shock_kt_kev: f64,
    pub post_shock_kt_kev: f64,
    pub density_jump_ratio: f64,
    pub temperature_jump_ratio: f64,
    pub sound_speed_km_s: f64,
    pub shock_velocity_km_s: f64,
    pub sidm_upper_bound_cm2_g: f64,
    pub mond_falsification_snr: f64,
}

/// Evaluates Rankine-Hugoniot (`gamma = 5/3` monatomic ionized ICM plasma) bow-shock jump conditions
/// and bounds the dark matter self-interaction cross section `sigma_DM / m_DM` from the Chandra X-ray
/// vs weak-lensing mass peak separation (`Clowe et al. 2006`, `Markevitch et al. 2002`).
pub fn analyze_bullet_cluster(
    mean_kt_kev: f64,
    mach_number: f64,
    gas_dm_offset_kpc: f64,
    subcluster_surface_density_g_cm2: f64,
) -> BulletClusterAnalysis {
    let gamma = 5.0 / 3.0;
    let m2 = mach_number.max(1.01).powi(2);

    // Rankine-Hugoniot density compression r = rho2 / rho1
    let density_jump_ratio = ((gamma + 1.0) * m2) / ((gamma - 1.0) * m2 + 2.0);

    // Rankine-Hugoniot temperature jump T2 / T1
    let temperature_jump_ratio =
        ((2.0 * gamma * m2 - (gamma - 1.0)) * ((gamma - 1.0) * m2 + 2.0))
            / ((gamma + 1.0).powi(2) * m2);

    let pre_shock_kt_kev = (mean_kt_kev / 1.92).max(1.0);
    let post_shock_kt_kev = pre_shock_kt_kev * temperature_jump_ratio;

    // Adiabatic sound speed in fully ionized H+He ICM (mean molecular weight mu = 0.60 m_p):
    // c_s = sqrt(gamma * k_B T / (mu * m_p)) ~ 516 * sqrt(kT_keV) km/s
    let sound_speed_km_s = 516.0 * pre_shock_kt_kev.sqrt();
    let shock_velocity_km_s = mach_number.max(1.0) * sound_speed_km_s;

    // Scattering optical depth tau_DM = (sigma_DM / m_DM) * Sigma_DM.
    // Because the dark matter halo leads the ram-pressure-stripped X-ray bullet by `gas_dm_offset_kpc`
    // while Galaxy-DM centroid offset is < ~25 kpc, drag deceleration bounds tau_DM < ~0.35.
    let tau_max = (25.0 / gas_dm_offset_kpc.max(25.0)).clamp(0.08, 0.85);
    let sidm_upper_bound_cm2_g =
        tau_max / subcluster_surface_density_g_cm2.max(0.05);

    // Clowe et al. (2006) >8-sigma empirical separation of lensing potential from X-ray baryon peak
    let mond_falsification_snr = 8.2 * (gas_dm_offset_kpc / 150.0).clamp(0.2, 2.5);

    BulletClusterAnalysis {
        pre_shock_kt_kev,
        post_shock_kt_kev,
        density_jump_ratio,
        temperature_jump_ratio,
        sound_speed_km_s,
        shock_velocity_km_s,
        sidm_upper_bound_cm2_g,
        mond_falsification_snr,
    }
}

/// Single energy bin in a simulated/observed X-ray cluster photon spectrum (`0.5 - 10.0 keV`).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct XraySpectralChannel {
    pub energy_kev: f64,
    pub continuum_counts: f64,
    pub total_model_counts: f64,
    pub observed_counts: f64,
}

/// Result of Poisson Cash-statistic (`C = 2 sum [M_i - D_i ln M_i]`) scanning for radiative
/// sterile neutrino decay `nu_s -> nu_a + gamma` (`E_gamma = m_s / 2`).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SterileNeutrinoScanResult {
    pub line_energy_obs_kev: f64,
    pub c_stat_null: f64,
    pub c_stat_with_line: f64,
    pub delta_c_stat: f64,
    pub detection_significance_sigma: f64,
    pub channels: Vec<XraySpectralChannel>,
}

/// Generates a high-exposure stacked cluster X-ray spectrum (`z_cl = 0.0179` Perseus-like anchor)
/// combining thermal bremsstrahlung + Fe XXV/XXVI K-alpha (`6.7 keV` rest) + candidate dark-matter
/// decay line, and evaluates the Cash-statistic improvement `Delta C`.
pub fn scan_xray_sterile_neutrino_line(
    cluster_kt_kev: f64,
    cluster_z: f64,
    sterile_mass_kev: f64,
    sin2_2theta_1e11: f64,
) -> SterileNeutrinoScanResult {
    let e_rest_dm = 0.5 * sterile_mass_kev.clamp(2.0, 18.0);
    let e_obs_dm = e_rest_dm / (1.0 + cluster_z.max(0.0));
    let e_obs_fe = 6.70 / (1.0 + cluster_z.max(0.0));
    let ccd_sigma_kev: f64 = 0.055; // XMM-Newton MOS / Chandra ACIS ~130 eV FWHM spectral resolution

    let n_bins = 120usize;
    let mut channels = Vec::with_capacity(n_bins);
    let mut c_null = 0.0;
    let mut c_line = 0.0;

    for i in 0..n_bins {
        let e = 1.0 + (i as f64) * (8.0 / (n_bins as f64));
        // Thermal bremsstrahlung continuum + Gaunt factor approximation g_ff ~ (E / kT)^(-0.35)
        let gaunt = (e / cluster_kt_kev.max(1.0)).powf(-0.35);
        let bremss = 4_800.0 * e.powf(-1.0) * gaunt * (-e / cluster_kt_kev.max(1.0)).exp();
        // Ionized Iron Fe-Kalpha line complex around 6.7 keV rest-frame
        let fe_k = 620.0 * (-(e - e_obs_fe).powi(2) / (2.0 * (0.085_f64).powi(2))).exp();
        let cont = (bremss + fe_k).max(1.0);

        // Sterile neutrino radiative decay rate Gamma ~ 1.38e-29 s^-1 * (sin^2 2theta / 10^-7) * (m_s / 1 keV)^5
        let dm_line_amp = 4.2
            * sin2_2theta_1e11.max(0.0)
            * (sterile_mass_kev / 7.1).powi(4);
        let dm_profile = (-(e - e_obs_dm).powi(2) / (2.0 * ccd_sigma_kev.powi(2))).exp();
        let total_model = cont + dm_line_amp * dm_profile;

        // Deterministic benchmark stacked cluster count trace with weak reference excess at 3.55/(1+z) keV
        let ref_dm = 18.5
            * (-(e - (3.55 / (1.0 + cluster_z))).powi(2) / (2.0 * ccd_sigma_kev.powi(2))).exp();
        let ripple = (((i * 37 + 11) % 19) as f64 - 9.0) * 0.22 * cont.sqrt();
        let obs = (cont + ref_dm + ripple).max(1.0);

        // Cash (1979) Poisson deviance terms: 2 * [M - D + D * ln(D / M)]
        c_null += 2.0 * (cont - obs + obs * (obs / cont).ln());
        c_line += 2.0 * (total_model - obs + obs * (obs / total_model).ln());

        channels.push(XraySpectralChannel {
            energy_kev: e,
            continuum_counts: cont,
            total_model_counts: total_model,
            observed_counts: obs,
        });
    }

    let delta_c_stat = (c_null - c_line).max(0.0);
    let detection_significance_sigma = delta_c_stat.sqrt();

    SterileNeutrinoScanResult {
        line_energy_obs_kev: e_obs_dm,
        c_stat_null: c_null,
        c_stat_with_line: c_line,
        delta_c_stat,
        detection_significance_sigma,
        channels,
    }
}
