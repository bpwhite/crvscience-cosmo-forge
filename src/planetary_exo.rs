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
//! Domain P: Planetary Laser Altimetry & Subsurface Radar (`Mars Global Surveyor` MOLA / `MRO` SHARAD)
//! plus JWST NIRSpec/MIRI Exoplanet Transmission Spectroscopy Retrieval (`WASP-39b`).

use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MarsMolaLandmark {
    pub name: &'static str,
    pub lat_deg: f64,
    pub east_lon_deg: f64,
    pub elevation_m: f64,
    pub diameter_or_length_km: f64,
    pub province: &'static str,
}

pub fn mars_mola_landmarks() -> Vec<MarsMolaLandmark> {
    vec![
        MarsMolaLandmark { name: "Olympus Mons Summit", lat_deg: 18.65, east_lon_deg: 226.20, elevation_m: 21_229.0, diameter_or_length_km: 600.0, province: "Western Tharsis Shield" },
        MarsMolaLandmark { name: "Ascraeus Mons", lat_deg: 11.92, east_lon_deg: 255.92, elevation_m: 18_225.0, diameter_or_length_km: 460.0, province: "Tharsis Montes" },
        MarsMolaLandmark { name: "Valles Marineris (Melas Chasma)", lat_deg: -10.50, east_lon_deg: 287.50, elevation_m: -5_200.0, diameter_or_length_km: 4_000.0, province: "Tectonic Rift System" },
        MarsMolaLandmark { name: "Jezero Crater Paleo-Lake", lat_deg: 18.38, east_lon_deg: 77.58, elevation_m: -2_550.0, diameter_or_length_km: 45.0, province: "Isidis Western Rim" },
        MarsMolaLandmark { name: "Utopia Planitia Basin", lat_deg: 45.00, east_lon_deg: 110.00, elevation_m: -4_350.0, diameter_or_length_km: 3_300.0, province: "Northern Lowlands" },
        MarsMolaLandmark { name: "Hellas Planitia Deepest Floor", lat_deg: -45.00, east_lon_deg: 70.00, elevation_m: -8_200.0, diameter_or_length_km: 2_300.0, province: "Southern Impact Basin" },
    ]
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MarsGeophysicsResult {
    pub crustal_dichotomy_step_km: f64,
    pub olympus_crustal_root_km: f64,
    pub hellas_crustal_thickness_km: f64,
    pub sharad_relative_permittivity: f64,
    pub inferred_ice_volume_fraction: f64,
    pub composition_classification: &'static str,
}

pub fn analyze_mars_mola_and_sharad(
    rho_crust_kg_m3: f64,
    rho_mantle_kg_m3: f64,
    two_way_travel_time_us: f64,
    reflector_depth_m: f64,
) -> MarsGeophysicsResult {
    let delta_rho = (rho_mantle_kg_m3 - rho_crust_kg_m3).max(150.0);
    let mean_crust_km = 45.0;
    let crustal_dichotomy_step_km = 5.5 * (1.0 + rho_crust_kg_m3 / delta_rho);
    let olympus_crustal_root_km = mean_crust_km + 0.35 * 21.229 * (rho_crust_kg_m3 / delta_rho);
    let hellas_crustal_thickness_km =
        (mean_crust_km - 8.200 * (rho_crust_kg_m3 / delta_rho) * 0.72).max(6.5);

    let eps_r = ((299.792_458 * two_way_travel_time_us.max(0.05))
        / (2.0 * reflector_depth_m.max(1.0)))
    .powi(2);

    let eps_ice_cbrt = 3.15_f64.cbrt();
    let eps_rock_cbrt = 8.00_f64.cbrt();
    let ice_fraction =
        ((eps_rock_cbrt - eps_r.cbrt()) / (eps_rock_cbrt - eps_ice_cbrt)).clamp(0.0, 1.0);

    let composition_classification = if eps_r < 3.55 {
        "Nearly Pure Subsurface Glacial H2O Ice (eps_r ~ 3.15)"
    } else if eps_r < 5.2 {
        "Debris-Rich Ice / Pore-Ice Regolith Matrix"
    } else if eps_r < 7.2 {
        "Dry Porous Pyroclastic / Sedimentary Deposit"
    } else {
        "Dense Basaltic Lava Flow (eps_r >= 7.2)"
    };

    MarsGeophysicsResult {
        crustal_dichotomy_step_km,
        olympus_crustal_root_km,
        hellas_crustal_thickness_km,
        sharad_relative_permittivity: eps_r,
        inferred_ice_volume_fraction: ice_fraction,
        composition_classification,
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ExoplanetSpectralPoint {
    pub wavelength_um: f64,
    pub model_transit_ppm: f64,
    pub observed_transit_ppm: f64,
    pub error_ppm: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Wasp39bRetrievalSummary {
    pub scale_height_km: f64,
    pub chi2: f64,
    pub dof: usize,
    pub so2_detection_sigma: f64,
    pub co2_peak_ppm: f64,
    pub spectrum: Vec<ExoplanetSpectralPoint>,
}

pub fn retrieve_wasp39b_transmission_spectrum(
    temp_k: f64,
    metallicity_solar: f64,
    so2_ppm: f64,
    co2_scale: f64,
    cloud_mbar: f64,
) -> Wasp39bRetrievalSummary {
    let mu_amu = 2.30 + 0.032 * metallicity_solar.clamp(0.1, 100.0);
    let scale_height_km =
        ((1.380_649e-23 * temp_k.clamp(400.0, 2500.0)) / (mu_amu * 1.660_539e-27 * 4.26)) / 1000.0;

    let one_h_ppm = 365.0 * (scale_height_km / 950.0);
    let base_ppm = 20_950.0;
    let cloud_floor_h = (2.5 / cloud_mbar.clamp(0.05, 100.0)).ln().clamp(-1.5, 3.2);

    let obs_grid: &[(f64, f64, f64)] = &[
        (0.95, 21_120.0, 95.0),
        (1.15, 21_390.0, 85.0),
        (1.40, 21_620.0, 80.0),
        (1.65, 21_160.0, 85.0),
        (1.90, 21_690.0, 90.0),
        (2.25, 21_190.0, 95.0),
        (2.80, 21_780.0, 95.0),
        (3.30, 21_240.0, 90.0),
        (3.75, 21_180.0, 85.0),
        (4.05, 21_540.0, 75.0),
        (4.35, 22_280.0, 70.0),
        (4.70, 21_610.0, 85.0),
        (5.20, 21_310.0, 110.0),
        (6.10, 21_680.0, 115.0),
        (7.00, 21_390.0, 120.0),
        (7.70, 21_640.0, 115.0),
        (8.50, 21_610.0, 120.0),
        (9.30, 21_230.0, 130.0),
    ];

    let model_at = |lam: f64, include_so2: bool| -> f64 {
        let z_boost = (metallicity_solar.max(0.1) / 7.8).ln() * 0.45 + 1.0;
        let gauss = |c: f64, w: f64| (-(lam - c).powi(2) / (2.0 * w * w)).exp();

        let h2o_h = z_boost.max(0.2)
            * (1.15 * gauss(1.15, 0.08)
                + 1.85 * gauss(1.40, 0.11)
                + 2.05 * gauss(1.90, 0.14)
                + 2.25 * gauss(2.80, 0.24)
                + 1.95 * gauss(6.15, 0.55));
        let co2_h = co2_scale.max(0.0)
            * (metallicity_solar.max(0.1) / 7.8).powf(0.55)
            * 3.65
            * gauss(4.35, 0.14);
        let co_h = 1.65 * z_boost.max(0.2) * gauss(4.70, 0.15);
        let so2_h = if include_so2 && so2_ppm > 0.01 {
            let s_amp = (so2_ppm / 4.5).powf(0.38);
            s_amp * (1.58 * gauss(4.05, 0.075) + 1.82 * gauss(7.70, 0.22) + 1.74 * gauss(8.50, 0.24))
        } else {
            0.0
        };
        base_ppm + one_h_ppm * (h2o_h + co2_h + co_h + so2_h).max(cloud_floor_h)
    };

    let mut chi2 = 0.0;
    let mut chi2_no_so2 = 0.0;
    let mut spectrum = Vec::with_capacity(obs_grid.len());
    for &(lam, obs, err) in obs_grid {
        let m_full = model_at(lam, true);
        let m_noso2 = model_at(lam, false);
        chi2 += ((m_full - obs) / err).powi(2);
        chi2_no_so2 += ((m_noso2 - obs) / err).powi(2);
        spectrum.push(ExoplanetSpectralPoint {
            wavelength_um: lam,
            model_transit_ppm: m_full,
            observed_transit_ppm: obs,
            error_ppm: err,
        });
    }

    Wasp39bRetrievalSummary {
        scale_height_km,
        chi2,
        dof: obs_grid.len().saturating_sub(5),
        so2_detection_sigma: (chi2_no_so2 - chi2).max(0.0).sqrt(),
        co2_peak_ppm: model_at(4.35, true) - base_ppm,
        spectrum,
    }
}
