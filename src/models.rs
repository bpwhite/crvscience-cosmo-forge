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
//! Core domain enumerations, workset state schema (`.cfworkset.json`), and grounded
//! NASA / ESA / DESI / LVK benchmark catalogs.

use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};

/// Speed of light in vacuum (km/s).
pub const C_KM_S: f64 = 299_792.458;
/// Gravitational constant in astrophysical units: kpc * (km/s)^2 / M_sun.
pub const G_KPC_KMS2_MSUN: f64 = 4.300_917_270e-6;
/// Boltzmann constant in eV / K.
pub const KB_EV_K: f64 = 8.617_333_262e-5;

/// Six primary research domains in CosmoForge Studio.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum ResearchDomain {
    Cosmology,
    InfraredJwst,
    XrayHeasarc,
    PlanetaryExo,
    MultiMessengerGaia,
    AgencyFitsPipeline,
}

impl ResearchDomain {
    pub const ALL: [ResearchDomain; 6] = [
        ResearchDomain::Cosmology,
        ResearchDomain::InfraredJwst,
        ResearchDomain::XrayHeasarc,
        ResearchDomain::PlanetaryExo,
        ResearchDomain::MultiMessengerGaia,
        ResearchDomain::AgencyFitsPipeline,
    ];

    pub fn code(&self) -> &'static str {
        match self {
            Self::Cosmology => "C",
            Self::InfraredJwst => "I",
            Self::XrayHeasarc => "X",
            Self::PlanetaryExo => "P",
            Self::MultiMessengerGaia => "G",
            Self::AgencyFitsPipeline => "A",
        }
    }

    pub fn title(&self) -> &'static str {
        match self {
            Self::Cosmology => "Precision Cosmology & Expansion Tensions",
            Self::InfraredJwst => "JWST Infrared Deep Fields & Lensing",
            Self::XrayHeasarc => "High-Energy X-Ray Clusters & Dark Matter",
            Self::PlanetaryExo => "Planetary Altimetry, Radar & Exoplanets",
            Self::MultiMessengerGaia => "Gravitational Sirens & Gaia 6D Dynamics",
            Self::AgencyFitsPipeline => "Live Space Agency TAP & FITS/WCS Lab",
        }
    }
}

/// Twelve PhD-level analytical modules across the six research domains.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum ModuleId {
    /// C1: Hubble Tension & Dynamical Dark Energy (w0-wa Affine MCMC)
    C1HubbleDarkEnergy,
    /// C2: S8 Cosmic Shear Growth Tension & Massive Neutrino Free-Streaming
    C2S8NeutrinoGrowth,
    /// I1: JWST NIRCam/NIRSpec Cosmic Dawn SED & Ly-alpha Photo-z (JADES-GS-z14-0)
    I1CosmicDawnSed,
    /// I2: Strong & Weak Lensing Kaiser-Squires Mass Reconstruction (SMACS J0723.3-7327)
    I2StrongWeakLensing,
    /// X1: Chandra/XMM Merging Cluster Shock & SIDM Bound (1E 0657-56 Bullet Cluster)
    X1BulletClusterSidm,
    /// X2: X-Ray Continuum & 3.5 keV Sterile Neutrino Decay Line Cash-Stat Scanner
    X2SterileNeutrinoLine,
    /// P1: Mars MOLA Laser Altimetry, Crustal Dichotomy & SHARAD Ice Radar
    P1MarsMolaRadar,
    /// P2: JWST NIRSpec/MIRI Exoplanet Transmission Retrieval (WASP-39b)
    P2ExoplanetRetrieval,
    /// G1: LVK Matched-Filter Chirp & Standard Siren H0 Inference (GW170817 + NGC 4993)
    G1StandardSirenGw,
    /// G2: ESA Gaia DR3 6D Phase-Space & Galactic Halo Core-Cusp Rotation Curve
    G2GaiaHaloRotation,
    /// A1: Multi-Agency IVOA TAP / REST Live Archive Harvester
    A1AgencyTapHarvester,
    /// A2: Native 2880-Byte FITS/WCS Inspector & Elliptical Aperture Photometry
    A2FitsWcsPhotometry,
}

impl ModuleId {
    pub const ALL: [ModuleId; 12] = [
        Self::C1HubbleDarkEnergy,
        Self::C2S8NeutrinoGrowth,
        Self::I1CosmicDawnSed,
        Self::I2StrongWeakLensing,
        Self::X1BulletClusterSidm,
        Self::X2SterileNeutrinoLine,
        Self::P1MarsMolaRadar,
        Self::P2ExoplanetRetrieval,
        Self::G1StandardSirenGw,
        Self::G2GaiaHaloRotation,
        Self::A1AgencyTapHarvester,
        Self::A2FitsWcsPhotometry,
    ];

    pub fn code(&self) -> &'static str {
        match self {
            Self::C1HubbleDarkEnergy => "C1",
            Self::C2S8NeutrinoGrowth => "C2",
            Self::I1CosmicDawnSed => "I1",
            Self::I2StrongWeakLensing => "I2",
            Self::X1BulletClusterSidm => "X1",
            Self::X2SterileNeutrinoLine => "X2",
            Self::P1MarsMolaRadar => "P1",
            Self::P2ExoplanetRetrieval => "P2",
            Self::G1StandardSirenGw => "G1",
            Self::G2GaiaHaloRotation => "G2",
            Self::A1AgencyTapHarvester => "A1",
            Self::A2FitsWcsPhotometry => "A2",
        }
    }

    pub fn domain(&self) -> ResearchDomain {
        match self {
            Self::C1HubbleDarkEnergy | Self::C2S8NeutrinoGrowth => ResearchDomain::Cosmology,
            Self::I1CosmicDawnSed | Self::I2StrongWeakLensing => ResearchDomain::InfraredJwst,
            Self::X1BulletClusterSidm | Self::X2SterileNeutrinoLine => ResearchDomain::XrayHeasarc,
            Self::P1MarsMolaRadar | Self::P2ExoplanetRetrieval => ResearchDomain::PlanetaryExo,
            Self::G1StandardSirenGw | Self::G2GaiaHaloRotation => {
                ResearchDomain::MultiMessengerGaia
            }
            Self::A1AgencyTapHarvester | Self::A2FitsWcsPhotometry => {
                ResearchDomain::AgencyFitsPipeline
            }
        }
    }

    pub fn title(&self) -> &'static str {
        match self {
            Self::C1HubbleDarkEnergy => "Hubble Tension & DESI w0-wa Dark Energy MCMC",
            Self::C2S8NeutrinoGrowth => "S8 Weak-Lensing Growth & Neutrino Mass Hierarchy",
            Self::I1CosmicDawnSed => "JWST Cosmic Dawn Ly-alpha Break SED (JADES-GS-z14-0)",
            Self::I2StrongWeakLensing => "Strong/Weak Lensing Reconstruction (SMACS 0723)",
            Self::X1BulletClusterSidm => "Bullet Cluster Bow-Shock & SIDM Cross-Section",
            Self::X2SterileNeutrinoLine => "X-Ray Plasma & 3.5 keV Dark Matter Line Scanner",
            Self::P1MarsMolaRadar => "Mars MOLA Topography, Gravity & SHARAD Ice Radar",
            Self::P2ExoplanetRetrieval => "JWST Exoplanet Transmission Retrieval (WASP-39b)",
            Self::G1StandardSirenGw => "GW170817 Matched Filter & Standard Siren H0",
            Self::G2GaiaHaloRotation => "ESA Gaia DR3 6D Dynamics & Halo Core-Cusp Fit",
            Self::A1AgencyTapHarvester => "Live NASA / ESA / GWOSC Archive TAP Harvester",
            Self::A2FitsWcsPhotometry => "FITS 2880-Byte HDU, WCS & Aperture Photometry",
        }
    }

    pub fn open_problem(&self) -> &'static str {
        match self {
            Self::C1HubbleDarkEnergy => {
                "~5-sigma H0 tension (Planck 67.36 vs SH0ES 73.04 km/s/Mpc) & DESI 2024 evolving dark energy (w0 > -1, wa < 0)"
            }
            Self::C2S8NeutrinoGrowth => {
                "CMB vs cosmic-shear S8 amplitude offset (0.832 vs 0.790) & cosmological neutrino mass sum (< 0.072 eV)"
            }
            Self::I1CosmicDawnSed => {
                "Overabundant luminous galaxies < 300 Myr post-Big Bang (JADES-GS-z14-0 at z = 14.1793, M_UV = -20.81)"
            }
            Self::I2StrongWeakLensing => {
                "Cluster dark matter substructure & high-z magnification mapping in SMACS J0723.3-7327 (z = 0.39)"
            }
            Self::X1BulletClusterSidm => {
                "Collisional ICM gas vs collisionless dark matter offset in 1E 0657-56 bounding sigma_DM / m_DM"
            }
            Self::X2SterileNeutrinoLine => {
                "Testing keV-scale sterile neutrino radiative decay (m_s ~ 7.1 keV -> 3.55 keV photon) in cluster halos"
            }
            Self::P1MarsMolaRadar => {
                "Origin of the Martian hemispheric crustal dichotomy & buried mid-latitude glacial water ice"
            }
            Self::P2ExoplanetRetrieval => {
                "Disequilibrium sulfur photochemistry (SO2 at 4.05/7.7/8.5 um) & super-solar metallicity in WASP-39b"
            }
            Self::G1StandardSirenGw => {
                "Distance-ladder-independent H0 inference via multi-messenger BNS sirens (GW170817 + NGC 4993)"
            }
            Self::G2GaiaHaloRotation => {
                "Cold dark matter NFW cusp vs cored Burkert/baryonic-feedback halo profiles in spiral & dwarf galaxies"
            }
            Self::A1AgencyTapHarvester => {
                "Reproducible cross-mission federation across NASA MAST, Exoplanet Archive, ESA Gaia, XMM & GWOSC"
            }
            Self::A2FitsWcsPhotometry => {
                "Sub-arcsecond WCS astrometry, background-annulus deblending & Poisson-limited SNR extraction"
            }
        }
    }
}

/// Grounded DESI 2024 DR1 BAO tracer measurement (`arXiv:2404.03002`).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BaoMeasurement {
    pub tracer: String,
    pub z_eff: f64,
    /// Isotropic D_V / r_d if anisotropic split is unavailable (e.g., BGS).
    pub dv_over_rd: Option<(f64, f64)>,
    /// Transverse comoving distance D_M / r_d (mean, 1-sigma).
    pub dm_over_rd: Option<(f64, f64)>,
    /// Hubble distance D_H / r_d = c / (H(z) r_d) (mean, 1-sigma).
    pub dh_over_rd: Option<(f64, f64)>,
}

/// Returns the verified 7-bin DESI 2024 DR1 BAO dataset (`arXiv:2404.03002`).
pub fn desi_2024_dr1_bao_catalog() -> Vec<BaoMeasurement> {
    vec![
        BaoMeasurement {
            tracer: "BGS".to_string(),
            z_eff: 0.295,
            dv_over_rd: Some((7.9417, 0.0761)),
            dm_over_rd: None,
            dh_over_rd: None,
        },
        BaoMeasurement {
            tracer: "LRG1".to_string(),
            z_eff: 0.510,
            dv_over_rd: None,
            dm_over_rd: Some((13.5876, 0.1684)),
            dh_over_rd: Some((21.8629, 0.4289)),
        },
        BaoMeasurement {
            tracer: "LRG2".to_string(),
            z_eff: 0.706,
            dv_over_rd: None,
            dm_over_rd: Some((17.3507, 0.1799)),
            dh_over_rd: Some((19.4553, 0.3339)),
        },
        BaoMeasurement {
            tracer: "LRG3+ELG1".to_string(),
            z_eff: 0.934,
            dv_over_rd: None,
            dm_over_rd: Some((21.5756, 0.1618)),
            dh_over_rd: Some((17.6415, 0.2010)),
        },
        BaoMeasurement {
            tracer: "ELG2".to_string(),
            z_eff: 1.321,
            dv_over_rd: None,
            dm_over_rd: Some((27.6009, 0.3246)),
            dh_over_rd: Some((14.1760, 0.2246)),
        },
        BaoMeasurement {
            tracer: "QSO".to_string(),
            z_eff: 1.484,
            dv_over_rd: None,
            dm_over_rd: Some((30.5119, 0.7636)),
            dh_over_rd: Some((12.8170, 0.5180)),
        },
        BaoMeasurement {
            tracer: "Lya".to_string(),
            z_eff: 2.330,
            dv_over_rd: None,
            dm_over_rd: Some((38.9890, 0.5317)),
            dh_over_rd: Some((8.6315, 0.1011)),
        },
    ]
}

/// Halo density profile selector for Module G2.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum HaloProfileKind {
    NfwCuspy,
    BurkertCored,
    EinastoCurved,
}

/// Dataset likelihood combination for Module C1 MCMC.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum CosmoDatasetCombo {
    Planck2018Base,
    DesiDr1BaoOnly,
    DesiCmbPantheonPlus,
    DesiCmbDesSn5Yr,
    ShoesDirectPrior,
}

impl CosmoDatasetCombo {
    pub fn label(&self) -> &'static str {
        match self {
            Self::Planck2018Base => "Planck 2018 TT,TE,EE+lowE+lensing",
            Self::DesiDr1BaoOnly => "DESI 2024 DR1 BAO + BBN",
            Self::DesiCmbPantheonPlus => "DESI DR1 BAO + CMB + PantheonPlus",
            Self::DesiCmbDesSn5Yr => "DESI DR1 BAO + CMB + DES-SN5YR",
            Self::ShoesDirectPrior => "DESI DR1 BAO + SH0ES Cepheid H0 Prior",
        }
    }
}

/// Complete serializable workstation state shared between native Rust SQLite slots
/// and the browser `.cfworkset.json` workset format.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct WorksetState {
    pub schema_version: String,
    pub workset_name: String,
    pub active_module: ModuleId,
    // Domain C parameters
    pub h0_km_s_mpc: f64,
    pub omega_m: f64,
    pub omega_b_h2: f64,
    pub w0_fld: f64,
    pub wa_fld: f64,
    pub rd_mpc: f64,
    pub sigma8_0: f64,
    pub sum_mnu_ev: f64,
    pub agn_baryon_feedback: f64,
    pub cosmo_combo: CosmoDatasetCombo,
    pub mcmc_walkers: usize,
    pub mcmc_steps: usize,
    // Domain I parameters
    pub jades_z_trial: f64,
    pub jades_x_hi: f64,
    pub jades_uv_slope_beta: f64,
    pub asinh_softening_q: f64,
    pub smacs_einstein_arcsec: f64,
    pub smacs_ellipticity: f64,
    pub source_beta_x_arcsec: f64,
    pub source_beta_y_arcsec: f64,
    // Domain X parameters
    pub bullet_kt_kev: f64,
    pub bullet_mach: f64,
    pub bullet_offset_kpc: f64,
    pub bullet_surface_density_g_cm2: f64,
    pub sterile_mass_kev: f64,
    pub sterile_sin2_2theta_1e11: f64,
    // Domain P parameters
    pub mars_crust_density_kg_m3: f64,
    pub mars_mantle_density_kg_m3: f64,
    pub sharad_two_way_us: f64,
    pub sharad_layer_depth_m: f64,
    pub wasp39_temp_k: f64,
    pub wasp39_metallicity_solar: f64,
    pub wasp39_so2_ppm: f64,
    pub wasp39_co2_scale: f64,
    pub wasp39_cloud_mbar: f64,
    // Domain G parameters
    pub gw_chirp_mass_msun: f64,
    pub gw_distance_mpc: f64,
    pub gw_inclination_deg: f64,
    pub ngc4993_v_rec_km_s: f64,
    pub ngc4993_sigma_pec_km_s: f64,
    pub halo_kind: HaloProfileKind,
    pub halo_vmax_km_s: f64,
    pub halo_rs_kpc: f64,
    pub disk_mass_1e10_msun: f64,
    // Domain A parameters
    pub aperture_radius_px: f64,
    pub annulus_inner_px: f64,
    pub annulus_outer_px: f64,
    pub sha256_digest: String,
}

impl Default for WorksetState {
    fn default() -> Self {
        let mut s = Self {
            schema_version: "cosmoforge-workset-v1.0".to_string(),
            workset_name: "Baseline Planck18 + DESI24 + JWST + LVK".to_string(),
            active_module: ModuleId::C1HubbleDarkEnergy,
            // Grounded Planck 2018 / DESI 2024 baseline
            h0_km_s_mpc: 67.97,
            omega_m: 0.307,
            omega_b_h2: 0.0224,
            w0_fld: -0.83,
            wa_fld: -0.75,
            rd_mpc: 147.09,
            sigma8_0: 0.811,
            sum_mnu_ev: 0.06,
            agn_baryon_feedback: 0.35,
            cosmo_combo: CosmoDatasetCombo::DesiCmbPantheonPlus,
            mcmc_walkers: 48,
            mcmc_steps: 240,
            // Grounded JADES-GS-z14-0 & SMACS J0723.3-7327
            jades_z_trial: 14.1793,
            jades_x_hi: 0.65,
            jades_uv_slope_beta: -2.20,
            asinh_softening_q: 8.5,
            smacs_einstein_arcsec: 23.97, // 128 kpc at 5.34 kpc/arcsec
            smacs_ellipticity: 0.24,
            source_beta_x_arcsec: 2.2,
            source_beta_y_arcsec: -1.4,
            // Grounded 1E 0657-56 Bullet Cluster & 3.5 keV scanner
            bullet_kt_kev: 17.4,
            bullet_mach: 2.95,
            bullet_offset_kpc: 150.0,
            bullet_surface_density_g_cm2: 0.28,
            sterile_mass_kev: 7.10,
            sterile_sin2_2theta_1e11: 4.5,
            // Grounded Mars MOLA & WASP-39b
            mars_crust_density_kg_m3: 2900.0,
            mars_mantle_density_kg_m3: 3500.0,
            sharad_two_way_us: 8.40,
            sharad_layer_depth_m: 710.0,
            wasp39_temp_k: 1100.0,
            wasp39_metallicity_solar: 7.8,
            wasp39_so2_ppm: 4.5,
            wasp39_co2_scale: 1.0,
            wasp39_cloud_mbar: 2.5,
            // Grounded GW170817 + NGC 4993 & Gaia DR3 halo
            gw_chirp_mass_msun: 1.188,
            gw_distance_mpc: 40.0,
            gw_inclination_deg: 152.0,
            ngc4993_v_rec_km_s: 3017.0,
            ngc4993_sigma_pec_km_s: 150.0,
            halo_kind: HaloProfileKind::NfwCuspy,
            halo_vmax_km_s: 198.0,
            halo_rs_kpc: 16.5,
            disk_mass_1e10_msun: 5.2,
            // Aperture photometry defaults
            aperture_radius_px: 6.5,
            annulus_inner_px: 10.0,
            annulus_outer_px: 15.0,
            sha256_digest: String::new(),
        };
        s.refresh_digest();
        s
    }
}

impl WorksetState {
    /// Computes deterministic SHA-256 provenance digest of all scientific parameters.
    pub fn refresh_digest(&mut self) {
        self.sha256_digest.clear();
        if let Ok(raw) = serde_json::to_vec(self) {
            let mut hasher = Sha256::new();
            hasher.update(&raw);
            let hash = hasher.finalize();
            self.sha256_digest = hash.iter().map(|b| format!("{:02x}", b)).collect();
        }
    }
}
