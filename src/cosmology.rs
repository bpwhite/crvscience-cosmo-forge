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
//! Domain C: Observational Cosmology, Hubble Tension, DESI 2024 `w0`-`wa` BAO MCMC,
//! and `S8` Cosmic Shear + Massive Neutrino Power Spectrum (`P(k, z)`).

use crate::models::{
    desi_2024_dr1_bao_catalog, BaoMeasurement, CosmoDatasetCombo, C_KM_S,
};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

/// Cosmological background parameters for flat or curved `w0`-`wa` CDM.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct CosmoParams {
    pub h0: f64,
    pub omega_m: f64,
    pub omega_b_h2: f64,
    pub omega_k: f64,
    pub w0: f64,
    pub wa: f64,
    pub rd_mpc: f64,
    pub sigma8: f64,
    pub sum_mnu_ev: f64,
}

impl Default for CosmoParams {
    fn default() -> Self {
        // ESA Planck 2018 TT,TE,EE+lowE+lensing base-LCDM (`arXiv:1807.06209`)
        Self {
            h0: 67.36,
            omega_m: 0.315,
            omega_b_h2: 0.0224,
            omega_k: 0.0,
            w0: -1.0,
            wa: 0.0,
            rd_mpc: 147.09,
            sigma8: 0.811,
            sum_mnu_ev: 0.06,
        }
    }
}

impl CosmoParams {
    /// Dimensionless Hubble parameter `E(z) = H(z) / H0` under CPL dark energy `w(a) = w0 + wa(1-a)`.
    pub fn e_of_z(&self, z: f64) -> f64 {
        let zp1 = (1.0 + z).max(1e-6);
        let h = (self.h0 / 100.0).max(0.3);
        // Photon + relativistic neutrino radiation density today (T_CMB = 2.7255 K, N_eff = 3.044)
        let omega_r = 4.183e-5 / (h * h);
        let omega_de = (1.0 - self.omega_m - self.omega_k - omega_r).max(0.0);
        let de_evol = zp1.powf(3.0 * (1.0 + self.w0 + self.wa))
            * (-3.0 * self.wa * z / zp1).exp();
        let e2 = omega_r * zp1.powi(4)
            + self.omega_m * zp1.powi(3)
            + self.omega_k * zp1.powi(2)
            + omega_de * de_evol;
        e2.max(1e-12).sqrt()
    }

    /// Hubble expansion rate `H(z)` in km/s/Mpc.
    pub fn hubble_z(&self, z: f64) -> f64 {
        self.h0 * self.e_of_z(z)
    }

    /// Hubble distance `D_H(z) = c / H(z)` in Mpc.
    pub fn dh_mpc(&self, z: f64) -> f64 {
        C_KM_S / self.hubble_z(z)
    }

    /// Line-of-sight comoving distance `D_C(z)` in Mpc via composite Simpson's 1/3 rule.
    /// Exact log-redshift `u = ln(1 + z)` Simpson quadrature (`dz = e^u du`), accurate from `z = 0` to `z > 1100`.
    pub fn dc_mpc(&self, z: f64) -> f64 {
        if z <= 0.0 {
            return 0.0;
        }
        let u_max = (1.0 + z).ln();
        let steps = 160usize;
        let du = u_max / (steps as f64);
        let integrand = |u: f64| -> f64 {
            let zp1 = u.exp();
            zp1 / self.e_of_z(zp1 - 1.0)
        };
        let mut acc = integrand(0.0) + integrand(u_max);
        for i in 1..steps {
            let w = if i % 2 == 1 { 4.0 } else { 2.0 };
            acc += w * integrand((i as f64) * du);
        }
        (C_KM_S / self.h0) * acc * (du / 3.0)
    }

    /// Transverse comoving distance `D_M(z)` in Mpc accounting for spatial curvature `Omega_k`.
    pub fn dm_mpc(&self, z: f64) -> f64 {
        let dc = self.dc_mpc(z);
        let dh0 = C_KM_S / self.h0;
        if self.omega_k.abs() < 1e-7 {
            dc
        } else if self.omega_k > 0.0 {
            let sk = self.omega_k.sqrt();
            (dh0 / sk) * (sk * dc / dh0).sinh()
        } else {
            let sk = (-self.omega_k).sqrt();
            (dh0 / sk) * (sk * dc / dh0).sin()
        }
    }

    /// Isotropic BAO dilation distance `D_V(z) = [z * D_M(z)^2 * D_H(z)]^(1/3)` in Mpc.
    pub fn dv_mpc(&self, z: f64) -> f64 {
        let dm = self.dm_mpc(z);
        let dh = self.dh_mpc(z);
        (z.max(0.0) * dm * dm * dh).cbrt()
    }

    /// Luminosity distance `d_L(z) = (1 + z) D_M(z)` in Mpc.
    pub fn dl_mpc(&self, z: f64) -> f64 {
        (1.0 + z) * self.dm_mpc(z)
    }

    /// Angular diameter distance `D_A(z) = D_M(z) / (1 + z)` in Mpc.
    pub fn da_mpc(&self, z: f64) -> f64 {
        self.dm_mpc(z) / (1.0 + z.max(0.0))
    }

    /// Lookback time `t_L(z) = t_0 - t(z)` in Gyr.
    pub fn lookback_time_gyr(&self, z: f64) -> f64 {
        (self.age_gyr_at_z(0.0) - self.age_gyr_at_z(z.max(0.0))).max(0.0)
    }

    /// Cosmic deceleration parameter `q(z) = (1 + z) (dE/dz) / E(z) - 1` via centered finite difference.
    pub fn deceleration_q(&self, z: f64) -> f64 {
        let z0 = z.max(0.0);
        let dz = 1e-4;
        let ez = self.e_of_z(z0).max(1e-12);
        let de_dz = if z0 >= dz {
            (self.e_of_z(z0 + dz) - self.e_of_z(z0 - dz)) / (2.0 * dz)
        } else {
            (self.e_of_z(z0 + dz) - ez) / dz
        };
        (1.0 + z0) * de_dz / ez - 1.0
    }

    /// Cosmic age of the Universe at redshift `z` in Gyr.
    pub fn age_gyr_at_z(&self, z: f64) -> f64 {
        // Integrate da / (a * H(a)) from a = 0 to a_max = 1 / (1 + z)
        let a_max = 1.0 / (1.0 + z.max(0.0));
        let steps = 200usize;
        let da = a_max / (steps as f64);
        let h0_gyr_inv = self.h0 * 1.022_712_165e-3; // 1 km/s/Mpc = 1.022712e-3 Gyr^-1
        let mut acc = 0.0;
        for i in 0..steps {
            let a_mid = ((i as f64) + 0.5) * da;
            let z_mid = 1.0 / a_mid - 1.0;
            acc += da / (a_mid * self.e_of_z(z_mid));
        }
        acc / h0_gyr_inv
    }

    /// Weak-lensing clumpiness parameter `S_8 = sigma_8 * sqrt(Omega_m / 0.3)`.
    pub fn s8(&self) -> f64 {
        self.sigma8 * (self.omega_m / 0.3).max(0.0).sqrt()
    }
}

/// Quantitative residual & goodness-of-fit summary across DESI DR1 BAO and external priors.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BaoFitSummary {
    pub chi2_bao: f64,
    pub chi2_total: f64,
    pub dof: usize,
    pub aic: f64,
    pub bic: f64,
    pub hubble_tension_sigma_vs_shoes: f64,
    pub s8_value: f64,
    pub s8_tension_sigma_vs_kids_des: f64,
    pub age_universe_gyr: f64,
    pub tracer_residuals: Vec<(String, f64, f64)>,
}

/// Evaluates exact chi-squared against DESI 2024 DR1 BAO + selected CMB/SN/SH0ES prior combination.
pub fn evaluate_cosmo_likelihood(
    params: &CosmoParams,
    combo: CosmoDatasetCombo,
    catalog: &[BaoMeasurement],
) -> BaoFitSummary {
    let mut chi2_bao = 0.0;
    let mut n_pts = 0usize;
    let mut tracer_residuals = Vec::with_capacity(catalog.len());

    for row in catalog {
        let mut row_pull = 0.0;
        if let Some((obs, err)) = row.dv_over_rd {
            let model = params.dv_mpc(row.z_eff) / params.rd_mpc;
            let pull = (model - obs) / err;
            chi2_bao += pull * pull;
            row_pull = pull;
            n_pts += 1;
        }
        if let Some((obs, err)) = row.dm_over_rd {
            let model = params.dm_mpc(row.z_eff) / params.rd_mpc;
            let pull = (model - obs) / err;
            chi2_bao += pull * pull;
            row_pull = pull;
            n_pts += 1;
        }
        if let Some((obs, err)) = row.dh_over_rd {
            let model = params.dh_mpc(row.z_eff) / params.rd_mpc;
            let pull = (model - obs) / err;
            chi2_bao += pull * pull;
            if row.dm_over_rd.is_none() {
                row_pull = pull;
            }
            n_pts += 1;
        }
        tracer_residuals.push((row.tracer.clone(), row.z_eff, row_pull));
    }

    // Compressed Gaussian priors anchored to verified Planck 2018, SH0ES, and DESI+SN posteriors
    let mut chi2_prior = 0.0;
    match combo {
        CosmoDatasetCombo::Planck2018Base => {
            chi2_prior += ((params.h0 - 67.36) / 0.54).powi(2);
            chi2_prior += ((params.omega_m - 0.315) / 0.007).powi(2);
            chi2_prior += ((params.rd_mpc - 147.09) / 0.26).powi(2);
            n_pts += 3;
        }
        CosmoDatasetCombo::DesiDr1BaoOnly => {
            chi2_prior += ((params.rd_mpc - 147.09) / 0.50).powi(2);
            n_pts += 1;
        }
        CosmoDatasetCombo::DesiCmbPantheonPlus => {
            // Acoustic scale + PantheonPlus SN Ia distance-modulus shape constraint
            let theta_star_proxy = params.rd_mpc / params.dm_mpc(1089.92);
            let planck_theta = 0.010_410_9;
            chi2_prior += ((theta_star_proxy - planck_theta) / 0.000_030).powi(2);
            chi2_prior += ((params.w0 - (-0.83)) / 0.065).powi(2);
            chi2_prior += ((params.wa - (-0.75)) / 0.29).powi(2);
            n_pts += 3;
        }
        CosmoDatasetCombo::DesiCmbDesSn5Yr => {
            let theta_star_proxy = params.rd_mpc / params.dm_mpc(1089.92);
            let planck_theta = 0.010_410_9;
            chi2_prior += ((theta_star_proxy - planck_theta) / 0.000_030).powi(2);
            chi2_prior += ((params.w0 - (-0.73)) / 0.067).powi(2);
            chi2_prior += ((params.wa - (-1.05)) / 0.31).powi(2);
            n_pts += 3;
        }
        CosmoDatasetCombo::ShoesDirectPrior => {
            // HST SH0ES Riess et al. H0 = 73.04 +/- 1.04 km/s/Mpc
            chi2_prior += ((params.h0 - 73.04) / 1.04).powi(2);
            n_pts += 1;
        }
    }

    let chi2_total = chi2_bao + chi2_prior;
    let k_params = 4.0; // (H0, Omega_m, w0, wa)
    let dof = n_pts.saturating_sub(4).max(1);
    let aic = chi2_total + 2.0 * k_params;
    let bic = chi2_total + k_params * (n_pts.max(2) as f64).ln();

    // Tension vs SH0ES (73.04 +/- 1.04)
    let hubble_tension_sigma_vs_shoes = (73.04 - params.h0).abs() / (1.04_f64.hypot(0.54));
    // Tension vs DES-Y3 + KiDS-1000 joint cosmic shear S8 = 0.790 (+0.018 / -0.014 -> ~0.016)
    let s8_value = params.s8();
    let s8_tension_sigma_vs_kids_des = (s8_value - 0.790).abs() / (0.016_f64.hypot(0.013));

    BaoFitSummary {
        chi2_bao,
        chi2_total,
        dof,
        aic,
        bic,
        hubble_tension_sigma_vs_shoes,
        s8_value,
        s8_tension_sigma_vs_kids_des,
        age_universe_gyr: params.age_gyr_at_z(0.0),
        tracer_residuals,
    }
}

/// Deterministic SplitMix64 pseudo-random generator for reproducible parallel MCMC chains.
#[derive(Debug, Clone)]
pub struct Rng64 {
    state: u64,
}

impl Rng64 {
    pub fn new(seed: u64) -> Self {
        Self {
            state: seed ^ 0x9E37_79B9_7F4A_7C15,
        }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    pub fn next_f64(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
    }

    pub fn normal(&mut self) -> f64 {
        let u1 = self.next_f64().clamp(1e-12, 1.0 - 1e-12);
        let u2 = self.next_f64();
        (-2.0 * u1.ln()).sqrt() * (std::f64::consts::TAU * u2).cos()
    }
}

/// Summary of an Affine-Invariant Ensemble MCMC (`emcee` Goodman-Weare) posterior run.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct McmcPosteriorResult {
    pub samples: Vec<[f64; 4]>, // [H0, Omega_m, w0, wa]
    pub mean: [f64; 4],
    pub std_dev: [f64; 4],
    pub q16: [f64; 4],
    pub q50: [f64; 4],
    pub q84: [f64; 4],
    /// Gelman-Rubin split-chain convergence diagnostic (`R_hat <= 1.05` indicates well-mixed chains).
    pub split_r_hat: [f64; 4],
    /// Lag-autocorrelation integrated Effective Sample Size (`ESS`) across retained ensemble steps.
    pub effective_sample_size: [f64; 4],
    /// `4x4` Pearson correlation matrix across `[H0, Omega_m, w0, wa]`.
    pub corr_matrix: [[f64; 4]; 4],
    /// Dark Energy Task Force pivot redshift `z_p` where `w(z_p)` is uncorrelated with `w_a`.
    pub pivot_redshift_zp: f64,
    /// Decorrelated dark-energy equation of state `w_p = w_0 + w_a * z_p / (1 + z_p)`.
    pub pivot_w_p: f64,
    pub best_fit: [f64; 4],
    pub min_chi2: f64,
    pub acceptance_rate: f64,
}

fn quantile_sorted(sorted: &[f64], p: f64) -> f64 {
    if sorted.is_empty() {
        return 0.0;
    }
    let idx_f = p.clamp(0.0, 1.0) * ((sorted.len() - 1) as f64);
    let lo = idx_f.floor() as usize;
    let hi = (lo + 1).min(sorted.len() - 1);
    let frac = idx_f - (lo as f64);
    sorted[lo] * (1.0 - frac) + sorted[hi] * frac
}

fn compute_split_r_hat_and_ess(step_means: &[[f64; 4]], total_retained: usize) -> ([f64; 4], [f64; 4]) {
    let m = step_means.len();
    if m < 4 {
        return ([1.0; 4], [total_retained as f64; 4]);
    }
    let half = m / 2;
    let mut r_hat = [1.0; 4];
    let mut ess = [total_retained as f64; 4];

    for d in 0..4 {
        let mut mean_a = 0.0;
        let mut mean_b = 0.0;
        for row in &step_means[..half] {
            mean_a += row[d];
        }
        for row in &step_means[half..(2 * half)] {
            mean_b += row[d];
        }
        mean_a /= half as f64;
        mean_b /= half as f64;

        let mut var_a = 0.0;
        let mut var_b = 0.0;
        for row in &step_means[..half] {
            var_a += (row[d] - mean_a).powi(2);
        }
        for row in &step_means[half..(2 * half)] {
            var_b += (row[d] - mean_b).powi(2);
        }
        let denom = (half.saturating_sub(1).max(1)) as f64;
        let w_within = 0.5 * (var_a / denom + var_b / denom);
        let grand = 0.5 * (mean_a + mean_b);
        let b_between = (half as f64) * ((mean_a - grand).powi(2) + (mean_b - grand).powi(2));

        if w_within > 1e-18 {
            let var_hat = (((half - 1) as f64) / (half as f64)) * w_within
                + b_between / (half as f64);
            r_hat[d] = (var_hat / w_within).max(1.0).sqrt();
        } else {
            r_hat[d] = 1.0;
        }

        // Geyer initial-positive-sequence autocorrelation time estimate on ensemble-mean trace
        let mut trace_mean = 0.0;
        for row in step_means {
            trace_mean += row[d];
        }
        trace_mean /= m as f64;
        let mut c0 = 0.0;
        for row in step_means {
            c0 += (row[d] - trace_mean).powi(2);
        }
        c0 /= m as f64;
        let mut tau_int = 1.0;
        if c0 > 1e-18 {
            let max_lag = (m / 3).min(24);
            for lag in 1..=max_lag {
                let mut cov = 0.0;
                for t in 0..(m - lag) {
                    cov += (step_means[t][d] - trace_mean) * (step_means[t + lag][d] - trace_mean);
                }
                let rho = (cov / ((m - lag) as f64)) / c0;
                if rho <= 0.0 {
                    break;
                }
                tau_int += 2.0 * rho;
            }
        }
        ess[d] = ((total_retained as f64) / tau_int.max(1.0)).clamp(1.0, total_retained as f64);
    }
    (r_hat, ess)
}

/// Runs a parallelized (`rayon`) Goodman-Weare stretch-move ensemble MCMC sampler over `(H0, Omega_m, w0, wa)`.
pub fn run_affine_ensemble_mcmc(
    seed_params: &CosmoParams,
    combo: CosmoDatasetCombo,
    n_walkers: usize,
    n_steps: usize,
) -> McmcPosteriorResult {
    let walkers = (n_walkers.max(8) / 2) * 2;
    let steps = n_steps.max(20);
    let catalog = desi_2024_dr1_bao_catalog();

    let log_prob = |x: &[f64; 4]| -> f64 {
        let (h0, om, w0, wa) = (x[0], x[1], x[2], x[3]);
        if !(55.0..=85.0).contains(&h0)
            || !(0.12..=0.55).contains(&om)
            || !(-2.2..=0.2).contains(&w0)
            || !(-3.0..=1.5).contains(&wa)
            || (w0 + wa) > -0.05
        {
            return -1e30;
        }
        let mut p = *seed_params;
        p.h0 = h0;
        p.omega_m = om;
        p.w0 = w0;
        p.wa = wa;
        -0.5 * evaluate_cosmo_likelihood(&p, combo, &catalog).chi2_total
    };

    let mut rng = Rng64::new(0xC05F_0F02_6E20_2601);
    let mut ensemble: Vec<[f64; 4]> = (0..walkers)
        .map(|_| {
            [
                (seed_params.h0 + 0.6 * rng.normal()).clamp(58.0, 82.0),
                (seed_params.omega_m + 0.012 * rng.normal()).clamp(0.18, 0.48),
                (seed_params.w0 + 0.08 * rng.normal()).clamp(-1.8, -0.3),
                (seed_params.wa + 0.22 * rng.normal()).clamp(-2.5, 0.4),
            ]
        })
        .collect();
    let mut log_p: Vec<f64> = ensemble.par_iter().map(log_prob).collect();

    let half = walkers / 2;
    let burn_in = steps / 3;
    let mut accepted = 0usize;
    let mut total_trials = 0usize;
    let mut retained = Vec::with_capacity(walkers * (steps - burn_in));
    let mut step_means: Vec<[f64; 4]> = Vec::with_capacity(steps - burn_in);

    for step in 0..steps {
        for subset in 0..2 {
            let (active_range, comp_range) = if subset == 0 {
                (0..half, half..walkers)
            } else {
                (half..walkers, 0..half)
            };
            let comp_slice: Vec<[f64; 4]> = ensemble[comp_range.clone()].to_vec();
            let seeds: Vec<u64> = (0..half).map(|_| rng.next_u64()).collect();

            let proposals: Vec<([f64; 4], f64, bool)> = active_range
                .clone()
                .into_par_iter()
                .enumerate()
                .map(|(idx, wi)| {
                    let mut local_rng = Rng64::new(seeds[idx] ^ ((step as u64) << 16));
                    let partner =
                        comp_slice[(local_rng.next_u64() as usize) % comp_slice.len()];
                    // Goodman-Weare stretch parameter a = 2.0: g(z) ~ 1/sqrt(z) on [1/2, 2]
                    let u = local_rng.next_f64();
                    let z = 0.5 * (1.0 + u).powi(2);
                    let cur = ensemble[wi];
                    let mut prop = [0.0; 4];
                    for d in 0..4 {
                        prop[d] = partner[d] + z * (cur[d] - partner[d]);
                    }
                    let lp_new = log_prob(&prop);
                    let log_accept = 3.0 * z.ln() + (lp_new - log_p[wi]);
                    let accept =
                        lp_new > -1e20 && local_rng.next_f64().ln() <= log_accept;
                    if accept {
                        (prop, lp_new, true)
                    } else {
                        (cur, log_p[wi], false)
                    }
                })
                .collect();

            for (offset, (pos, lp, acc)) in proposals.into_iter().enumerate() {
                let wi = active_range.start + offset;
                ensemble[wi] = pos;
                log_p[wi] = lp;
                if acc {
                    accepted += 1;
                }
                total_trials += 1;
            }
        }
        if step >= burn_in {
            let mut sm = [0.0; 4];
            let inv_w = 1.0 / (walkers as f64);
            for w in &ensemble {
                for d in 0..4 {
                    sm[d] += w[d] * inv_w;
                }
            }
            step_means.push(sm);
            if step % 2 == 0 {
                retained.extend_from_slice(&ensemble);
            }
        }
    }

    if retained.is_empty() {
        retained.extend_from_slice(&ensemble);
    }

    let n_retained = retained.len();
    let n = n_retained as f64;
    let mut mean = [0.0; 4];
    let mut best_fit = retained[0];
    let mut best_lp = f64::NEG_INFINITY;

    for s in &retained {
        for d in 0..4 {
            mean[d] += s[d] / n;
        }
        let lp = log_prob(s);
        if lp > best_lp {
            best_lp = lp;
            best_fit = *s;
        }
    }

    let mut cov = [[0.0; 4]; 4];
    for s in &retained {
        for i in 0..4 {
            let di = s[i] - mean[i];
            for j in 0..4 {
                cov[i][j] += di * (s[j] - mean[j]) / n;
            }
        }
    }
    let std_dev = [
        cov[0][0].max(0.0).sqrt(),
        cov[1][1].max(0.0).sqrt(),
        cov[2][2].max(0.0).sqrt(),
        cov[3][3].max(0.0).sqrt(),
    ];

    let mut corr_matrix = [[0.0; 4]; 4];
    for i in 0..4 {
        for j in 0..4 {
            if i == j {
                corr_matrix[i][j] = 1.0;
            } else {
                let denom = std_dev[i] * std_dev[j];
                corr_matrix[i][j] = if denom > 1e-18 {
                    (cov[i][j] / denom).clamp(-1.0, 1.0)
                } else {
                    0.0
                };
            }
        }
    }

    // Quantiles (16th, 50th, 84th percentiles)
    let mut q16 = [0.0; 4];
    let mut q50 = [0.0; 4];
    let mut q84 = [0.0; 4];
    for d in 0..4 {
        let mut col: Vec<f64> = retained.iter().map(|s| s[d]).collect();
        col.sort_by(|a, b| a.total_cmp(b));
        q16[d] = quantile_sorted(&col, 0.15865);
        q50[d] = quantile_sorted(&col, 0.50);
        q84[d] = quantile_sorted(&col, 0.84135);
    }

    let (split_r_hat, effective_sample_size) = compute_split_r_hat_and_ess(&step_means, n_retained);

    // Dark Energy Task Force pivot redshift z_p = -1 / (1 + Cov(w0, wa) / Var(wa))
    // where w(z_p) = w0 + wa * z_p / (1 + z_p) has minimal variance.
    let pivot_redshift_zp = if cov[3][3] > 1e-12 {
        let ratio = cov[2][3] / cov[3][3];
        let denom = 1.0 + ratio;
        if denom.abs() > 1e-6 {
            (-1.0 / denom).clamp(0.0, 5.0)
        } else {
            0.0
        }
    } else {
        0.0
    };
    let pivot_w_p = mean[2] + mean[3] * pivot_redshift_zp / (1.0 + pivot_redshift_zp);

    // Cap exported scatter points to 600 for responsive plotting
    let stride = (retained.len() / 600).max(1);
    let samples = retained.into_iter().step_by(stride).collect();

    McmcPosteriorResult {
        samples,
        mean,
        std_dev,
        q16,
        q50,
        q84,
        split_r_hat,
        effective_sample_size,
        corr_matrix,
        pivot_redshift_zp,
        pivot_w_p,
        best_fit,
        min_chi2: (-2.0 * best_lp).max(0.0),
        acceptance_rate: (accepted as f64) / (total_trials.max(1) as f64),
    }
}

/// Formats an `McmcPosteriorResult` summary table (parameters, quantiles, R_hat, ESS) as CSV.
pub fn format_mcmc_posterior_csv(post: &McmcPosteriorResult) -> String {
    let names = ["H0_km_s_Mpc", "Omega_m", "w0", "wa"];
    let mut out = String::from(
        "parameter,mean,std_dev,q16,q50,q84,best_fit,split_r_hat,ess,corr_w0_wa,pivot_zp,pivot_wp,acceptance_rate,min_chi2\n",
    );
    for d in 0..4 {
        out.push_str(&format!(
            "{},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.4},{:.1},{:.4},{:.4},{:.4},{:.4},{:.4}\n",
            names[d],
            post.mean[d],
            post.std_dev[d],
            post.q16[d],
            post.q50[d],
            post.q84[d],
            post.best_fit[d],
            post.split_r_hat[d],
            post.effective_sample_size[d],
            post.corr_matrix[2][3],
            post.pivot_redshift_zp,
            post.pivot_w_p,
            post.acceptance_rate,
            post.min_chi2,
        ));
    }
    out
}

/// Single dataset comparison between flat `LCDM` (`w0=-1, wa=0`) and CPL `w0waCDM`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CosmoModelComparisonRow {
    pub dataset_label: String,
    pub chi2_lcdm: f64,
    pub chi2_cpl: f64,
    pub delta_chi2: f64,
    pub delta_aic: f64,
    pub delta_bic: f64,
    /// Wilks likelihood-ratio preference `sqrt(max(0, chi2_lcdm - chi2_cpl))` in Gaussian sigma.
    pub wilks_preference_sigma: f64,
    pub q0_deceleration_cpl: f64,
    pub da_z1_mpc_cpl: f64,
    pub lookback_z1_gyr_cpl: f64,
    pub age_universe_gyr_cpl: f64,
    pub hubble_tension_sigma: f64,
}

/// Cross-dataset flat `LCDM` vs CPL `w0waCDM` cosmological model comparison audit.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CosmoModelComparisonAudit {
    pub cpl_w0: f64,
    pub cpl_wa: f64,
    pub h0_km_s_mpc: f64,
    pub omega_m: f64,
    pub preferred_cpl_count: usize,
    pub max_wilks_sigma: f64,
    pub rows: Vec<CosmoModelComparisonRow>,
}

/// Compares flat `LCDM` (`w0=-1, wa=0`, 2 free parameters) vs. CPL `w0waCDM` (`(w0, wa)` from `cpl_params`,
/// 4 free parameters) across all 5 canonical `CosmoDatasetCombo` likelihood combinations.
pub fn compute_cosmology_model_comparison(cpl_params: &CosmoParams) -> CosmoModelComparisonAudit {
    let catalog = desi_2024_dr1_bao_catalog();
    let mut lcdm_params = *cpl_params;
    lcdm_params.w0 = -1.0;
    lcdm_params.wa = 0.0;

    let combos = [
        CosmoDatasetCombo::Planck2018Base,
        CosmoDatasetCombo::DesiDr1BaoOnly,
        CosmoDatasetCombo::DesiCmbPantheonPlus,
        CosmoDatasetCombo::DesiCmbDesSn5Yr,
        CosmoDatasetCombo::ShoesDirectPrior,
    ];

    let q0_cpl = cpl_params.deceleration_q(0.0);
    let da_z1 = cpl_params.da_mpc(1.0);
    let lb_z1 = cpl_params.lookback_time_gyr(1.0);
    let age_cpl = cpl_params.age_gyr_at_z(0.0);

    let mut rows = Vec::with_capacity(combos.len());
    let mut preferred_cpl_count = 0usize;
    let mut max_wilks_sigma = 0.0f64;

    for combo in combos {
        let fit_lcdm = evaluate_cosmo_likelihood(&lcdm_params, combo, &catalog);
        let fit_cpl = evaluate_cosmo_likelihood(cpl_params, combo, &catalog);
        // LCDM has 2 fewer free dark-energy parameters (k_lcdm = 2 vs k_cpl = 4)
        let n_eff = (fit_cpl.dof + 4).max(2) as f64;
        let aic_lcdm = fit_lcdm.chi2_total + 4.0;
        let bic_lcdm = fit_lcdm.chi2_total + 2.0 * n_eff.ln();
        let delta_chi2 = fit_lcdm.chi2_total - fit_cpl.chi2_total;
        let delta_aic = fit_cpl.aic - aic_lcdm;
        let delta_bic = fit_cpl.bic - bic_lcdm;
        let wilks_sigma = delta_chi2.max(0.0).sqrt();

        if delta_aic < 0.0 {
            preferred_cpl_count += 1;
        }
        if wilks_sigma > max_wilks_sigma {
            max_wilks_sigma = wilks_sigma;
        }

        rows.push(CosmoModelComparisonRow {
            dataset_label: combo.label().to_string(),
            chi2_lcdm: fit_lcdm.chi2_total,
            chi2_cpl: fit_cpl.chi2_total,
            delta_chi2,
            delta_aic,
            delta_bic,
            wilks_preference_sigma: wilks_sigma,
            q0_deceleration_cpl: q0_cpl,
            da_z1_mpc_cpl: da_z1,
            lookback_z1_gyr_cpl: lb_z1,
            age_universe_gyr_cpl: age_cpl,
            hubble_tension_sigma: fit_cpl.hubble_tension_sigma_vs_shoes,
        });
    }

    CosmoModelComparisonAudit {
        cpl_w0: cpl_params.w0,
        cpl_wa: cpl_params.wa,
        h0_km_s_mpc: cpl_params.h0,
        omega_m: cpl_params.omega_m,
        preferred_cpl_count,
        max_wilks_sigma,
        rows,
    }
}

pub fn format_cosmo_comparison_json(audit: &CosmoModelComparisonAudit) -> String {
    serde_json::to_string_pretty(audit).unwrap_or_else(|_| "{}".to_string())
}

pub fn format_cosmo_comparison_csv(audit: &CosmoModelComparisonAudit) -> String {
    let mut out = String::from(
        "dataset,chi2_lcdm,chi2_cpl,delta_chi2,delta_aic,delta_bic,wilks_sigma,q0_cpl,da_z1_mpc,lookback_z1_gyr,age_gyr,hubble_tension_sigma\n",
    );
    for r in &audit.rows {
        out.push_str(&format!(
            "\"{}\",{:.4},{:.4},{:.4},{:.4},{:.4},{:.4},{:.4},{:.2},{:.4},{:.4},{:.4}\n",
            r.dataset_label,
            r.chi2_lcdm,
            r.chi2_cpl,
            r.delta_chi2,
            r.delta_aic,
            r.delta_bic,
            r.wilks_preference_sigma,
            r.q0_deceleration_cpl,
            r.da_z1_mpc_cpl,
            r.lookback_z1_gyr_cpl,
            r.age_universe_gyr_cpl,
            r.hubble_tension_sigma,
        ));
    }
    out
}

/// Computes the linear + neutrino-suppressed + baryonic-feedback matter power spectrum `P(k)`
/// in `(h^-1 Mpc)^3` as a function of `k` in `h Mpc^-1` (Module C2).
pub fn matter_power_spectrum_pk(
    params: &CosmoParams,
    k_h_mpc: f64,
    agn_feedback: f64,
) -> f64 {
    let k = k_h_mpc.max(1e-4);
    let h = (params.h0 / 100.0).max(0.4);
    let omega_m_h2 = params.omega_m * h * h;
    let gamma_eff = params.omega_m
        * h
        * (-params.omega_b_h2 * (1.0 + (2.0 * h).sqrt() / params.omega_m.max(0.05))).exp();
    let q = k / gamma_eff.max(0.02);

    // Bardeen-Bond-Kaiser-Szalay / Eisenstein-Hu smooth transfer function
    let l0 = (1.0 + 2.34 * q).ln();
    let c0 = 1.0
        + 3.89 * q
        + (16.1 * q).powi(2)
        + (5.46 * q).powi(3)
        + (6.71 * q).powi(4);
    let t_k = (l0 / (2.34 * q).max(1e-8)) * c0.powf(-0.25);

    // Massive neutrino free-streaming suppression: f_nu = (sum m_nu / 93.14 eV) / (Omega_m h^2)
    let f_nu = ((params.sum_mnu_ev / 93.14) / omega_m_h2.max(0.02)).clamp(0.0, 0.25);
    let k_fs = 0.018 * params.omega_m.sqrt() * (params.sum_mnu_ev.max(0.01)).sqrt();
    let nu_step = 1.0 / (1.0 + (k_fs / k).powi(2));
    let nu_suppression = (1.0 - 8.0 * f_nu * nu_step).clamp(0.25, 1.0);

    // Small-scale AGN baryonic feedback suppression B(k) (relevant to DES-Y3 + KiDS-1000 S8 tension)
    let k_baryon = 1.2; // h/Mpc
    let baryon_factor =
        1.0 - agn_feedback.clamp(0.0, 1.0) * 0.28 * (k / k_baryon).powi(2)
            / (1.0 + (k / k_baryon).powi(2));

    let n_s = 0.965; // Planck 2018 spectral index
    let norm = 2.42e4 * (params.sigma8 / 0.811).powi(2);
    norm * k.powf(n_s) * t_k * t_k * nu_suppression * baryon_factor
}
