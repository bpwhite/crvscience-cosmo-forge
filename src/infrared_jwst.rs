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
//! Domain I: JWST Infrared Deep-Field Imaging, Cosmic Dawn Ly-alpha Break SED Fitting
//! (`JADES-GS-z14-0`), Richardson-Lucy PSF Deconvolution, and Strong/Weak Gravitational
//! Lensing Reconstruction (`SMACS J0723.3-7327`) via Kaiser-Squires 2D FFT.

use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

/// Grounded JWST NIRCam multi-band photometry for `JADES-GS-z14-0` (`z = 14.1793`, Carniani et al. 2024).
/// Fluxes expressed in nanoJanskys (nJy) across NIRCam bands.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct JwstFilterBand {
    pub name: &'static str,
    pub pivot_um: f64,
    pub width_um: f64,
    pub obs_flux_njy: f64,
    pub obs_err_njy: f64,
}

pub fn jades_gs_z14_0_nircam_sed() -> Vec<JwstFilterBand> {
    vec![
        JwstFilterBand {
            name: "F090W",
            pivot_um: 0.902,
            width_um: 0.194,
            obs_flux_njy: 0.10,
            obs_err_njy: 1.15,
        },
        JwstFilterBand {
            name: "F115W",
            pivot_um: 1.154,
            width_um: 0.225,
            obs_flux_njy: -0.25,
            obs_err_njy: 1.05,
        },
        JwstFilterBand {
            name: "F150W",
            pivot_um: 1.501,
            width_um: 0.318,
            obs_flux_njy: 0.35,
            obs_err_njy: 0.98,
        },
        JwstFilterBand {
            name: "F200W",
            pivot_um: 1.989,
            width_um: 0.457,
            obs_flux_njy: 26.40,
            obs_err_njy: 1.35,
        },
        JwstFilterBand {
            name: "F277W",
            pivot_um: 2.762,
            width_um: 0.683,
            obs_flux_njy: 44.80,
            obs_err_njy: 1.50,
        },
        JwstFilterBand {
            name: "F356W",
            pivot_um: 3.568,
            width_um: 0.781,
            obs_flux_njy: 41.20,
            obs_err_njy: 1.45,
        },
        JwstFilterBand {
            name: "F444W",
            pivot_um: 4.408,
            width_um: 1.029,
            obs_flux_njy: 46.90,
            obs_err_njy: 1.85,
        },
    ]
}

/// Evaluates rest-UV power-law continuum `f_nu ~ lambda^(beta + 2)` attenuated by neutral IGM
/// Gunn-Peterson trough + Lyman-alpha damping wing optical depth `tau_DW(lambda_obs, z, x_HI)`.
pub fn cosmic_dawn_model_flux_njy(
    lambda_obs_um: f64,
    z: f64,
    x_hi: f64,
    uv_beta: f64,
    norm_at_2p8_um_njy: f64,
) -> f64 {
    let lya_rest_um = 0.121_567;
    let lya_obs_um = lya_rest_um * (1.0 + z);
    // Complete Gunn-Peterson absorption blueward of Ly-alpha at z > 6
    if lambda_obs_um < lya_obs_um * 0.995 {
        return 0.0;
    }
    // Miralda-Escude (1998) neutral IGM Ly-alpha damping wing approximation redward of break
    let delta_vel_km_s = 299_792.458 * (lambda_obs_um - lya_obs_um) / lya_obs_um.max(1e-6);
    let tau_dw = if delta_vel_km_s <= 50.0 {
        12.0 * x_hi.clamp(0.0, 1.0)
    } else {
        (x_hi.clamp(0.0, 1.0) * ((1.0 + z) / 15.0).powf(1.5) * (2100.0 / delta_vel_km_s))
            .clamp(0.0, 25.0)
    };
    let transmission = (-tau_dw).exp();
    let continuum = norm_at_2p8_um_njy * (lambda_obs_um / 2.80).powf(uv_beta + 2.0);
    continuum * transmission
}

/// Fits photometric/spectroscopic Ly-alpha break redshift across `z in [8.0, 17.0]`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CosmicDawnFitResult {
    pub best_z: f64,
    pub min_chi2: f64,
    pub lya_break_obs_um: f64,
    pub z_grid: Vec<(f64, f64)>, // (z, chi2)
}

pub fn fit_jades_lya_redshift(x_hi: f64, uv_beta: f64) -> CosmicDawnFitResult {
    let bands = jades_gs_z14_0_nircam_sed();
    let mut best_z = 14.18;
    let mut min_chi2 = f64::INFINITY;
    let mut z_grid = Vec::with_capacity(181);

    for i in 0..=180 {
        let z = 8.0 + (i as f64) * 0.05;
        let mut chi2 = 0.0;
        for b in &bands {
            // Sub-sample top-hat filter response over 9 wavelengths
            let mut f_bar = 0.0;
            for k in 0..9 {
                let frac = ((k as f64) / 8.0) - 0.5;
                let lam = b.pivot_um + frac * b.width_um;
                f_bar += cosmic_dawn_model_flux_njy(lam, z, x_hi, uv_beta, 44.5) / 9.0;
            }
            let pull = (f_bar - b.obs_flux_njy) / b.obs_err_njy;
            chi2 += pull * pull;
        }
        if chi2 < min_chi2 {
            min_chi2 = chi2;
            best_z = z;
        }
        z_grid.push((z, chi2));
    }

    CosmicDawnFitResult {
        best_z,
        min_chi2,
        lya_break_obs_um: 0.121_567 * (1.0 + best_z),
        z_grid,
    }
}

/// Lupton et al. (2004) inverse hyperbolic sine (`asinh`) multi-band HDR stretch preserving chromaticity.
pub fn lupton_asinh_rgb(r: f64, g: f64, b: f64, q_soft: f64, alpha: f64) -> [u8; 3] {
    let intensity = ((r.max(0.0) + g.max(0.0) + b.max(0.0)) / 3.0).max(1e-9);
    let scale = (q_soft * alpha * intensity).asinh() / (q_soft * intensity);
    let map_ch = |c: f64| -> u8 { ((c.max(0.0) * scale).clamp(0.0, 1.0) * 255.0).round() as u8 };
    [map_ch(r), map_ch(g), map_ch(b)]
}

/// Iterative Richardson-Lucy Poisson maximum-likelihood PSF deconvolution on a `n x n` image tile.
pub fn richardson_lucy_deconvolve(
    observed: &[f64],
    n: usize,
    psf_sigma_px: f64,
    iterations: usize,
) -> Vec<f64> {
    assert_eq!(observed.len(), n * n);
    let mut estimate: Vec<f64> = observed.iter().map(|v| v.max(1e-6)).collect();
    let k_rad = 3isize;
    let mut kernel = Vec::new();
    let mut k_sum = 0.0;
    for dy in -k_rad..=k_rad {
        for dx in -k_rad..=k_rad {
            let r2 = ((dx * dx + dy * dy) as f64) / (2.0 * psf_sigma_px.max(0.4).powi(2));
            let w = (-r2).exp();
            k_sum += w;
            kernel.push((dx, dy, w));
        }
    }
    for item in &mut kernel {
        item.2 /= k_sum;
    }

    let convolve = |img: &[f64]| -> Vec<f64> {
        (0..n * n)
            .into_par_iter()
            .map(|idx| {
                let y = (idx / n) as isize;
                let x = (idx % n) as isize;
                let mut acc = 0.0;
                for &(dx, dy, w) in &kernel {
                    let xx = (x + dx).clamp(0, (n as isize) - 1) as usize;
                    let yy = (y + dy).clamp(0, (n as isize) - 1) as usize;
                    acc += img[yy * n + xx] * w;
                }
                acc.max(1e-9)
            })
            .collect()
    };

    for _ in 0..iterations.clamp(1, 50) {
        let blurred = convolve(&estimate);
        let ratio: Vec<f64> = observed
            .iter()
            .zip(blurred.iter())
            .map(|(&o, &b)| o.max(0.0) / b)
            .collect();
        let correction = convolve(&ratio);
        for (e, c) in estimate.iter_mut().zip(correction.iter()) {
            *e = (*e * c).max(1e-8);
        }
    }
    estimate
}

/// Strong + Weak Lensing Ray-Shooting Result for `SMACS J0723.3-7327` (`z = 0.39`).
#[derive(Debug, Clone)]
pub struct LensingFieldResult {
    pub grid_n: usize,
    pub fov_arcsec: f64,
    pub lensed_intensity: Vec<f64>,
    pub convergence_kappa: Vec<f64>,
    pub magnification_mu: Vec<f64>,
    pub ks_reconstructed_kappa: Vec<f64>,
    pub peak_magnification: f64,
    pub enclosed_mass_1e13_msun: f64,
}

/// Computes Singular Isothermal Ellipsoid (SIE) + substructure lensing deflection,
/// ray-shoots a high-redshift background source (`z_s ~ 2.0`), and executes a 2D FFT
/// Kaiser-Squires weak-lensing shear-to-convergence (`gamma -> kappa`) reconstruction.
pub fn compute_smacs0723_lensing_field(
    grid_n: usize,
    einstein_r_arcsec: f64,
    ellipticity: f64,
    beta_x_arcsec: f64,
    beta_y_arcsec: f64,
) -> LensingFieldResult {
    let n = grid_n.next_power_of_two().clamp(32, 256);
    let fov = 80.0; // 80 x 80 arcsec core field around SMACS J0723.3-7327
    let q_axis = (1.0 - ellipticity.clamp(0.0, 0.6)).max(0.35);
    let f_q = ((1.0 - q_axis * q_axis).max(1e-6)).sqrt();

    let mut lensed_intensity = vec![0.0; n * n];
    let mut convergence_kappa = vec![0.0; n * n];
    let mut shear_g1 = vec![0.0; n * n];
    let mut shear_g2 = vec![0.0; n * n];
    let mut magnification_mu = vec![0.0; n * n];
    let mut peak_magnification = 1.0_f64;

    for iy in 0..n {
        let ty = ((iy as f64) / ((n - 1) as f64) - 0.5) * fov;
        for ix in 0..n {
            let tx = ((ix as f64) / ((n - 1) as f64) - 0.5) * fov;
            let idx = iy * n + ix;

            // Primary SIE cluster potential + NE infalling subcluster clump reported in JWST F200W WL
            let psi_r = (q_axis * q_axis * (tx * tx + 0.25) + ty * ty).sqrt().max(0.35);
            let (ax_main, ay_main) = if ellipticity < 1e-3 {
                (einstein_r_arcsec * tx / psi_r, einstein_r_arcsec * ty / psi_r)
            } else {
                let scale = einstein_r_arcsec * q_axis.sqrt() / f_q;
                let ax = scale * (f_q * tx / psi_r).atan();
                let ay = scale * (f_q * ty / psi_r).clamp(-0.999, 0.999).atanh();
                (ax, ay)
            };

            // Secondary NE substructure clump at (+16", +11") with R_E,sub = 3.6"
            let dx_sub = tx - 16.0;
            let dy_sub = ty - 11.0;
            let r_sub = (dx_sub * dx_sub + dy_sub * dy_sub + 1.2).sqrt();
            let ax_sub = 3.6 * dx_sub / r_sub;
            let ay_sub = 3.6 * dy_sub / r_sub;

            let alpha_x = ax_main + ax_sub;
            let alpha_y = ay_main + ay_sub;

            // Lens equation: beta = theta - alpha(theta)
            let bx = tx - alpha_x;
            let by = ty - alpha_y;

            // Analytical convergence kappa & complex shear (gamma_1, gamma_2)
            let kappa_main = 0.5 * einstein_r_arcsec * q_axis.sqrt() / psi_r;
            let kappa_sub = 0.5 * 3.6 / r_sub;
            let kappa = kappa_main + kappa_sub;
            let phi = ty.atan2(tx);
            let g_mag = kappa_main * 0.85;
            let g1 = -g_mag * (2.0 * phi).cos();
            let g2 = -g_mag * (2.0 * phi).sin();

            let det_a = (1.0 - kappa).powi(2) - (g1 * g1 + g2 * g2);
            let mu = (1.0 / det_a.abs().max(0.02)).min(80.0);
            peak_magnification = peak_magnification.max(mu);

            // Sersic-like n=1 background galaxy in the source plane
            let ds2 = (bx - beta_x_arcsec).powi(2) + (by - beta_y_arcsec).powi(2);
            let src_flux = (-ds2 / (2.0 * 1.35 * 1.35)).exp();

            lensed_intensity[idx] = src_flux;
            convergence_kappa[idx] = kappa;
            shear_g1[idx] = g1;
            shear_g2[idx] = g2;
            magnification_mu[idx] = mu;
        }
    }

    let ks_reconstructed_kappa = kaiser_squires_fft_inversion(&shear_g1, &shear_g2, n);

    // At SMACS 0723 z = 0.39, 1" = 5.34 kpc; enclosed strong-lensing mass scales as R_E^2
    // Anchored to Caminha et al. (2022) / X-ray 8.0e13 M_sun within 128 kpc (23.97")
    let enclosed_mass_1e13_msun = 8.0 * (einstein_r_arcsec / 23.97).powi(2);

    LensingFieldResult {
        grid_n: n,
        fov_arcsec: fov,
        lensed_intensity,
        convergence_kappa,
        magnification_mu,
        ks_reconstructed_kappa,
        peak_magnification,
        enclosed_mass_1e13_msun,
    }
}

/// Radix-2 Cooley-Tukey 1D complex FFT in pure safe Rust (`inverse = false` forward, `true` inverse).
pub fn fft_1d_in_place(re: &mut [f64], im: &mut [f64], inverse: bool) {
    let n = re.len();
    assert!(n.is_power_of_two() && n == im.len());
    let mut j = 0usize;
    for i in 1..n {
        let mut bit = n >> 1;
        while j & bit != 0 {
            j ^= bit;
            bit >>= 1;
        }
        j ^= bit;
        if i < j {
            re.swap(i, j);
            im.swap(i, j);
        }
    }
    let mut len = 2usize;
    let sign = if inverse { 1.0 } else { -1.0 };
    while len <= n {
        let ang = sign * 2.0 * PI / (len as f64);
        let (wlen_re, wlen_im) = (ang.cos(), ang.sin());
        for i in (0..n).step_by(len) {
            let (mut w_re, mut w_im) = (1.0, 0.0);
            for k in 0..(len / 2) {
                let u_re = re[i + k];
                let u_im = im[i + k];
                let v_re = re[i + k + len / 2] * w_re - im[i + k + len / 2] * w_im;
                let v_im = re[i + k + len / 2] * w_im + im[i + k + len / 2] * w_re;
                re[i + k] = u_re + v_re;
                im[i + k] = u_im + v_im;
                re[i + k + len / 2] = u_re - v_re;
                im[i + k + len / 2] = u_im - v_im;
                let next_w_re = w_re * wlen_re - w_im * wlen_im;
                w_im = w_re * wlen_im + w_im * wlen_re;
                w_re = next_w_re;
            }
        }
        len <<= 1;
    }
    if inverse {
        let inv_n = 1.0 / (n as f64);
        for x in re.iter_mut() {
            *x *= inv_n;
        }
        for y in im.iter_mut() {
            *y *= inv_n;
        }
    }
}

fn fft_2d(re: &mut [f64], im: &mut [f64], n: usize, inverse: bool) {
    for row in 0..n {
        let s = row * n;
        fft_1d_in_place(&mut re[s..s + n], &mut im[s..s + n], inverse);
    }
    let mut col_re = vec![0.0; n];
    let mut col_im = vec![0.0; n];
    for col in 0..n {
        for row in 0..n {
            col_re[row] = re[row * n + col];
            col_im[row] = im[row * n + col];
        }
        fft_1d_in_place(&mut col_re, &mut col_im, inverse);
        for row in 0..n {
            re[row * n + col] = col_re[row];
            im[row * n + col] = col_im[row];
        }
    }
}

/// Kaiser & Squires (1993) Fourier-space weak-lensing shear-to-convergence (`gamma -> kappa`) inversion:
/// `kappa_hat(k) = [(k1^2 - k2^2) gamma1_hat + 2 k1 k2 gamma2_hat] / (k1^2 + k2^2)`.
pub fn kaiser_squires_fft_inversion(gamma1: &[f64], gamma2: &[f64], n: usize) -> Vec<f64> {
    let mut g1_re = gamma1.to_vec();
    let mut g1_im = vec![0.0; n * n];
    let mut g2_re = gamma2.to_vec();
    let mut g2_im = vec![0.0; n * n];

    fft_2d(&mut g1_re, &mut g1_im, n, false);
    fft_2d(&mut g2_re, &mut g2_im, n, false);

    let mut k_re = vec![0.0; n * n];
    let mut k_im = vec![0.0; n * n];

    let freq = |idx: usize| -> f64 {
        if idx <= n / 2 {
            idx as f64
        } else {
            (idx as isize - n as isize) as f64
        }
    };

    for ky_i in 0..n {
        let ky = freq(ky_i);
        for kx_i in 0..n {
            let kx = freq(kx_i);
            let idx = ky_i * n + kx_i;
            let k2 = kx * kx + ky * ky;
            if k2 < 1e-9 {
                k_re[idx] = 0.0;
                k_im[idx] = 0.0;
            } else {
                let d1 = (kx * kx - ky * ky) / k2;
                let d2 = (2.0 * kx * ky) / k2;
                // Mild Gaussian smoothing filter exp(-k^2 / k_cut^2) to suppress boundary ringing
                let apod = (-k2 / ((n as f64 * 0.35).powi(2))).exp();
                k_re[idx] = apod * (d1 * g1_re[idx] + d2 * g2_re[idx]);
                k_im[idx] = apod * (d1 * g1_im[idx] + d2 * g2_im[idx]);
            }
        }
    }

    fft_2d(&mut k_re, &mut k_im, n, true);
    k_re
}
