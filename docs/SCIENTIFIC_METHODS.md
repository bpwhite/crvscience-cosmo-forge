# CosmoForge Studio — Scientific & Mathematical Methods

All numerical algorithms in `cosmoforge-studio` run natively in double-precision (`f64`) safe Rust (`#![forbid(unsafe_code)]`), with optional `wgpu` WGSL compute shaders (`src/gpu_pipeline.rs`) falling back cleanly to multithreaded CPU execution (`rayon`).

---

## 1. Observational Cosmology & Dark Energy (`src/cosmology.rs`)

### 1.1 CPL `w0–wa` Friedmann Background & Quadrature
Under the Chevallier–Polarski–Linder (CPL) parameterization $w(a) = w_0 + w_a (1 - a)$ with scale factor $a = (1 + z)^{-1}$, the dimensionless Hubble parameter is:

$$E(z) = \sqrt{\Omega_r (1+z)^4 + \Omega_m (1+z)^3 + \Omega_k (1+z)^2 + \Omega_{\mathrm{DE}} (1+z)^{3(1+w_0+w_a)} \exp\!\left(-\frac{3 w_a z}{1+z}\right)}$$

Comoving distance $D_C(z) = \frac{c}{H_0} \int_0^{\ln(1+z)} \frac{e^u}{E(e^u - 1)} \, \mathrm{d}u$ is evaluated via 160-step log-redshift Simpson 1/3 quadrature, supporting curved geometries ($D_M$), Hubble distances ($D_H = c/H(z)$), and volume-averaged BAO distances $D_V(z) = [z D_M^2(z) D_H(z)]^{1/3}$. Likelihoods (`chi2`, `AIC`, `BIC`, tension sigma vs. SH0ES and KiDS/DES) are computed directly against DESI 2024 DR1 BAO tracers (`BGS`, `LRG1`, `LRG2`, `LRG3+ELG1`, `ELG2`, `QSO`, `Lya QSO`).

### 1.2 Goodman–Weare Affine-Invariant Ensemble MCMC (`run_affine_ensemble_mcmc`)
Parallel walkers split into two complementary ensembles evolve via Goodman & Weare (2010) stretch moves $X'_i = X_j + Z (X_i - X_j)$ with density $g(Z) \propto Z^{-1/2}$ on $[1/a_s, a_s]$ ($a_s = 2.0$), using Rayon parallel likelihood evaluations over `(H0, Omega_m, w0, wa)`.

### 1.3 Matter Power Spectrum `P(k)` (`matter_power_spectrum_pk`)
Combines the Eisenstein–Hu / BBKS smooth transfer function $T(k)$ with massive neutrino free-streaming suppression $f_\nu = (\sum m_\nu / 93.14\,\mathrm{eV}) / (\Omega_m h^2)$ below the free-streaming scale $k_{\mathrm{fs}}$ and baryonic AGN feedback suppression above $k = 1.2\,h\,\mathrm{Mpc}^{-1}$.

---

## 2. JWST Cosmic Dawn & Gravitational Lensing (`src/infrared_jwst.rs`)

### 2.1 Lyman-Alpha Break & Gunn–Peterson Damping Wing
Models `JADES-GS-z14-0` NIRCam multi-band photometry with a rest-UV continuum $f_\nu \propto \lambda^{\beta + 2}$ attenuated blueward of $\lambda_{\mathrm{Ly}\alpha}(1+z)$ and modulated redward by a Miralda-Escudé (1998) neutral IGM optical depth $\tau_{\mathrm{DW}}(\lambda, z, x_{\mathrm{HI}})$, integrated over each NIRCam top-hat filter bandpass.

### 2.2 SIE Strong Lensing & Kaiser–Squires 2D FFT (`compute_smacs0723_lensing_field`)
Evaluates Singular Isothermal Ellipsoid (SIE) deflection angles $\vec{\alpha}(\vec{\theta})$ plus the NE infalling substructure clump in `SMACS J0723.3-7327` ($R_E \approx 23.97''$), maps critical curve magnifications $\mu = |\det A|^{-1}$, ray-shoots a Sérsic background galaxy, and reconstructs convergence $\kappa(\vec{\theta})$ from shear $(\gamma_1, \gamma_2)$ in Fourier space using a 2D radix-2 Cooley–Tukey FFT (`kaiser_squires_fft_inversion`). Images support Richardson–Lucy Poisson PSF deconvolution and Lupton et al. (2004) `asinh` chromatic stretch.

---

## 3. High-Energy Cluster Physics (`src/xray_heasarc.rs`)

- **Bullet Cluster Bow Shock (`analyze_bullet_cluster`)**: Solves monatomic ionized ICM ($\gamma = 5/3$) Rankine–Hugoniot density compression and temperature jumps across Mach number $\mathcal{M}$, derives sound speed $c_s \approx 516\sqrt{kT_{\mathrm{keV}}}\,\mathrm{km\,s^{-1}}$, and computes upper bounds on dark-matter self-interaction cross section $\sigma_{\mathrm{DM}} / m_{\mathrm{DM}} \le \tau_{\max} / \Sigma_{\mathrm{DM}}$.
- **Sterile Neutrino Cash-Statistic Scan (`scan_xray_sterile_neutrino_line`)**: Computes thermal bremsstrahlung continuum + Fe K$\alpha$ complex ($6.70\,\mathrm{keV}$ rest) + radiative decay feature ($E_\gamma = m_s / 2$) convolved with CCD resolution ($\sigma_{\mathrm{CCD}} = 0.055\,\mathrm{keV}$) using Cash (1979) Poisson deviance $C = 2 \sum [M_i - D_i + D_i \ln(D_i/M_i)]$.

---

## 4. Planetary Geophysics & Exoplanets (`src/planetary_exo.rs`)

- **Mars MOLA & SHARAD**: Evaluates Airy crustal dichotomy steps, Tharsis crustal roots, and Hellas basin thinning alongside two-way radar delay inversion for bulk subsurface relative permittivity $\varepsilon_r$ and volumetric water-ice fraction.
- **JWST `WASP-39b` Retrieval**: Evaluates isothermal/metallicity-scaled atmospheric scale height $H = k_B T / (\mu m_p g)$ and multi-band NIRSpec/MIRI transit depths $(R_p / R_\star)^2$ resolving H2O, CO2 ($4.35\,\mu\mathrm{m}$), CO, and photochemical SO2 features.

---

## 5. Multi-Messenger Standard Sirens & Gaia DR3 (`src/multimessenger_gaia.rs`)

- **`GW170817` + `NGC 4993`**: Models Newtonian quadrupole inspiral frequency & strain amplitude, polarization weighting across inclination angle $\iota$, and marginalized $H_0$ posteriors combining gravitational luminosity distance uncertainty with host-galaxy recession velocity and peculiar velocity dispersion.
- **Gaia DR3 6D Astrometry & Dark Matter Rotation**: Transforms `(RA, Dec, parallax, pm_ra, pm_dec, rv)` into Galactocentric coordinates and fits Milky Way circular velocities against `NFW` cuspy vs. `Burkert` cored dark matter halo profiles plus exponential baryonic disk & Hernquist bulge components.

---

## 6. FITS I/O & Deterministic Persistence (`src/fits_io.rs`, `src/storage.rs`, `src/digest.rs`)

Implements pure-Rust 2880-byte FITS Primary HDU serialization/parsing (`BITPIX = -32`, big-endian IEEE floats), TAN gnomonic WCS projection (`pixel_to_radec`), sky-annulus aperture photometry (`m_AB`, SNR), SQLite WAL persistence across 4 workset slots, and SHA-256 verification digests across all 12 modules.
