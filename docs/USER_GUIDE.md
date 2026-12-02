# CosmoForge Studio v1.0.0 — User Guide

## Overview

**CosmoForge Studio** is a standalone, native desktop (`eframe`/`egui` 0.31) and headless CLI (`clap` 4.5) workstation for quantitative multi-messenger astrophysics, observational cosmology, X-ray and infrared space-telescope imaging, and planetary science. Every numerical kernel is implemented in safe Rust (`#![forbid(unsafe_code)]`) with zero unsafe blocks in production or test code.

---

## Launching the Workstation & Navigation Hotkeys

Run the interactive workstation from the release binary (`25_CosmoForge-Studio.exe` or `cargo run --release`):

```bash
cosmoforge-studio
```

Launch directly into the workbench without the 6-Domain Campaign Hub splash view:

```bash
cosmoforge-studio --skip-hub
```

### Keyboard Shortcuts

| Hotkey | Action |
| :--- | :--- |
| **`Ctrl + K`** | Toggle Command Palette (supports `ArrowUp`, `ArrowDown`, `Enter`, `Esc` module jump) |
| **`H`** | Toggle between 6-Domain Research Campaign Hub and Active Module Workstation |
| **`B`** | Open Rayon Parallel Affine-Invariant MCMC & FFT Scaling Benchmark Modal |
| **`Z`** | Toggle Zen Full-Canvas Visualization Mode (hides side docks) |
| **`F1`** | Open Graduate Reference Equations & Headless CLI Quick-Reference Modal |
| **`F5` / `F9`** | Save / Load active `WorksetState` to SQLite WAL persistence Slot 1 |

---

## Six Research Domains & Twelve Modules (`C1`–`A2`)

1. **Cosmology & Dark Energy (`C`)**:
   - `C1` — *Hubble Tension & DESI 2024 DR1 BAO (`w0–wa` CPL Cosmology)*
   - `C2` — *Matter Power Spectrum `P(k)` & S8 Massive-Neutrino / AGN Feedback Suppression*
2. **Infrared Deep-Field & Strong Lensing (`I`)**:
   - `I1` — *Cosmic Dawn `JADES-GS-z14-0` Lyman-alpha Break SED Redshift & Damping Wing*
   - `I2` — *`SMACS J0723.3-7327` SIE Strong Lensing Ray-Shooting & Kaiser–Squires 2D FFT Reconstruction*
3. **High-Energy X-Ray Astrophysics (`X`)**:
   - `X1` — *`1E 0657-56` Bullet Cluster Rankine–Hugoniot Bow Shock & SIDM `sigma_DM / m_DM` Bound*
   - `X2` — *Poisson Cash-Statistic `3.55 keV` Stacked Cluster Radiative Line Scanner*
4. **Planetary Geophysics & Exoplanet Atmospheres (`P`)**:
   - `P1` — *Mars Global Surveyor MOLA Altimetry & MRO SHARAD Subsurface Dielectric Ice Inversion*
   - `P2` — *JWST NIRSpec/MIRI `WASP-39b` Transmission Spectroscopy (`CO2`, `SO2`, `H2O`, Clouds)*
5. **Multi-Messenger Gravitational Waves & Galactic Halo (`G`)**:
   - `G1` — *`GW170817` + `NGC 4993` Standard Siren `H0` Marginalized Posterior*
   - `G2` — *ESA Gaia DR3 6D Astrometry & Milky Way Rotation Curve (`NFW` vs. `Burkert` Dark Halo)*
6. **Observatory Archives & FITS/WCS Pipeline (`A`)**:
   - `A1` — *Live IVOA TAP / ADQL & REST Archive Harvester (GWOSC, ESA Gaia DR3, DESI/SDSS, HEASARC/Chandra, JWST MAST, NASA Exoplanet Archive)*
   - `A2` — *`2880`-Byte FITS Primary HDU Reader/Writer, TAN Gnomonic WCS Solver & Annulus Aperture Photometry*

---

## Headless Research CLI Commands

```bash
# List all 12 computational modules across 6 domains
cosmoforge-studio list

# Run parallel Goodman-Weare affine-invariant ensemble MCMC on DESI 2024 + CMB + Pantheon+
cosmoforge-studio mcmc --walkers 64 --steps 500 --dataset desi-cmb-pantheon

# Inspect SMACS J0723 strong lensing & Kaiser-Squires FFT reconstruction
cosmoforge-studio lens --grid 128 --einstein-arcsec 23.97

# Evaluate Bullet Cluster shock dynamics & SIDM bound
cosmoforge-studio xray --kt-kev 17.4 --mach 2.95

# Retrieve WASP-39b atmospheric transmission spectrum
cosmoforge-studio exoplanet --temp-k 1100 --metallicity 7.8 --so2-ppm 4.5

# Compute GW170817 standard siren H0 posterior
cosmoforge-studio siren --chirp-mass 1.188 --distance-mpc 40.0

# Export or inspect a 2880-byte FITS file with TAN WCS aperture photometry
cosmoforge-studio fits-inspect --aperture 6.5 --export-fits jades_stamp.fits

# Run cross-domain SHA-256 verification digest across all 12 modules (JSON or CSV)
cosmoforge-studio digest --format json --out validation/cosmoforge_digest.json
cosmoforge-studio digest --format csv --out validation/cosmoforge_digest.csv

# Execute Rayon ensemble MCMC scaling benchmark
cosmoforge-studio bench
```

---

## SQLite WAL Vault & Publication Exports

From the **File** menu in the desktop workstation:
- **Save / Load SQLite Slot 1–4**: Stores serialized `WorksetState` snapshots with deterministic SHA-256 checksums inside `cosmoforge_studio.sqlite3` (WAL journal mode).
- **Export Workset (`.cfworkset.json`)**: Reproducible parameter bundle with SHA-256 integrity hash.
- **Export Synthetic JWST FITS Stamp (`.fits`)**: Writes a standards-compliant 2880-byte block-padded Primary HDU image with TAN WCS header keywords (`CRPIX`, `CRVAL`, `CDELT`).
- **Export Active Plot (`.svg`)**: Generates standalone vector plots for publication figures.
- **Export Cross-Domain SHA-256 Digest (`.json` / `.csv`)**: Evaluates all 12 modules simultaneously and writes a single auditable summary with `composite_sha256`.
