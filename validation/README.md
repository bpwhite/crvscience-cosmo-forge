# CosmoForge Studio — Headless Verification & Validation Report

## Automated Test Harness

All verification runs offline against pure safe Rust (`#![forbid(unsafe_code)]`) implementations with zero `unsafe` blocks or production `.unwrap()` calls:

- **Unit Tests (`src/tests.rs`)**: 7 tests covering Friedmann background cosmology & DESI BAO likelihood, affine-invariant MCMC convergence, Bullet Cluster Rankine–Hugoniot shock bounds, Kaiser–Squires 2D FFT lensing, WASP-39b transmission retrieval, GW170817 standard siren $H_0$ inference, FITS 2880-byte serialization, and SQLite WAL persistence.
- **Headless Algorithm Validation (`tests/headless_algorithm_validation.rs`)**: 13 tests explicitly validating modules `C1` through `A2` across all 6 domains and emitting the deterministic JSON report `validation/cosmoforge_studio_validation_summary.json`.
- **Integration Suite (`tests/integration_suite.rs`)**: 12 end-to-end integration tests verifying procedural 64x64 icon RGBA generation, cross-domain JSON & CSV digest SHA-256 determinism, SQLite WAL Slots 1–4 roundtrips, FITS TAN WCS accuracy, Richardson–Lucy PSF flux conservation, massive-neutrino small-scale `P(k)` suppression, `wgpu` lens uniform serialization & GPU/CPU dispatch, Gaia DR3 tangential velocity scaling, SVG export, and the compiled `cosmoforge-studio digest` CLI.

Run the complete test suite locally:

```bash
cargo test --offline --release
```

Generate a fresh cross-domain SHA-256 verification digest at any time via CLI:

```bash
cosmoforge-studio digest --format json --out validation/cosmoforge_studio_validation_summary.json
```

## Artifacts

- [`cosmoforge_studio_validation_summary.json`](cosmoforge_studio_validation_summary.json) — Structured metrics and `composite_sha256` checksum across all 12 modules (`C1`–`A2`).
- [`headless_screenshot.png`](headless_screenshot.png) — `1600x1000` headless Chrome render of the CosmoForge Studio workstation layout.
