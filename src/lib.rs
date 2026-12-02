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
//! # CosmoForge Studio (`cosmoforge-studio` v1.0.0)
//!
//! Graduate-level multi-messenger astrophysics, observational cosmology,
//! high-energy X-ray/infrared telescope imaging, and planetary science workbench.
//!
//! All modules enforce `#![forbid(unsafe_code)]` and expose deterministic,
//! multithreaded (`rayon`) and GPU-accelerated (`wgpu` 24.0) solvers grounded in
//! publicly available NASA, ESA, DESI, and LIGO-Virgo-KAGRA datasets.

pub mod agency_harvester;
pub mod cosmology;
pub mod digest;
pub mod fits_io;
pub mod gpu_pipeline;
pub mod gui;
pub mod icon;
pub mod infrared_jwst;
pub mod models;
pub mod multimessenger_gaia;
pub mod planetary_exo;
pub mod storage;
pub mod xray_heasarc;

#[cfg(test)]
mod tests;
