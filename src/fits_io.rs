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
//! Domain A2: Pure Safe-Rust FITS (`2880`-byte HDU) Primary Image Parser, Writer,
//! TAN Gnomonic World Coordinate System (`WCS`) Solver, and Annulus-Subtracted Aperture Photometry.

use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct FitsImage2D {
    pub width: usize,
    pub height: usize,
    pub bitpix: i32,
    pub bscale: f64,
    pub bzero: f64,
    pub object_name: String,
    pub telescope: String,
    pub crpix1: f64,
    pub crpix2: f64,
    pub crval1_deg: f64,
    pub crval2_deg: f64,
    pub cdelt1_deg: f64,
    pub cdelt2_deg: f64,
    pub headers: BTreeMap<String, String>,
    pub pixels: Vec<f64>,
}

impl FitsImage2D {
    pub fn pixel_to_radec(&self, x_px: f64, y_px: f64) -> (f64, f64) {
        let dx_rad = ((x_px + 1.0) - self.crpix1) * self.cdelt1_deg.to_radians();
        let dy_rad = ((y_px + 1.0) - self.crpix2) * self.cdelt2_deg.to_radians();
        let ra0 = self.crval1_deg.to_radians();
        let dec0 = self.crval2_deg.to_radians();
        let rho = dx_rad.hypot(dy_rad);
        if rho < 1e-12 {
            return (self.crval1_deg, self.crval2_deg);
        }
        let c = rho.atan();
        let sin_dec = c.cos() * dec0.sin() + (dy_rad * c.sin() * dec0.cos()) / rho;
        let dec = sin_dec.clamp(-1.0, 1.0).asin();
        let ra = ra0
            + (dx_rad * c.sin())
                .atan2(rho * dec0.cos() * c.cos() - dy_rad * dec0.sin() * c.sin());
        (ra.to_degrees().rem_euclid(360.0), dec.to_degrees())
    }

    pub fn from_bytes(raw: &[u8]) -> Result<Self, String> {
        if raw.len() < 2880 || &raw[0..6] != b"SIMPLE" {
            return Err("Invalid FITS stream: missing 2880-byte header or SIMPLE keyword".to_string());
        }
        let mut headers = BTreeMap::new();
        let mut cursor = 0usize;
        let mut found_end = false;

        while cursor + 80 <= raw.len() {
            let card = String::from_utf8_lossy(&raw[cursor..cursor + 80]);
            let key = card[0..8].trim().to_string();
            cursor += 80;
            if key == "END" {
                found_end = true;
                break;
            }
            if card.len() >= 10 && &card[8..10] == "= " {
                let val_part = card[10..].split('/').next().unwrap_or("").trim();
                let clean = val_part.trim_matches('\'').trim().to_string();
                headers.insert(key, clean);
            }
        }
        if !found_end {
            return Err("Malformed FITS header: missing END card".to_string());
        }

        let rem = cursor % 2880;
        let data_offset = if rem == 0 { cursor } else { cursor + (2880 - rem) };
        let parse_i32 = |k: &str, d: i32| headers.get(k).and_then(|v| v.parse().ok()).unwrap_or(d);
        let parse_f64 = |k: &str, d: f64| headers.get(k).and_then(|v| v.parse().ok()).unwrap_or(d);

        let bitpix = parse_i32("BITPIX", -32);
        let naxis1 = parse_i32("NAXIS1", 0).max(0) as usize;
        let naxis2 = parse_i32("NAXIS2", 0).max(0) as usize;
        if naxis1 == 0 || naxis2 == 0 {
            return Err("FITS primary HDU has zero image dimensions".to_string());
        }

        let bscale = parse_f64("BSCALE", 1.0);
        let bzero = parse_f64("BZERO", 0.0);
        let bytes_per_px = (bitpix.unsigned_abs() as usize) / 8;
        let n_px = naxis1 * naxis2;
        let needed = data_offset + n_px * bytes_per_px;
        if raw.len() < needed {
            return Err(format!("Truncated FITS payload: expected {}, found {}", needed, raw.len()));
        }

        let payload = &raw[data_offset..needed];
        let mut pixels = Vec::with_capacity(n_px);
        for i in 0..n_px {
            let s = i * bytes_per_px;
            let raw_val = match bitpix {
                8 => payload[s] as f64,
                16 => i16::from_be_bytes([payload[s], payload[s + 1]]) as f64,
                32 => i32::from_be_bytes([payload[s], payload[s + 1], payload[s + 2], payload[s + 3]]) as f64,
                -32 => f32::from_be_bytes([payload[s], payload[s + 1], payload[s + 2], payload[s + 3]]) as f64,
                -64 => f64::from_be_bytes([
                    payload[s], payload[s + 1], payload[s + 2], payload[s + 3],
                    payload[s + 4], payload[s + 5], payload[s + 6], payload[s + 7],
                ]),
                other => return Err(format!("Unsupported FITS BITPIX={}", other)),
            };
            pixels.push(bzero + bscale * raw_val);
        }

        Ok(Self {
            width: naxis1,
            height: naxis2,
            bitpix,
            bscale,
            bzero,
            object_name: headers.get("OBJECT").cloned().unwrap_or_else(|| "JWST-DEEP-FIELD".to_string()),
            telescope: headers.get("TELESCOP").cloned().unwrap_or_else(|| "JWST/NIRCam".to_string()),
            crpix1: parse_f64("CRPIX1", (naxis1 as f64) * 0.5),
            crpix2: parse_f64("CRPIX2", (naxis2 as f64) * 0.5),
            crval1_deg: parse_f64("CRVAL1", 53.082_94),
            crval2_deg: parse_f64("CRVAL2", -27.855_63),
            cdelt1_deg: parse_f64("CDELT1", -8.611e-6),
            cdelt2_deg: parse_f64("CDELT2", 8.611e-6),
            headers,
            pixels,
        })
    }

    pub fn to_fits_f32_bytes(&self) -> Vec<u8> {
        let mut cards: Vec<String> = Vec::new();
        let push_card = |cards: &mut Vec<String>, key: &str, val: &str, comment: &str| {
            let line = format!("{:<8}= {:>20} / {}", key, val, comment);
            cards.push(format!("{:<80}", &line[..line.len().min(80)]));
        };
        let push_str = |cards: &mut Vec<String>, key: &str, val: &str, comment: &str| {
            let quoted = format!("'{}'", val);
            let line = format!("{:<8}= {:<20} / {}", key, quoted, comment);
            cards.push(format!("{:<80}", &line[..line.len().min(80)]));
        };

        push_card(&mut cards, "SIMPLE", "T", "Standard FITS format (CosmoForge Studio)");
        push_card(&mut cards, "BITPIX", "-32", "IEEE-754 32-bit big-endian float");
        push_card(&mut cards, "NAXIS", "2", "2D astronomical image plane");
        push_card(&mut cards, "NAXIS1", &self.width.to_string(), "Width in pixels");
        push_card(&mut cards, "NAXIS2", &self.height.to_string(), "Height in pixels");
        push_str(&mut cards, "OBJECT", &self.object_name, "Target designation");
        push_str(&mut cards, "TELESCOP", &self.telescope, "Observatory / Mission");
        push_str(&mut cards, "CTYPE1", "RA---TAN", "Gnomonic tangent plane RA");
        push_str(&mut cards, "CTYPE2", "DEC--TAN", "Gnomonic tangent plane Dec");
        push_card(&mut cards, "CRPIX1", &format!("{:.4}", self.crpix1), "Reference pixel X");
        push_card(&mut cards, "CRPIX2", &format!("{:.4}", self.crpix2), "Reference pixel Y");
        push_card(&mut cards, "CRVAL1", &format!("{:.6}", self.crval1_deg), "RA at reference (deg)");
        push_card(&mut cards, "CRVAL2", &format!("{:.6}", self.crval2_deg), "Dec at reference (deg)");
        push_card(&mut cards, "CDELT1", &format!("{:.8E}", self.cdelt1_deg), "deg / px");
        push_card(&mut cards, "CDELT2", &format!("{:.8E}", self.cdelt2_deg), "deg / px");
        cards.push(format!("{:<80}", "END"));

        let mut out = Vec::new();
        for c in &cards {
            out.extend_from_slice(c.as_bytes());
        }
        while out.len() % 2880 != 0 {
            out.push(b' ');
        }
        for &px in &self.pixels {
            out.extend_from_slice(&(px as f32).to_be_bytes());
        }
        while out.len() % 2880 != 0 {
            out.push(0u8);
        }
        out
    }

    pub fn synthetic_jades_f200w_stamp(size: usize) -> Self {
        let n = size.clamp(32, 256);
        let cx = (n as f64) * 0.5;
        let cy = (n as f64) * 0.5;
        let mut pixels = vec![0.0; n * n];
        for y in 0..n {
            for x in 0..n {
                let dx = (x as f64) - cx;
                let dy = (y as f64) - cy;
                let r2_main = (dx * dx * 0.85 + dy * dy * 1.25) / (2.0 * 2.55 * 2.55);
                let main_src = 42.0 * (-r2_main).exp();
                let r2_fg = ((dx + 11.0).powi(2) + (dy - 9.5).powi(2)) / (2.0 * 3.8 * 3.8);
                let fg_src = 95.0 * (-r2_fg).exp();
                let sky_bg = 5.2 + (((x * 73 + y * 139) % 29) as f64 - 14.0) * 0.08;
                pixels[y * n + x] = (sky_bg + main_src + fg_src).max(0.0);
            }
        }
        Self {
            width: n,
            height: n,
            bitpix: -32,
            bscale: 1.0,
            bzero: 0.0,
            object_name: "JADES-GS-z14-0".to_string(),
            telescope: "JWST/NIRCam-F200W".to_string(),
            crpix1: cx + 1.0,
            crpix2: cy + 1.0,
            crval1_deg: 53.082_938,
            crval2_deg: -27.855_631,
            cdelt1_deg: -8.611_111e-6,
            cdelt2_deg: 8.611_111e-6,
            headers: BTreeMap::new(),
            pixels,
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AperturePhotometryResult {
    pub center_x: f64,
    pub center_y: f64,
    pub ra_deg: f64,
    pub dec_deg: f64,
    pub aperture_pixels: usize,
    pub median_sky_per_px: f64,
    pub net_source_flux: f64,
    pub snr: f64,
    pub ab_magnitude: f64,
}

pub fn measure_aperture_photometry(
    img: &FitsImage2D,
    cx: f64,
    cy: f64,
    r_ap: f64,
    r_in: f64,
    r_out: f64,
    zeropoint_ab: f64,
) -> AperturePhotometryResult {
    let mut ap_vals = Vec::new();
    let mut sky_vals = Vec::new();
    for y in 0..img.height {
        for x in 0..img.width {
            let r = ((x as f64) - cx).hypot((y as f64) - cy);
            let v = img.pixels[y * img.width + x];
            if r <= r_ap {
                ap_vals.push(v);
            } else if r >= r_in && r <= r_out {
                sky_vals.push(v);
            }
        }
    }
    sky_vals.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let median_sky = if sky_vals.is_empty() { 0.0 } else { sky_vals[sky_vals.len() / 2] };
    let n_ap = ap_vals.len().max(1);
    let raw_sum: f64 = ap_vals.iter().sum();
    let net_flux = raw_sum - (n_ap as f64) * median_sky;
    let total_var = net_flux.max(0.0) + (n_ap as f64) * (median_sky.abs() + 1.96);
    let snr = if total_var > 0.0 { net_flux / total_var.sqrt() } else { 0.0 };
    let ab_magnitude = if net_flux > 1e-9 { zeropoint_ab - 2.5 * net_flux.log10() } else { 99.0 };
    let (ra_deg, dec_deg) = img.pixel_to_radec(cx, cy);

    AperturePhotometryResult {
        center_x: cx,
        center_y: cy,
        ra_deg,
        dec_deg,
        aperture_pixels: ap_vals.len(),
        median_sky_per_px: median_sky,
        net_source_flux: net_flux,
        snr,
        ab_magnitude,
    }
}
