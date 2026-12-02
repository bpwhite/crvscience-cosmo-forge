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
//! Local SQLite WAL persistence (`Slots 1..4`, `fits_tap_cache`) and publication CSV / SVG / JSON exporters.

use crate::models::WorksetState;
use rusqlite::{params, Connection};
use std::path::Path;

pub struct WorkstationDb {
    conn: Connection,
}

impl WorkstationDb {
    pub fn open_or_memory(db_path: Option<&Path>) -> Result<Self, String> {
        let conn = match db_path {
            Some(p) => Connection::open(p).map_err(|e| format!("SQLite open error: {}", e))?,
            None => Connection::open_in_memory().map_err(|e| format!("SQLite memory error: {}", e))?,
        };
        conn.execute_batch(
            "PRAGMA journal_mode = WAL;
             PRAGMA synchronous = NORMAL;
             CREATE TABLE IF NOT EXISTS workset_slots (
                 slot_id INTEGER PRIMARY KEY CHECK (slot_id BETWEEN 1 AND 4),
                 workset_name TEXT NOT NULL,
                 sha256_digest TEXT NOT NULL,
                 json_payload TEXT NOT NULL,
                 updated_utc TEXT DEFAULT CURRENT_TIMESTAMP
             );
             CREATE TABLE IF NOT EXISTS fits_tap_cache (
                 cache_key TEXT PRIMARY KEY,
                 endpoint TEXT NOT NULL,
                 payload TEXT NOT NULL,
                 cached_utc TEXT DEFAULT CURRENT_TIMESTAMP
             );",
        )
        .map_err(|e| format!("SQLite schema init error: {}", e))?;

        Ok(Self { conn })
    }

    pub fn save_slot(&self, slot: u8, state: &mut WorksetState) -> Result<(), String> {
        let slot_clamped = slot.clamp(1, 4);
        state.refresh_digest();
        let json = serde_json::to_string_pretty(state).map_err(|e| e.to_string())?;
        self.conn
            .execute(
                "INSERT INTO workset_slots (slot_id, workset_name, sha256_digest, json_payload, updated_utc)
                 VALUES (?1, ?2, ?3, ?4, CURRENT_TIMESTAMP)
                 ON CONFLICT(slot_id) DO UPDATE SET
                     workset_name = excluded.workset_name,
                     sha256_digest = excluded.sha256_digest,
                     json_payload = excluded.json_payload,
                     updated_utc = CURRENT_TIMESTAMP",
                params![slot_clamped, state.workset_name, state.sha256_digest, json],
            )
            .map_err(|e| format!("Save slot {} failed: {}", slot_clamped, e))?;
        Ok(())
    }

    pub fn load_slot(&self, slot: u8) -> Result<Option<WorksetState>, String> {
        let slot_clamped = slot.clamp(1, 4);
        let mut stmt = self
            .conn
            .prepare("SELECT json_payload FROM workset_slots WHERE slot_id = ?1")
            .map_err(|e| e.to_string())?;
        let mut rows = stmt.query(params![slot_clamped]).map_err(|e| e.to_string())?;
        if let Some(row) = rows.next().map_err(|e| e.to_string())? {
            let raw: String = row.get(0).map_err(|e| e.to_string())?;
            let ws: WorksetState = serde_json::from_str(&raw).map_err(|e| e.to_string())?;
            Ok(Some(ws))
        } else {
            Ok(None)
        }
    }

    pub fn cache_tap_payload(&self, key: &str, endpoint: &str, payload: &str) -> Result<(), String> {
        self.conn
            .execute(
                "INSERT INTO fits_tap_cache (cache_key, endpoint, payload, cached_utc)
                 VALUES (?1, ?2, ?3, CURRENT_TIMESTAMP)
                 ON CONFLICT(cache_key) DO UPDATE SET
                     payload = excluded.payload,
                     cached_utc = CURRENT_TIMESTAMP",
                params![key, endpoint, payload],
            )
            .map_err(|e| e.to_string())?;
        Ok(())
    }
}

pub fn export_series_svg(title: &str, x_label: &str, y_label: &str, pts: &[(f64, f64)]) -> String {
    if pts.is_empty() {
        return "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"640\" height=\"360\"/>".to_string();
    }
    let min_x = pts.iter().map(|p| p.0).fold(f64::INFINITY, f64::min);
    let max_x = pts.iter().map(|p| p.0).fold(f64::NEG_INFINITY, f64::max);
    let min_y = pts.iter().map(|p| p.1).fold(f64::INFINITY, f64::min);
    let max_y = pts.iter().map(|p| p.1).fold(f64::NEG_INFINITY, f64::max);
    let dx = (max_x - min_x).abs().max(1e-9);
    let dy = (max_y - min_y).abs().max(1e-9);

    let mut poly = String::new();
    for (x, y) in pts {
        let sx = 70.0 + ((x - min_x) / dx) * 680.0;
        let sy = 370.0 - ((y - min_y) / dy) * 300.0;
        poly.push_str(&format!("{:.2},{:.2} ", sx, sy));
    }

    format!(
        r##"<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 800 440">
  <rect width="800" height="440" fill="#090d16"/>
  <rect x="70" y="70" width="680" height="300" fill="#0f172a" stroke="#334155" stroke-width="1.2"/>
  <text x="410" y="38" fill="#f8fafc" font-family="sans-serif" font-size="16" font-weight="bold" text-anchor="middle">{title}</text>
  <text x="410" y="415" fill="#94a3b8" font-family="sans-serif" font-size="13" text-anchor="middle">{x_label}</text>
  <text x="24" y="220" fill="#94a3b8" font-family="sans-serif" font-size="13" text-anchor="middle" transform="rotate(-90 24 220)">{y_label}</text>
  <polyline fill="none" stroke="#38bdf8" stroke-width="2.4" points="{poly}"/>
</svg>"##
    )
}
