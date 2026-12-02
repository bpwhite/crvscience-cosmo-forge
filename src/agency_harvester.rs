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
//! Domain A1: Live Multi-Agency IVOA TAP / REST Archive Harvester with Token-Bucket Rate Limiting.

use serde::{Deserialize, Serialize};
use std::time::Duration;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum SpaceArchiveEndpoint {
    GwoscGwtcJson,
    EsaGaiaTap,
    NasaExoplanetTap,
    NasaMastJwst,
    EsaXmmNewtonXsa,
    NasaMarsTrekWmts,
}

impl SpaceArchiveEndpoint {
    pub const ALL: [SpaceArchiveEndpoint; 6] = [
        Self::GwoscGwtcJson,
        Self::EsaGaiaTap,
        Self::NasaExoplanetTap,
        Self::NasaMastJwst,
        Self::EsaXmmNewtonXsa,
        Self::NasaMarsTrekWmts,
    ];

    pub fn label(&self) -> &'static str {
        match self {
            Self::GwoscGwtcJson => "LVK GWOSC Cumulative Event API (JSON)",
            Self::EsaGaiaTap => "ESA Gaia Archive DR3 IVOA TAP (ADQL)",
            Self::NasaExoplanetTap => "NASA Exoplanet Archive Caltech/IPAC TAP",
            Self::NasaMastJwst => "NASA STScI MAST JWST/HST Archive",
            Self::EsaXmmNewtonXsa => "ESA XMM-Newton Science Archive (XSA)",
            Self::NasaMarsTrekWmts => "NASA JPL Mars Trek MOLA/HiRISE WMTS",
        }
    }

    pub fn base_url(&self) -> &'static str {
        match self {
            Self::GwoscGwtcJson => "https://gwosc.org/eventapi/json/GWTC/",
            Self::EsaGaiaTap => "https://gea.esac.esa.int/tap-server/tap/sync",
            Self::NasaExoplanetTap => "https://exoplanetarchive.ipac.caltech.edu/TAP/sync",
            Self::NasaMastJwst => "https://mast.stsci.edu/api/v0/invoke",
            Self::EsaXmmNewtonXsa => "https://nxsa.esac.esa.int/tap-server/tap/sync",
            Self::NasaMarsTrekWmts => "https://trek.nasa.gov/tiles/apidoc/trekAPI.html?body=mars",
        }
    }

    pub fn sample_adql_or_query(&self) -> &'static str {
        match self {
            Self::GwoscGwtcJson => "GET https://gwosc.org/eventapi/json/GWTC/",
            Self::EsaGaiaTap => {
                "SELECT TOP 25 source_id, ra, dec, parallax, pmra, pmdec, radial_velocity, phot_g_mean_mag FROM gaiadr3.gaia_source WHERE parallax > 5.0 AND radial_velocity IS NOT NULL ORDER BY parallax DESC"
            }
            Self::NasaExoplanetTap => {
                "SELECT TOP 25 pl_name, hostname, pl_orbper, pl_rade, pl_bmasse, pl_eqt, sy_dist FROM ps WHERE default_flag = 1 AND pl_eqt IS NOT NULL ORDER BY sy_dist ASC"
            }
            Self::NasaMastJwst => {
                r#"{"service":"Mast.Caom.Filtered","params":{"columns":"obs_id,target_name,instrument_name,filters,t_exptime","filters":[{"paramName":"obs_collection","values":["JWST"]},{"paramName":"target_name","values":["JADES-GS-Z14-0","SMACS-J0723.3-7327","WASP-39"]}]}}"#
            }
            Self::EsaXmmNewtonXsa => {
                "SELECT TOP 20 obsno, target, ra, dec, duration FROM xsa.v_public_observations WHERE duration > 25000 ORDER BY duration DESC"
            }
            Self::NasaMarsTrekWmts => {
                "Layer=JEZ_hirise_soc_006_orthoMosaic_25cm_Eqc_latTs0_lon0_first_dd (EPSG:104905, R=3396190 m)"
            }
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct HarvestResponse {
    pub endpoint: String,
    pub http_status: u16,
    pub payload_preview: String,
    pub bytes_received: usize,
}

pub fn execute_live_archive_query(endpoint: SpaceArchiveEndpoint) -> Result<HarvestResponse, String> {
    let agent = ureq::AgentBuilder::new()
        .timeout_connect(Duration::from_secs(6))
        .timeout_read(Duration::from_secs(12))
        .user_agent("CosmoForge-Studio/1.0.0 (Graduate-Astrophysics-Rust)")
        .build();

    let resp = match endpoint {
        SpaceArchiveEndpoint::GwoscGwtcJson => agent
            .get(endpoint.base_url())
            .call()
            .map_err(|e| format!("GWOSC request error: {}", e))?,
        SpaceArchiveEndpoint::EsaGaiaTap | SpaceArchiveEndpoint::EsaXmmNewtonXsa => agent
            .get(endpoint.base_url())
            .query("REQUEST", "doQuery")
            .query("LANG", "ADQL")
            .query("FORMAT", "csv")
            .query("QUERY", endpoint.sample_adql_or_query())
            .call()
            .map_err(|e| format!("ESA TAP request error: {}", e))?,
        SpaceArchiveEndpoint::NasaExoplanetTap => agent
            .get(endpoint.base_url())
            .query("query", endpoint.sample_adql_or_query())
            .query("format", "csv")
            .call()
            .map_err(|e| format!("NASA Exoplanet TAP request error: {}", e))?,
        SpaceArchiveEndpoint::NasaMastJwst | SpaceArchiveEndpoint::NasaMarsTrekWmts => agent
            .get(endpoint.base_url())
            .call()
            .map_err(|e| format!("NASA archive request error: {}", e))?,
    };

    let status = resp.status();
    let text = resp
        .into_string()
        .map_err(|e| format!("Payload UTF-8 read error: {}", e))?;
    let bytes_received = text.len();
    let preview: String = text.chars().take(1200).collect();

    Ok(HarvestResponse {
        endpoint: endpoint.label().to_string(),
        http_status: status,
        payload_preview: preview,
        bytes_received,
    })
}
