//! TOML/JSON configuration parsing and normalization endpoint (`POST /api/config/parse`).
//!
//! Uses `astrosat_core::toml_lite` so UI config imports share 100% identical TOML semantics
//! and `AppConfig` schema validation with `astrosat --config`.

use astrosat_core::{parse_toml_to_json, to_canonical_toml, AppConfig};
use serde::{Deserialize, Serialize};
use serde_json::Value;
use tiny_http::Request;

use crate::http_util::{read_json_body, ApiError, ApiResult};

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct ConfigParseRequest {
    toml: Option<String>,
    content: Option<String>,
    format: Option<String>,
}

#[derive(Debug, Clone, Serialize)]
pub struct ConfigParseResponse {
    pub config: AppConfig,
    pub sections: Vec<String>,
    pub canonical_toml: String,
}

/// Handle `POST /api/config/parse` (requires `application/json`).
pub fn handle_config_parse(req: &mut Request) -> ApiResult<ConfigParseResponse> {
    let parsed: ConfigParseRequest = read_json_body(req)?;
    let val: Value = match (parsed.toml, parsed.content) {
        (Some(_), Some(_)) => {
            return Err(ApiError::bad_request(
                "provide either 'toml' or 'content', not both",
            ));
        }
        (Some(s), None) => {
            if let Some(ref f) = parsed.format {
                if !f.trim().eq_ignore_ascii_case("toml") {
                    return Err(ApiError::bad_request(format!(
                        "field 'toml' cannot be combined with format '{}'",
                        f.trim()
                    )));
                }
            }
            parse_toml_to_json(&s)
                .map_err(|e| ApiError::bad_request(format!("invalid TOML config: {e}")))?
        }
        (None, Some(s)) => {
            let fmt = parsed
                .format
                .as_deref()
                .unwrap_or("toml")
                .trim()
                .to_ascii_lowercase();
            match fmt.as_str() {
                "toml" => parse_toml_to_json(&s)
                    .map_err(|e| ApiError::bad_request(format!("invalid TOML config: {e}")))?,
                "json" => {
                    serde_json::from_str::<Value>(s.strip_prefix('\u{FEFF}').unwrap_or(&s))
                        .map_err(|e| ApiError::bad_request(format!("invalid JSON config: {e}")))?
                }
                "auto" => {
                    let s_clean = s.strip_prefix('\u{FEFF}').unwrap_or(&s);
                    if s_clean.trim_start().starts_with('{') {
                        serde_json::from_str::<Value>(s_clean).map_err(|e| {
                            ApiError::bad_request(format!("invalid JSON config: {e}"))
                        })?
                    } else {
                        parse_toml_to_json(s_clean).map_err(|e| {
                            ApiError::bad_request(format!("invalid TOML config: {e}"))
                        })?
                    }
                }
                other => {
                    return Err(ApiError::bad_request(format!(
                        "unsupported config format '{other}' (expected 'toml' or 'json')"
                    )));
                }
            }
        }
        (None, None) => {
            return Err(ApiError::bad_request(
                "missing 'toml' or 'content' field in request body",
            ));
        }
    };

    let Some(map) = val.as_object() else {
        return Err(ApiError::bad_request("config root must be a table/object"));
    };

    let mut sections = Vec::new();
    for name in ["czti", "laxpc", "bary", "timing", "ui"] {
        if map.contains_key(name) {
            sections.push(name.to_string());
        }
    }

    let cfg: AppConfig = serde_json::from_value(val)
        .map_err(|e| ApiError::bad_request(format!("config schema error: {e}")))?;

    cfg.validate()
        .map_err(|e| ApiError::bad_request(format!("config validation error: {e}")))?;

    let canonical_toml = to_canonical_toml(&cfg);

    Ok(ConfigParseResponse {
        config: cfg,
        sections,
        canonical_toml,
    })
}
