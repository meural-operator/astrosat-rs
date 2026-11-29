//! Lightweight, multi-threaded `tiny_http` server and REST router for `astrosat-ui`.

use std::collections::hash_map::RandomState;
use std::hash::{BuildHasher, Hasher};
use std::net::{IpAddr, SocketAddr};
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, OnceLock};
use std::thread::JoinHandle;
use std::time::{Duration, SystemTime, UNIX_EPOCH};

use anyhow::{anyhow, bail, Result};
use tiny_http::{Method, Request, Response, Server, StatusCode};

use crate::browse::{
    detect_presets_with_allowed, handle_browse, handle_health_with_presets, WorkspacePresets,
};
use crate::config_api::handle_config_parse;
use crate::fits_api::{handle_inspect, handle_validate};
use crate::http_util::{
    json_error, json_ok, json_status, json_unauthorized, parse_url, read_json_body,
    require_json_content_type, static_response, ApiError, ApiResult,
};
use crate::jobs::{build_cli_preview, JobManager, PipelineJobRequest};
use crate::pulse::{
    handle_pulse_multiband, handle_pulse_search, MultibandRequest, PulseSearchRequest,
};
use crate::science::{handle_image, handle_lightcurve, handle_spectrum};
use crate::{UiConfig, UiServerOptions};

const ASSET_INDEX_HTML: &str = include_str!("../assets/index.html");
const ASSET_STYLES_CSS: &str = include_str!("../assets/styles.css");
const ASSET_CHARTS_JS: &str = include_str!("../assets/charts.js");
const ASSET_APP_JS: &str = include_str!("../assets/app.js");
const ASSET_STUDIO_INDEX_HTML: &str = include_str!("../assets/studio/index.html");
const ASSET_STUDIO_CSS: &str = include_str!("../assets/studio/studio.css");
const ASSET_STUDIO_JS: &str = include_str!("../assets/studio/studio.js");

/// Return `true` if `host` refers to a local loopback interface (`localhost`, `127.0.0.0/8`, `::1`).
pub fn is_loopback_host(host: &str) -> bool {
    let trimmed = host.trim();
    let unbracketed = trimmed
        .strip_prefix('[')
        .and_then(|s| s.strip_suffix(']'))
        .unwrap_or(trimmed);
    unbracketed.eq_ignore_ascii_case("localhost")
        || unbracketed
            .parse::<IpAddr>()
            .is_ok_and(|ip| ip.is_loopback())
}

struct AppState {
    data_dir: PathBuf,
    allowed_dirs: Vec<PathBuf>,
    cwd: PathBuf,
    threads: usize,
    auth_token: Option<String>,
    bind_host: String,
    bound_addr: SocketAddr,
    presets: OnceLock<WorkspacePresets>,
    jobs: Arc<JobManager>,
}

impl AppState {
    fn get_presets(&self) -> &WorkspacePresets {
        self.presets.get_or_init(|| {
            detect_presets_with_allowed(&self.data_dir, &self.cwd, &self.allowed_dirs)
        })
    }
}

/// Running background HTTP server handle (primarily for integration tests and embedded callers).
pub struct UiServer {
    addr: SocketAddr,
    data_dir: PathBuf,
    allowed_dirs: Vec<PathBuf>,
    threads: usize,
    auth_token: Option<String>,
    shutdown: Arc<AtomicBool>,
    server: Arc<Server>,
    workers: Vec<JoinHandle<()>>,
}

impl UiServer {
    /// Start the HTTP server with default [`UiServerOptions`] and return immediately with its bound address.
    pub fn spawn(cfg: UiConfig) -> Result<Self> {
        Self::spawn_with_options(cfg, UiServerOptions::default())
    }

    /// Start the HTTP server with explicit security and path-containment options.
    pub fn spawn_with_options(cfg: UiConfig, opts: UiServerOptions) -> Result<Self> {
        let threads = configure_threads(cfg.threads);
        let data_dir = resolve_initial_data_dir(&cfg.data_dir);
        let allowed_dirs = resolve_allowed_dirs(&opts.allowed_dirs)?;
        let explicit_token = match opts.auth_token {
            Some(raw) => {
                let trimmed = raw.trim().to_string();
                if trimmed.is_empty() {
                    bail!("auth_token cannot be empty");
                }
                Some(trimmed)
            }
            None => None,
        };

        let cwd = std::env::current_dir().unwrap_or_else(|_| data_dir.clone());
        let host_trimmed = cfg.host.trim();
        let bind_host_formatted = if host_trimmed.contains(':') && !host_trimmed.starts_with('[') {
            format!("[{host_trimmed}]")
        } else {
            host_trimmed.to_string()
        };
        let bind_addr = format!("{bind_host_formatted}:{}", cfg.port);
        let server = Server::http(&bind_addr)
            .map_err(|e| anyhow!("failed to bind astrosat-ui server on {bind_addr}: {e}"))?;
        let addr = server
            .server_addr()
            .to_ip()
            .ok_or_else(|| anyhow!("server did not bind to an IP socket address"))?;

        let non_loopback = !is_loopback_host(host_trimmed) || !addr.ip().is_loopback();
        let (auth_token, auto_generated) = match explicit_token {
            Some(tok) => (Some(tok), false),
            None if non_loopback => (Some(generate_bearer_token()), true),
            None => (None, false),
        };

        if non_loopback {
            tracing::warn!(
                host = %cfg.host,
                bound_addr = %addr,
                auto_generated,
                "Binding astrosat-ui to non-loopback address without TLS; Bearer authentication is active on all /api/* endpoints"
            );
            eprintln!(
                "WARNING: Binding astrosat-ui to non-loopback address {} ({}) without TLS!",
                cfg.host, addr
            );
            if auto_generated {
                if let Some(ref tok) = auth_token {
                    eprintln!("WARNING: Auto-generated 256-bit Bearer token: {tok}");
                    eprintln!(
                        "WARNING: Open Studio with /#token={tok} or send Authorization: Bearer {tok}"
                    );
                }
            } else {
                eprintln!("WARNING: Bearer token authentication is enforced on all /api/* routes.");
            }
        }

        let server = Arc::new(server);
        let shutdown = Arc::new(AtomicBool::new(false));
        let state = Arc::new(AppState {
            data_dir: data_dir.clone(),
            allowed_dirs: allowed_dirs.clone(),
            cwd,
            threads,
            auth_token: auth_token.clone(),
            bind_host: host_trimmed.to_string(),
            bound_addr: addr,
            presets: OnceLock::new(),
            jobs: Arc::new(JobManager::new()),
        });

        // Pre-warm workspace presets asynchronously right after socket bind so startup stays
        // sub-50ms while `/api/health` serves cached results in < 1 ms.
        {
            let st_warm = Arc::clone(&state);
            let _ = std::thread::Builder::new()
                .name("astrosat-ui-presets".into())
                .spawn(move || {
                    let _ = st_warm.get_presets();
                });
        }

        // Use a modest HTTP worker pool so concurrent API requests (e.g. job polling + plotting)
        // never head-of-line block each other.
        let num_workers = std::thread::available_parallelism()
            .map(|n| n.get().clamp(4, 8))
            .unwrap_or(4);
        let mut workers = Vec::with_capacity(num_workers);
        for w in 0..num_workers {
            let srv = Arc::clone(&server);
            let sd = Arc::clone(&shutdown);
            let st = Arc::clone(&state);
            let handle = std::thread::Builder::new()
                .name(format!("astrosat-ui-http-{w}"))
                .spawn(move || worker_loop(srv, sd, st))
                .map_err(|e| anyhow!("failed to spawn HTTP worker thread {w}: {e}"))?;
            workers.push(handle);
        }

        Ok(Self {
            addr,
            data_dir,
            allowed_dirs,
            threads,
            auth_token,
            shutdown,
            server,
            workers,
        })
    }

    pub fn addr(&self) -> SocketAddr {
        self.addr
    }

    pub fn auth_token(&self) -> Option<&str> {
        self.auth_token.as_deref()
    }

    pub fn allowed_dirs(&self) -> &[PathBuf] {
        &self.allowed_dirs
    }

    /// Gracefully shut down the server and join worker threads.
    pub fn stop(mut self) {
        self.shutdown.store(true, Ordering::SeqCst);
        self.server.unblock();
        for w in self.workers.drain(..) {
            let _ = w.join();
        }
    }
}

impl Drop for UiServer {
    fn drop(&mut self) {
        self.shutdown.store(true, Ordering::SeqCst);
        self.server.unblock();
        for w in self.workers.drain(..) {
            let _ = w.join();
        }
    }
}

/// Start the local AstroSat web UI server with default [`UiServerOptions`] and block until interrupted.
pub fn serve(cfg: UiConfig) -> Result<()> {
    serve_with_options(cfg, UiServerOptions::default())
}

/// Start the AstroSat web UI server with explicit [`UiServerOptions`] and block until interrupted.
pub fn serve_with_options(cfg: UiConfig, opts: UiServerOptions) -> Result<()> {
    let open_browser = cfg.open_browser;
    let display_host = match cfg.host.trim() {
        "0.0.0.0" => "127.0.0.1".to_string(),
        "::" | "[::]" => "::1".to_string(),
        other => other.to_string(),
    };
    let display_host_url = if display_host.contains(':') && !display_host.starts_with('[') {
        format!("[{display_host}]")
    } else {
        display_host
    };

    let handle = UiServer::spawn_with_options(cfg, opts)?;
    let url = format!("http://{display_host_url}:{}", handle.addr().port());
    eprintln!(
        "astrosat ui listening on {url} (data_dir={}, threads={})",
        handle.data_dir.display(),
        handle.threads
    );
    eprintln!("Press Ctrl+C to stop.");

    if open_browser {
        try_open_browser(&url);
    }

    // Wait on workers indefinitely (until process receives SIGINT/SIGTERM).
    for w in handle.workers.iter() {
        let _ = w.thread().id();
    }
    loop {
        std::thread::sleep(Duration::from_secs(3600));
    }
}

fn configure_threads(req: Option<usize>) -> usize {
    if let Some(n) = req.filter(|&x| x > 0) {
        let _ = rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build_global();
        return n;
    }
    // Avoid eagerly spawning the global Rayon pool at HTTP server startup;
    // Rayon initializes lazily on the first parallel compute request.
    std::thread::available_parallelism()
        .map(|n| n.get())
        .unwrap_or(1)
}

fn resolve_initial_data_dir(dir: &Path) -> PathBuf {
    if dir.as_os_str().is_empty() {
        std::env::current_dir().unwrap_or_else(|_| PathBuf::from("."))
    } else {
        std::fs::canonicalize(dir).unwrap_or_else(|_| dir.to_path_buf())
    }
}

fn resolve_allowed_dirs(raw_dirs: &[PathBuf]) -> Result<Vec<PathBuf>> {
    let mut out = Vec::new();
    for raw in raw_dirs {
        if raw.as_os_str().is_empty() {
            continue;
        }
        let canon = std::fs::canonicalize(raw)
            .map_err(|e| anyhow!("invalid allowed_dir '{}': {e}", raw.display()))?;
        if !canon.is_dir() {
            bail!("allowed_dir '{}' is not a directory", canon.display());
        }
        if !out.contains(&canon) {
            out.push(canon);
        }
    }
    Ok(out)
}

fn generate_bearer_token() -> String {
    let mut bytes = [0u8; 32];
    if !fill_os_random(&mut bytes) {
        fill_fallback_random(&mut bytes);
    }
    let mut hex = String::with_capacity(64);
    for b in bytes {
        use std::fmt::Write as _;
        let _ = write!(&mut hex, "{b:02x}");
    }
    hex
}

#[cfg(unix)]
fn fill_os_random(buf: &mut [u8]) -> bool {
    use std::io::Read;
    let Ok(mut f) = std::fs::File::open("/dev/urandom") else {
        return false;
    };
    f.read_exact(buf).is_ok()
}

#[cfg(windows)]
fn fill_os_random(buf: &mut [u8]) -> bool {
    #[link(name = "bcrypt")]
    extern "system" {
        fn BCryptGenRandom(
            h_algorithm: *mut core::ffi::c_void,
            pb_buffer: *mut u8,
            cb_buffer: u32,
            dw_flags: u32,
        ) -> i32;
    }
    const BCRYPT_USE_SYSTEM_PREFERRED_RNG: u32 = 0x0000_0002;
    // SAFETY: `buf` is a valid mutable slice with length <= u32::MAX.
    let status = unsafe {
        BCryptGenRandom(
            std::ptr::null_mut(),
            buf.as_mut_ptr(),
            buf.len() as u32,
            BCRYPT_USE_SYSTEM_PREFERRED_RNG,
        )
    };
    status >= 0
}

#[cfg(not(any(unix, windows)))]
fn fill_os_random(_buf: &mut [u8]) -> bool {
    false
}

fn fill_fallback_random(buf: &mut [u8]) {
    let pid = std::process::id() as u64;
    let now_ns = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map(|d| d.as_nanos() as u64)
        .unwrap_or(0);
    let stack_addr = (&pid as *const u64) as usize as u64;
    let mut seed = now_ns ^ pid.rotate_left(17) ^ stack_addr.rotate_left(31);
    for chunk in buf.chunks_mut(8) {
        let h = RandomState::new().build_hasher().finish();
        seed ^= h.wrapping_add(0x9E37_79B9_7F4A_7C15);
        // SplitMix64 diffusion
        let mut z = seed;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^= z >> 31;
        let bytes = z.to_le_bytes();
        for (dst, &src) in chunk.iter_mut().zip(bytes.iter()) {
            *dst = src;
        }
    }
}

fn constant_time_eq(a: &[u8], b: &[u8]) -> bool {
    let max_len = a.len().max(b.len());
    let mut diff: u8 = u8::from(a.len() != b.len());
    for i in 0..max_len {
        let ba = a.get(i).copied().unwrap_or(0);
        let bb = b.get(i).copied().unwrap_or(0);
        diff |= ba ^ bb;
    }
    diff == 0
}

fn enforce_bearer_auth(
    req: &Request,
    expected: &str,
) -> Result<(), Response<std::io::Cursor<Vec<u8>>>> {
    let mut auths = req
        .headers()
        .iter()
        .filter(|h| h.field.equiv("Authorization"));
    let Some(first) = auths.next() else {
        return Err(json_unauthorized("missing Authorization: Bearer token"));
    };
    if auths.next().is_some() {
        return Err(json_unauthorized(
            "multiple Authorization headers are not allowed",
        ));
    }
    let val = first.value.as_str().trim();
    if val.len() < 7 || !val[..7].eq_ignore_ascii_case("bearer ") {
        return Err(json_unauthorized(
            "Authorization header must use Bearer scheme",
        ));
    }
    let provided = val[7..].trim();
    if provided.is_empty() || !constant_time_eq(provided.as_bytes(), expected.as_bytes()) {
        return Err(json_unauthorized("invalid bearer token"));
    }
    Ok(())
}

fn parse_authority(raw: &str) -> Option<(String, Option<u16>)> {
    let s = raw.trim();
    if s.is_empty() || s.contains('@') || s.contains('/') || s.contains('?') || s.contains('#') {
        return None;
    }
    if let Some(rest) = s.strip_prefix('[') {
        let end = rest.find(']')?;
        let host = &rest[..end];
        if host.is_empty() {
            return None;
        }
        let after = &rest[end + 1..];
        let port = if after.is_empty() {
            None
        } else {
            let p_str = after.strip_prefix(':')?;
            if p_str.is_empty() {
                return None;
            }
            Some(p_str.parse::<u16>().ok()?)
        };
        return Some((host.to_string(), port));
    }
    if let Some((host, p_str)) = s.split_once(':') {
        if host.is_empty() || p_str.is_empty() || p_str.contains(':') {
            return None;
        }
        let port = p_str.parse::<u16>().ok()?;
        Some((host.to_string(), Some(port)))
    } else {
        Some((s.to_string(), None))
    }
}

fn validate_host_header(
    req: &Request,
    bind_host: &str,
    bound_addr: SocketAddr,
) -> ApiResult<(String, Option<u16>)> {
    let mut hosts = req.headers().iter().filter(|h| h.field.equiv("Host"));
    let Some(first) = hosts.next() else {
        return Err(ApiError::forbidden("missing Host header"));
    };
    if hosts.next().is_some() {
        return Err(ApiError::forbidden("multiple Host headers are not allowed"));
    }
    let Some((host, port)) = parse_authority(first.value.as_str()) else {
        return Err(ApiError::forbidden("invalid Host header"));
    };
    if let Some(p) = port {
        if p != bound_addr.port() {
            return Err(ApiError::forbidden(format!(
                "Host port mismatch ({p} != {})",
                bound_addr.port()
            )));
        }
    }
    if bound_addr.ip().is_loopback() {
        if !is_loopback_host(&host) {
            return Err(ApiError::forbidden(format!(
                "forbidden Host '{host}' for loopback server"
            )));
        }
    } else if !bound_addr.ip().is_unspecified() {
        let bind_unbracketed = bind_host
            .trim()
            .strip_prefix('[')
            .and_then(|s| s.strip_suffix(']'))
            .unwrap_or(bind_host.trim());
        let matches_bind = host.eq_ignore_ascii_case(bind_unbracketed)
            || host.parse::<IpAddr>().ok() == Some(bound_addr.ip())
            || is_loopback_host(&host);
        if !matches_bind {
            return Err(ApiError::forbidden(format!("forbidden Host '{host}'")));
        }
    }
    Ok((host, port))
}

fn parse_origin_url(raw: &str) -> Option<(String, u16)> {
    let s = raw.trim();
    if s.eq_ignore_ascii_case("null") || s.is_empty() {
        return None;
    }
    let (default_port, rest) = if s.len() >= 7 && s[..7].eq_ignore_ascii_case("http://") {
        (80u16, &s[7..])
    } else if s.len() >= 8 && s[..8].eq_ignore_ascii_case("https://") {
        (443u16, &s[8..])
    } else {
        return None;
    };
    let authority = rest.split(['/', '?', '#']).next().unwrap_or("");
    let (host, port) = parse_authority(authority)?;
    Some((host, port.unwrap_or(default_port)))
}

fn validate_origin_header(
    req: &Request,
    host_auth: &(String, Option<u16>),
    bound_addr: SocketAddr,
) -> ApiResult<()> {
    let mut origins = req.headers().iter().filter(|h| h.field.equiv("Origin"));
    if let Some(first_orig) = origins.next() {
        if origins.next().is_some() {
            return Err(ApiError::forbidden(
                "multiple Origin headers are not allowed",
            ));
        }
        let Some((orig_host, orig_port)) = parse_origin_url(first_orig.value.as_str()) else {
            return Err(ApiError::forbidden("invalid or null Origin header"));
        };
        if !orig_host.eq_ignore_ascii_case(&host_auth.0) || orig_port != bound_addr.port() {
            return Err(ApiError::forbidden("cross-origin request blocked"));
        }
        return Ok(());
    }

    let mut referers = req.headers().iter().filter(|h| h.field.equiv("Referer"));
    if let Some(first_ref) = referers.next() {
        if referers.next().is_some() {
            return Err(ApiError::forbidden(
                "multiple Referer headers are not allowed",
            ));
        }
        let Some((ref_host, ref_port)) = parse_origin_url(first_ref.value.as_str()) else {
            return Err(ApiError::forbidden("invalid Referer header"));
        };
        if !ref_host.eq_ignore_ascii_case(&host_auth.0) || ref_port != bound_addr.port() {
            return Err(ApiError::forbidden("cross-origin Referer blocked"));
        }
    }
    Ok(())
}

fn worker_loop(server: Arc<Server>, shutdown: Arc<AtomicBool>, state: Arc<AppState>) {
    while !shutdown.load(Ordering::Relaxed) {
        match server.recv_timeout(Duration::from_millis(250)) {
            Ok(Some(req)) => handle_request_safe(req, &state),
            Ok(None) => continue,
            Err(_) => {
                if shutdown.load(Ordering::Relaxed) {
                    break;
                }
            }
        }
    }
}

fn handle_request_safe(mut req: Request, state: &AppState) {
    let resp = match catch_unwind(AssertUnwindSafe(|| route_request(&mut req, state))) {
        Ok(r) => r,
        Err(_) => json_error(&ApiError::internal(
            "internal server error: request handler panicked",
        )),
    };
    let _ = req.respond(resp);
}

fn route_request(req: &mut Request, state: &AppState) -> Response<std::io::Cursor<Vec<u8>>> {
    let method = req.method().clone();
    let (path, params) = parse_url(req.url());

    if method == Method::Options {
        return Response::from_data(Vec::new()).with_status_code(StatusCode(204));
    }

    let is_api_route = path.starts_with("/api/");
    if is_api_route {
        if let Some(expected_tok) = state.auth_token.as_deref() {
            if let Err(resp) = enforce_bearer_auth(req, expected_tok) {
                return resp;
            }
        }
        if method == Method::Post {
            let host_auth = match validate_host_header(req, &state.bind_host, state.bound_addr) {
                Ok(h) => h,
                Err(e) => return json_error(&e),
            };
            if let Err(e) = validate_origin_header(req, &host_auth, state.bound_addr) {
                return json_error(&e);
            }
            if let Err(e) = require_json_content_type(req) {
                return json_error(&e);
            }
        }
    }

    match (method, path.as_str()) {
        // Static embedded assets (100% offline, zero CDN)
        (Method::Get, "/" | "/index.html" | "/studio" | "/studio/" | "/studio/index.html") => {
            static_response("text/html; charset=utf-8", ASSET_STUDIO_INDEX_HTML)
        }
        (Method::Get, "/studio/studio.css") => {
            static_response("text/css; charset=utf-8", ASSET_STUDIO_CSS)
        }
        (Method::Get, "/studio/studio.js") => {
            static_response("application/javascript; charset=utf-8", ASSET_STUDIO_JS)
        }
        (Method::Get, "/classic" | "/classic/" | "/classic/index.html") => {
            static_response("text/html; charset=utf-8", ASSET_INDEX_HTML)
        }
        (Method::Get, "/styles.css" | "/classic/styles.css") => {
            static_response("text/css; charset=utf-8", ASSET_STYLES_CSS)
        }
        (Method::Get, "/charts.js" | "/classic/charts.js") => {
            static_response("application/javascript; charset=utf-8", ASSET_CHARTS_JS)
        }
        (Method::Get, "/app.js" | "/classic/app.js") => {
            static_response("application/javascript; charset=utf-8", ASSET_APP_JS)
        }
        (Method::Get, "/favicon.ico") => {
            Response::from_data(Vec::new()).with_status_code(StatusCode(204))
        }

        // Health & workspace browser
        (Method::Get, "/api/health") => {
            let h = handle_health_with_presets(
                &state.data_dir,
                &state.cwd,
                state.threads,
                state.get_presets().clone(),
            );
            json_ok(&h)
        }
        (Method::Get, "/api/browse") => {
            match handle_browse(&params, &state.data_dir, &state.allowed_dirs) {
                Ok(v) => json_ok(&v),
                Err(e) => json_error(&e),
            }
        }

        // FITS Inspector & Validator
        (Method::Get, "/api/inspect") => {
            match handle_inspect(&params, &state.data_dir, &state.allowed_dirs) {
                Ok(v) => json_ok(&v),
                Err(e) => json_error(&e),
            }
        }
        (Method::Get, "/api/validate") => {
            match handle_validate(&params, &state.data_dir, &state.allowed_dirs) {
                Ok(v) => json_ok(&v),
                Err(e) => json_error(&e),
            }
        }

        // Scientific data endpoints
        (Method::Get, "/api/lightcurve") => {
            match handle_lightcurve(&params, &state.data_dir, &state.allowed_dirs) {
                Ok(v) => json_ok(&v),
                Err(e) => json_error(&e),
            }
        }
        (Method::Get, "/api/spectrum") => {
            match handle_spectrum(&params, &state.data_dir, &state.allowed_dirs) {
                Ok(v) => json_ok(&v),
                Err(e) => json_error(&e),
            }
        }
        (Method::Get, "/api/image") => {
            match handle_image(&params, &state.data_dir, &state.allowed_dirs) {
                Ok(v) => json_ok(&v),
                Err(e) => json_error(&e),
            }
        }

        // Multi-band phase folding & pulse search
        (Method::Post, "/api/pulse/search") => match read_json_body::<PulseSearchRequest>(req) {
            Ok(body) => match handle_pulse_search(&body, &state.data_dir, &state.allowed_dirs) {
                Ok(v) => json_ok(&v),
                Err(e) => json_error(&e),
            },
            Err(e) => json_error(&e),
        },
        (Method::Post, "/api/pulse/multiband") => match read_json_body::<MultibandRequest>(req) {
            Ok(body) => match handle_pulse_multiband(&body, &state.data_dir, &state.allowed_dirs) {
                Ok(v) => json_ok(&v),
                Err(e) => json_error(&e),
            },
            Err(e) => json_error(&e),
        },

        // Config import/parse
        (Method::Post, "/api/config/parse") => match handle_config_parse(req) {
            Ok(v) => json_ok(&v),
            Err(e) => json_error(&e),
        },

        // Reproducible CLI/TOML preview & background job runner
        (Method::Post, "/api/cli-preview") => match read_json_body::<PipelineJobRequest>(req) {
            Ok(body) => match build_cli_preview(&body) {
                Ok(v) => json_ok(&v),
                Err(e) => json_error(&e),
            },
            Err(e) => json_error(&e),
        },
        (Method::Post, "/api/jobs/run") => match read_json_body::<PipelineJobRequest>(req) {
            Ok(body) => {
                match state
                    .jobs
                    .spawn_job(body, state.data_dir.clone(), &state.allowed_dirs)
                {
                    Ok(rec) => json_status(202, &rec),
                    Err(e) => json_error(&e),
                }
            }
            Err(e) => json_error(&e),
        },
        (Method::Get, "/api/jobs") => json_ok(&state.jobs.list()),
        (Method::Get, p) if p.starts_with("/api/jobs/") && p != "/api/jobs/run" => {
            let id = &p["/api/jobs/".len()..];
            if id.is_empty() || id.contains('/') {
                json_error(&ApiError::not_found("invalid job id"))
            } else if let Some(rec) = state.jobs.get(id) {
                json_ok(&rec)
            } else {
                json_error(&ApiError::not_found(format!("job '{id}' not found")))
            }
        }

        // Method mismatches on known API routes
        (_, p)
            if p.starts_with("/api/pulse/")
                || p == "/api/config/parse"
                || p == "/api/cli-preview"
                || p == "/api/jobs/run" =>
        {
            json_error(&ApiError::method_not_allowed(format!(
                "endpoint '{p}' requires POST"
            )))
        }
        (_, p) if p.starts_with("/api/") => {
            json_error(&ApiError::not_found(format!("unknown API route '{p}'")))
        }
        _ => json_error(&ApiError::not_found(format!("not found: '{path}'"))),
    }
}

fn try_open_browser(url: &str) {
    #[cfg(target_os = "macos")]
    let _ = std::process::Command::new("open").arg(url).spawn();

    #[cfg(target_os = "windows")]
    let _ = std::process::Command::new("cmd")
        .args(["/C", "start", "", url])
        .spawn();

    #[cfg(all(unix, not(target_os = "macos")))]
    {
        if std::env::var_os("DISPLAY").is_some() || std::env::var_os("WAYLAND_DISPLAY").is_some() {
            let _ = std::process::Command::new("xdg-open").arg(url).spawn();
        }
    }
}
