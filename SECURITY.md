# Security Policy

## Supported Versions

| Version | Supported |
| :--- | :--- |
| `0.1.x` | Yes |

## AstroSat Studio (`astrosat ui`) Security Model

`astrosat ui` embeds a local HTTP server (`tiny_http`) designed primarily for single-user loopback workflows (`127.0.0.1`). It enforces the following defenses:

- **Canonical Path Containment**: File browsing, inspection, and pipeline reads are restricted to canonicalized paths inside `--data-dir` and any explicitly granted `--allow-dir <PATH>` roots; pipeline writes use canonicalized-ancestor containment and cross-platform system-path guards.
- **Authentication on Non-Loopback Bindings**: Binding `--host` to a non-loopback address automatically generates a 256-bit random Bearer token (or uses `--auth-token`) and logs a startup warning.
- **CSRF & Request Guards**: Mutating `POST` routes validate `Host`/`Origin` headers and require `Content-Type: application/json`.
- **Bounded Concurrency**: `JobManager` caps concurrent and retained background jobs to prevent resource exhaustion.
- **FITS Parsing Safety**: Untrusted FITS headers, `BINTABLE` heaps, `IMAGE` axes, `DETCHANS`, and `oversampling` parameters use checked arithmetic and explicit upper bounds.

## Reporting a Vulnerability

Please report security vulnerabilities privately via [GitHub Security Advisories](https://github.com/meural-operator/astrosat-rs/security/advisories/new) rather than opening a public issue. Include reproduction steps, affected version, and minimal sample inputs where possible.
