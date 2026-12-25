//! True non-blocking cancellable async HTTP SSE/NDJSON streaming.
//!
//! Uses async [`reqwest::Client`] on a Tokio [`tokio::runtime::Runtime`] coupled with a
//! `tokio::sync::watch` + `tokio::sync::Notify` cancellation bridge driven by an existing
//! `Arc<AtomicBool>` flag. Cancelling immediately drops the in-flight HTTP request or chunk-read
//! future and tears down the underlying TCP socket — even when a remote server accepts TCP and
//! stalls indefinitely before sending response headers (TTFB stall) or stalls mid-stream.

use std::future::{Future, poll_fn};
use std::net::{IpAddr, Ipv4Addr, Ipv6Addr, SocketAddr, ToSocketAddrs};
use std::pin::pin;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};
use std::task::Poll;
use std::time::{Duration, Instant};

use reqwest::dns::{Addrs, Name, Resolve, Resolving};
use reqwest::header::{CONTENT_TYPE, HeaderMap, HeaderName, HeaderValue};
use reqwest::redirect::Policy;
use serde::{Deserialize, Serialize};
use tokio::sync::{Notify, watch};

use crate::config::redact_secret;
use crate::error::AiError;

/// Maximum byte length allowed for any single SSE or NDJSON line (2 MiB).
pub const MAX_SSE_LINE_BYTES: usize = 2 * 1024 * 1024;

/// Maximum cumulative response body bytes accepted from a single SSE/NDJSON stream (32 MiB).
pub const MAX_TOTAL_STREAM_BYTES: usize = 32 * 1024 * 1024;

/// Maximum byte length read from a non-2xx HTTP error body before truncation (16 KiB).
pub const MAX_HTTP_ERROR_BODY_BYTES: usize = 16 * 1024;

/// Polling cadence bridging external `Arc<AtomicBool>` cancel flags into the async
/// `watch` + `Notify` channel (guarantees sub-50 ms cancellation wake-up).
const CANCEL_BRIDGE_POLL_INTERVAL: Duration = Duration::from_millis(2);

/// Graceful shutdown budget when dropping a dedicated single-thread Tokio runtime.
const RUNTIME_SHUTDOWN_TIMEOUT: Duration = Duration::from_millis(15);

/// Upper bound applied to `timeout` when computing a Tokio `Instant` deadline to prevent overflow.
const MAX_STREAM_TIMEOUT: Duration = Duration::from_secs(30 * 86_400);

/// Summary metadata returned after an async HTTP stream completes cleanly.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct AsyncStreamOutcome {
    /// HTTP status code returned by the server (2xx on success).
    pub status_code: u16,
    /// Total number of `\n`-delimited lines (and any non-empty trailing line) delivered to `on_line`.
    pub lines_delivered: usize,
    /// Total response body bytes received across all chunks.
    pub bytes_received: usize,
    /// Total wall-clock duration in milliseconds from request start to stream completion.
    pub elapsed_ms: u64,
    /// `true` when the server closed the body cleanly at EOF.
    pub completed_eof: bool,
}

/// Extracts the payload of an SSE `data:` line (trimming a single leading space per the SSE spec).
#[must_use]
pub fn parse_sse_data_line(line: &str) -> Option<&str> {
    let rest = line.strip_prefix("data:")?;
    Some(rest.strip_prefix(' ').unwrap_or(rest))
}

/// Sends an HTTP POST request with a JSON body and streams `\n`-delimited SSE or NDJSON lines
/// to `on_line` using a non-blocking async [`reqwest::Client`] on a Tokio runtime.
///
/// Cancellation semantics:
/// - Watches `cancel` via an async `tokio::sync::watch` + `tokio::sync::Notify` bridge.
/// - Flipping `cancel` to `true` drops the in-flight request or chunk future within `< 50 ms`
///   and closes the TCP socket immediately, even during an indefinite TTFB or mid-chunk stall.
///
/// Safety bounds:
/// - Enforces [`MAX_SSE_LINE_BYTES`] (`2 MiB`) per line before buffering beyond the limit.
/// - Enforces [`MAX_TOTAL_STREAM_BYTES`] (`32 MiB`) cumulative response bytes per stream.
/// - Bounds non-2xx error bodies to [`MAX_HTTP_ERROR_BODY_BYTES`] (`16 KiB`) and redacts
///   credential header/query secrets using [`redact_secret`].
/// - Enforces HTTPS for remote hosts, permitting plaintext `http://` strictly for loopback
///   addresses (`localhost`, `127.0.0.0/8`, `::1`), while rejecting embedded URL credentials,
///   unspecified/link-local metadata IPs, and HTTP redirects (`Policy::none()`).
pub fn post_json_stream_cancellable(
    url: &str,
    headers: &[(String, String)],
    body: &serde_json::Value,
    timeout: Duration,
    cancel: Arc<AtomicBool>,
    mut on_line: impl FnMut(&str) -> Result<(), AiError>,
) -> Result<AsyncStreamOutcome, AiError> {
    if cancel.load(Ordering::Acquire) {
        return Err(AiError::Cancelled);
    }

    let parsed_url = parse_and_validate_url(url)?;
    let secrets = extract_secrets(&parsed_url, headers);
    let header_map = build_header_map(headers)?;
    let body_bytes = serde_json::to_vec(body)?;

    // Avoid panicking if called synchronously from inside an existing Tokio runtime context.
    if tokio::runtime::Handle::try_current().is_ok() {
        return run_on_isolated_runtime_thread(
            parsed_url,
            header_map,
            body_bytes,
            secrets,
            timeout,
            cancel,
            on_line,
        );
    }

    let rt = build_stream_runtime()?;
    let result = rt.block_on(post_json_stream_inner(
        parsed_url,
        header_map,
        body_bytes,
        secrets,
        timeout,
        cancel,
        None,
        &mut on_line,
    ));
    rt.shutdown_timeout(RUNTIME_SHUTDOWN_TIMEOUT);
    result
}

/// Async entry point for callers already running inside a Tokio runtime.
///
/// Streams `\n`-delimited lines to `on_line` while racing both TTFB and every body chunk
/// against `cancel` (bridged through `watch` + `Notify`) and `timeout`.
pub async fn post_json_stream_async(
    url: &str,
    headers: &[(String, String)],
    body: &serde_json::Value,
    timeout: Duration,
    cancel: Arc<AtomicBool>,
    mut on_line: impl FnMut(&str) -> Result<(), AiError>,
) -> Result<AsyncStreamOutcome, AiError> {
    if cancel.load(Ordering::Acquire) {
        return Err(AiError::Cancelled);
    }

    let parsed_url = parse_and_validate_url(url)?;
    let secrets = extract_secrets(&parsed_url, headers);
    let header_map = build_header_map(headers)?;
    let body_bytes = serde_json::to_vec(body)?;

    post_json_stream_inner(
        parsed_url,
        header_map,
        body_bytes,
        secrets,
        timeout,
        cancel,
        None,
        &mut on_line,
    )
    .await
}

fn build_stream_runtime() -> Result<tokio::runtime::Runtime, AiError> {
    tokio::runtime::Builder::new_current_thread()
        .enable_all()
        .build()
        .map_err(|e| AiError::Http(format!("failed to initialize async stream runtime: {e}")))
}

/// Bridge message sent from the isolated helper thread when `post_json_stream_cancellable`
/// is invoked from within an already-active Tokio runtime.
#[derive(Debug)]
enum ThreadStreamEvent {
    Line(String),
    Done(Result<AsyncStreamOutcome, AiError>),
}

fn run_on_isolated_runtime_thread(
    parsed_url: reqwest::Url,
    header_map: HeaderMap,
    body_bytes: Vec<u8>,
    secrets: Vec<String>,
    timeout: Duration,
    cancel: Arc<AtomicBool>,
    mut on_line: impl FnMut(&str) -> Result<(), AiError>,
) -> Result<AsyncStreamOutcome, AiError> {
    let (tx, rx) = std::sync::mpsc::sync_channel::<ThreadStreamEvent>(64);
    let local_cancel = Arc::new(AtomicBool::new(false));
    let worker_cancel = Arc::clone(&cancel);
    let worker_local_cancel = Arc::clone(&local_cancel);

    let handle = std::thread::Builder::new()
        .name("bondsmith-async-stream".to_owned())
        .spawn(move || {
            let rt = match build_stream_runtime() {
                Ok(rt) => rt,
                Err(e) => {
                    let _ = tx.send(ThreadStreamEvent::Done(Err(e)));
                    return;
                }
            };
            let outcome = rt.block_on(async {
                let mut send_line = |line: &str| -> Result<(), AiError> {
                    tx.send(ThreadStreamEvent::Line(line.to_owned()))
                        .map_err(|_| AiError::Cancelled)
                };
                post_json_stream_inner(
                    parsed_url,
                    header_map,
                    body_bytes,
                    secrets,
                    timeout,
                    worker_cancel,
                    Some(worker_local_cancel),
                    &mut send_line,
                )
                .await
            });
            rt.shutdown_timeout(RUNTIME_SHUTDOWN_TIMEOUT);
            let _ = tx.send(ThreadStreamEvent::Done(outcome));
        })
        .map_err(|e| AiError::Http(format!("failed to spawn async stream thread: {e}")))?;

    let mut final_result: Option<Result<AsyncStreamOutcome, AiError>> = None;
    while let Ok(evt) = rx.recv() {
        match evt {
            ThreadStreamEvent::Line(line) => {
                if cancel.load(Ordering::Acquire) {
                    local_cancel.store(true, Ordering::Release);
                    drop(rx);
                    let _ = handle.join();
                    return Err(AiError::Cancelled);
                }
                if let Err(err) = on_line(&line) {
                    local_cancel.store(true, Ordering::Release);
                    drop(rx);
                    let _ = handle.join();
                    return Err(err);
                }
            }
            ThreadStreamEvent::Done(res) => {
                final_result = Some(res);
                break;
            }
        }
    }

    let _ = handle.join();
    final_result.unwrap_or(Err(AiError::Cancelled))
}

#[allow(clippy::too_many_arguments)]
async fn post_json_stream_inner<F>(
    parsed_url: reqwest::Url,
    header_map: HeaderMap,
    body_bytes: Vec<u8>,
    secrets: Vec<String>,
    timeout: Duration,
    cancel: Arc<AtomicBool>,
    secondary_cancel: Option<Arc<AtomicBool>>,
    on_line: &mut F,
) -> Result<AsyncStreamOutcome, AiError>
where
    F: FnMut(&str) -> Result<(), AiError>,
{
    let started = Instant::now();
    let effective_timeout = timeout.min(MAX_STREAM_TIMEOUT);
    let deadline = tokio::time::Instant::now()
        .checked_add(effective_timeout)
        .unwrap_or_else(|| tokio::time::Instant::now() + MAX_STREAM_TIMEOUT);

    let is_cancelled_now = || {
        cancel.load(Ordering::Acquire)
            || secondary_cancel
                .as_ref()
                .is_some_and(|flag| flag.load(Ordering::Acquire))
    };

    let (cancel_tx, mut cancel_rx) = watch::channel(is_cancelled_now());
    let cancel_notify = Arc::new(Notify::new());

    if is_cancelled_now() {
        return Err(AiError::Cancelled);
    }

    // Bridge external `Arc<AtomicBool>` cancellation into `watch` + `Notify` so every
    // async `.await` wakes up immediately without blocking the executor.
    let watcher_flag = Arc::clone(&cancel);
    let watcher_secondary = secondary_cancel.clone();
    let watcher_notify = Arc::clone(&cancel_notify);
    let watcher = tokio::spawn(async move {
        let mut ticker = tokio::time::interval(CANCEL_BRIDGE_POLL_INTERVAL);
        ticker.set_missed_tick_behavior(tokio::time::MissedTickBehavior::Skip);
        loop {
            ticker.tick().await;
            if watcher_flag.load(Ordering::Acquire)
                || watcher_secondary
                    .as_ref()
                    .is_some_and(|flag| flag.load(Ordering::Acquire))
            {
                let _ = cancel_tx.send(true);
                watcher_notify.notify_waiters();
                break;
            }
        }
    });

    let stream_res = execute_cancellable_stream(
        parsed_url,
        header_map,
        body_bytes,
        &secrets,
        effective_timeout,
        deadline,
        &cancel,
        &mut cancel_rx,
        &cancel_notify,
        started,
        on_line,
    )
    .await;

    watcher.abort();
    stream_res
}

#[allow(clippy::too_many_arguments)]
async fn execute_cancellable_stream<F>(
    parsed_url: reqwest::Url,
    header_map: HeaderMap,
    body_bytes: Vec<u8>,
    secrets: &[String],
    timeout: Duration,
    deadline: tokio::time::Instant,
    cancel: &Arc<AtomicBool>,
    cancel_rx: &mut watch::Receiver<bool>,
    cancel_notify: &Arc<Notify>,
    started: Instant,
    on_line: &mut F,
) -> Result<AsyncStreamOutcome, AiError>
where
    F: FnMut(&str) -> Result<(), AiError>,
{
    let allow_loopback = is_loopback_url(&parsed_url);
    let mut client_builder = reqwest::Client::builder()
        .connect_timeout(timeout)
        .redirect(Policy::none())
        .dns_resolver(Arc::new(SsrfSafeDnsResolver::new(allow_loopback)));
    if allow_loopback {
        client_builder = client_builder.no_proxy();
    }
    let client = client_builder
        .build()
        .map_err(|e| AiError::Http(format!("failed to build async HTTP client: {e}")))?;

    let send_fut = client
        .post(parsed_url)
        .headers(header_map)
        .body(body_bytes)
        .send();

    let mut response = race_cancel_and_deadline(
        send_fut,
        deadline,
        timeout,
        cancel,
        cancel_rx,
        cancel_notify,
    )
    .await?
    .map_err(|e| format_transport_error(&e, secrets))?;

    let status = response.status();
    if !status.is_success() {
        let err_body = read_bounded_error_body_async(
            &mut response,
            secrets,
            deadline,
            timeout,
            cancel,
            cancel_rx,
            cancel_notify,
        )
        .await?;
        return Err(AiError::Http(format_status_error(status, &err_body)));
    }

    let mut line_buf: Vec<u8> = Vec::new();
    let mut lines_delivered: usize = 0;
    let mut bytes_received: usize = 0;

    loop {
        if cancel.load(Ordering::Acquire) || *cancel_rx.borrow() {
            return Err(AiError::Cancelled);
        }
        let next_chunk = race_cancel_and_deadline(
            response.chunk(),
            deadline,
            timeout,
            cancel,
            cancel_rx,
            cancel_notify,
        )
        .await?
        .map_err(|e| format_transport_error(&e, secrets))?;

        let Some(chunk) = next_chunk else {
            break;
        };

        bytes_received = bytes_received.saturating_add(chunk.len());
        if bytes_received > MAX_TOTAL_STREAM_BYTES {
            return Err(AiError::Http(format!(
                "SSE/NDJSON stream exceeded maximum total response size of {MAX_TOTAL_STREAM_BYTES} bytes"
            )));
        }
        let mut cursor: &[u8] = &chunk;

        while let Some(nl_pos) = cursor.iter().position(|&b| b == b'\n') {
            if cancel.load(Ordering::Acquire) || *cancel_rx.borrow() {
                return Err(AiError::Cancelled);
            }
            let segment = &cursor[..nl_pos];
            // Strip a single trailing `\r` across chunk boundaries before checking the limit.
            let combined_len = line_buf.len() + segment.len();
            let has_trailing_cr = if let Some(&last) = segment.last() {
                last == b'\r'
            } else {
                line_buf.last() == Some(&b'\r')
            };
            let effective_len = if has_trailing_cr {
                combined_len.saturating_sub(1)
            } else {
                combined_len
            };
            if effective_len > MAX_SSE_LINE_BYTES {
                return Err(AiError::Http(format!(
                    "SSE/NDJSON stream line exceeded maximum size of {MAX_SSE_LINE_BYTES} bytes"
                )));
            }

            line_buf.extend_from_slice(segment);
            if line_buf.last() == Some(&b'\r') {
                line_buf.pop();
            }

            deliver_line(&line_buf, on_line)?;
            lines_delivered += 1;
            line_buf.clear();

            cursor = &cursor[nl_pos + 1..];
        }

        if !cursor.is_empty() {
            // Allow 1 extra byte if the chunk ends with `\r` awaiting `\n` in the next chunk.
            let max_buffered = if cursor.last() == Some(&b'\r') {
                MAX_SSE_LINE_BYTES + 1
            } else {
                MAX_SSE_LINE_BYTES
            };
            if line_buf.len() + cursor.len() > max_buffered {
                return Err(AiError::Http(format!(
                    "SSE/NDJSON stream line exceeded maximum size of {MAX_SSE_LINE_BYTES} bytes"
                )));
            }
            line_buf.extend_from_slice(cursor);
        }
    }

    if !line_buf.is_empty() {
        if line_buf.last() == Some(&b'\r') {
            line_buf.pop();
        }
        if line_buf.len() > MAX_SSE_LINE_BYTES {
            return Err(AiError::Http(format!(
                "SSE/NDJSON stream line exceeded maximum size of {MAX_SSE_LINE_BYTES} bytes"
            )));
        }
        if cancel.load(Ordering::Acquire) || *cancel_rx.borrow() {
            return Err(AiError::Cancelled);
        }
        deliver_line(&line_buf, on_line)?;
        lines_delivered += 1;
    }

    Ok(AsyncStreamOutcome {
        status_code: status.as_u16(),
        lines_delivered,
        bytes_received,
        elapsed_ms: u64::try_from(started.elapsed().as_millis()).unwrap_or(u64::MAX),
        completed_eof: true,
    })
}

fn deliver_line<F>(buf: &[u8], on_line: &mut F) -> Result<(), AiError>
where
    F: FnMut(&str) -> Result<(), AiError>,
{
    match std::str::from_utf8(buf) {
        Ok(s) => on_line(s),
        Err(_) => {
            let owned = String::from_utf8_lossy(buf);
            on_line(&owned)
        }
    }
}

/// Races `fut` against both `cancel` (`watch` + `Notify` + `AtomicBool`) and `deadline`
/// without requiring `tokio/macros`, dropping `fut` immediately upon cancel or timeout.
async fn race_cancel_and_deadline<F, T>(
    fut: F,
    deadline: tokio::time::Instant,
    timeout: Duration,
    cancel_flag: &AtomicBool,
    cancel_rx: &mut watch::Receiver<bool>,
    cancel_notify: &Notify,
) -> Result<T, AiError>
where
    F: Future<Output = T>,
{
    if cancel_flag.load(Ordering::Acquire) || *cancel_rx.borrow() {
        return Err(AiError::Cancelled);
    }

    let mut fut = pin!(fut);
    let mut watch_fut = pin!(wait_for_watch_cancel(cancel_rx));
    let mut notify_fut = pin!(cancel_notify.notified());
    let mut sleep_fut = pin!(tokio::time::sleep_until(deadline));

    poll_fn(|cx| {
        if cancel_flag.load(Ordering::Acquire) {
            return Poll::Ready(Err(AiError::Cancelled));
        }
        if matches!(watch_fut.as_mut().poll(cx), Poll::Ready(())) {
            return Poll::Ready(Err(AiError::Cancelled));
        }
        if matches!(notify_fut.as_mut().poll(cx), Poll::Ready(())) {
            return Poll::Ready(Err(AiError::Cancelled));
        }
        if let Poll::Ready(val) = fut.as_mut().poll(cx) {
            return Poll::Ready(Ok(val));
        }
        if matches!(sleep_fut.as_mut().poll(cx), Poll::Ready(())) {
            return Poll::Ready(Err(AiError::Http(format!(
                "HTTP stream timed out after {} ms",
                timeout.as_millis()
            ))));
        }
        Poll::Pending
    })
    .await
}

async fn wait_for_watch_cancel(cancel_rx: &mut watch::Receiver<bool>) {
    if *cancel_rx.borrow() {
        return;
    }
    while cancel_rx.changed().await.is_ok() {
        if *cancel_rx.borrow() {
            return;
        }
    }
    std::future::pending::<()>().await;
}

async fn read_bounded_error_body_async(
    response: &mut reqwest::Response,
    secrets: &[String],
    deadline: tokio::time::Instant,
    timeout: Duration,
    cancel: &AtomicBool,
    cancel_rx: &mut watch::Receiver<bool>,
    cancel_notify: &Notify,
) -> Result<String, AiError> {
    let mut buf: Vec<u8> = Vec::new();
    let mut truncated = false;

    while buf.len() <= MAX_HTTP_ERROR_BODY_BYTES {
        let next = race_cancel_and_deadline(
            response.chunk(),
            deadline,
            timeout,
            cancel,
            cancel_rx,
            cancel_notify,
        )
        .await?;
        let Ok(Some(chunk)) = next else {
            break;
        };
        let remaining = (MAX_HTTP_ERROR_BODY_BYTES + 1).saturating_sub(buf.len());
        if chunk.len() >= remaining {
            buf.extend_from_slice(&chunk[..remaining]);
            truncated = buf.len() > MAX_HTTP_ERROR_BODY_BYTES;
            break;
        }
        buf.extend_from_slice(&chunk);
    }

    if buf.len() > MAX_HTTP_ERROR_BODY_BYTES {
        buf.truncate(MAX_HTTP_ERROR_BODY_BYTES);
        truncated = true;
    }

    let mut text = redact_secrets_in_text(&String::from_utf8_lossy(&buf), secrets);
    if truncated {
        text.push_str("… [truncated]");
    }
    Ok(text)
}

fn parse_and_validate_url(raw: &str) -> Result<reqwest::Url, AiError> {
    validate_http_endpoint_url(raw, "HTTP stream").map(|(parsed, _)| parsed)
}

/// Validates a provider or stream HTTP(S) endpoint URL against SSRF and plaintext-credential risks.
///
/// - Rejects empty URLs, malformed URLs, embedded credentials, missing hosts, and link-local /
///   unspecified IP addresses (including IPv4-mapped, deprecated IPv4-compatible, IPv4-translated,
///   and NAT64 IPv6 encodings).
/// - Allows `https://` for any non-disallowed host and `http://` strictly for loopback hosts.
/// - Never interpolates raw URLs (which may contain credentials or query secrets) into error messages.
pub fn validate_http_endpoint_url(
    raw: &str,
    context_label: &str,
) -> Result<(reqwest::Url, bool), AiError> {
    let trimmed = raw.trim();
    if trimmed.is_empty() {
        return Err(AiError::Config(format!(
            "{context_label} URL must not be empty"
        )));
    }
    let parsed = reqwest::Url::parse(trimmed)
        .map_err(|_| AiError::Config(format!("invalid {context_label} URL")))?;
    if !parsed.username().is_empty() || parsed.password().is_some() {
        return Err(AiError::Config(format!(
            "{context_label} URL must not contain embedded credentials"
        )));
    }
    let Some(host) = parsed.host_str() else {
        return Err(AiError::Config(format!(
            "{context_label} URL is missing a host"
        )));
    };
    let is_loopback = is_loopback_url(&parsed);
    if is_disallowed_ssrf_host(host, is_loopback) {
        return Err(AiError::Config(format!(
            "refusing {context_label} URL targeting private, link-local, metadata, or unspecified IP address"
        )));
    }
    match parsed.scheme() {
        "https" => Ok((parsed, is_loopback)),
        "http" if is_loopback => Ok((parsed, true)),
        "http" => Err(AiError::Config(format!(
            "refusing insecure non-loopback `http://` URL for {context_label} (use `https://` for remote hosts)"
        ))),
        scheme => Err(AiError::Config(format!(
            "unsupported URL scheme `{scheme}` for {context_label} (expected `https` or loopback `http`)"
        ))),
    }
}

fn parse_host_ip(host: &str) -> Option<IpAddr> {
    let bare = host.trim_start_matches('[').trim_end_matches(']');
    let without_zone = bare.split('%').next().unwrap_or(bare);
    without_zone.parse::<IpAddr>().ok()
}

fn is_disallowed_ssrf_ipv4(v4: Ipv4Addr, allow_loopback: bool) -> bool {
    let o = v4.octets();
    if v4.is_loopback() {
        return !allow_loopback;
    }
    let is_cgnat = o[0] == 100 && (o[1] & 0b1100_0000) == 64; // 100.64.0.0/10 (includes Alibaba metadata 100.100.100.200)
    let is_benchmark = o[0] == 198 && (o[1] == 18 || o[1] == 19); // 198.18.0.0/15
    let is_reserved_or_broadcast = o[0] >= 240 || v4.is_broadcast();
    let is_ietf_protocol = o[0] == 192 && o[1] == 0 && o[2] == 0; // 192.0.0.0/24
    let is_documentation = (o[0] == 192 && o[1] == 0 && o[2] == 2)
        || (o[0] == 198 && o[1] == 51 && o[2] == 100)
        || (o[0] == 203 && o[1] == 0 && o[2] == 113);
    v4.is_private()
        || v4.is_link_local()
        || v4.is_unspecified()
        || v4.is_multicast()
        || o[0] == 0
        || is_cgnat
        || is_benchmark
        || is_reserved_or_broadcast
        || is_ietf_protocol
        || is_documentation
}

fn embedded_ipv4_from_tail(segs: [u16; 8]) -> Ipv4Addr {
    Ipv4Addr::new(
        (segs[6] >> 8) as u8,
        (segs[6] & 0xff) as u8,
        (segs[7] >> 8) as u8,
        (segs[7] & 0xff) as u8,
    )
}

pub(crate) fn is_disallowed_ssrf_ip_addr(ip: IpAddr, allow_loopback: bool) -> bool {
    match ip {
        IpAddr::V4(v4) => is_disallowed_ssrf_ipv4(v4, allow_loopback),
        IpAddr::V6(v6) => {
            if v6.is_loopback() {
                return !allow_loopback;
            }
            let segs = v6.segments();
            let is_unicast_link_local = (segs[0] & 0xffc0) == 0xfe80; // fe80::/10
            let is_site_local = (segs[0] & 0xffc0) == 0xfec0; // fec0::/10
            let is_ula = (segs[0] & 0xfe00) == 0xfc00; // fc00::/7 (includes AWS IMDSv2 IPv6 fd00:ec2::254)
            if v6.is_unspecified()
                || v6.is_multicast()
                || is_unicast_link_local
                || is_site_local
                || is_ula
            {
                return true;
            }
            if let Some(v4) = v6.to_ipv4_mapped() {
                return is_disallowed_ssrf_ipv4(v4, allow_loopback);
            }
            // Deprecated IPv4-compatible IPv6 (`::0.0.0.0/96`), excluding loopback `::1`.
            let is_ipv4_compatible = v6 != Ipv6Addr::LOCALHOST && segs[..6] == [0, 0, 0, 0, 0, 0];
            // RFC 6052 well-known NAT64 (`64:ff9b::/96`) and RFC 8215 local-use NAT64 (`64:ff9b:1::/96`).
            let is_nat64 = (segs[0] == 0x0064 && segs[1] == 0xff9b && segs[2..6] == [0, 0, 0, 0])
                || (segs[0] == 0x0064
                    && segs[1] == 0xff9b
                    && segs[2] == 0x0001
                    && segs[3..6] == [0, 0, 0]);
            // RFC 2765 IPv4-translated (`::ffff:0:0:0/96`).
            let is_ipv4_translated = segs[..6] == [0, 0, 0, 0, 0xffff, 0];
            if is_ipv4_compatible || is_nat64 || is_ipv4_translated {
                return is_disallowed_ssrf_ipv4(embedded_ipv4_from_tail(segs), allow_loopback);
            }
            false
        }
    }
}

pub(crate) fn is_disallowed_ssrf_host(host: &str, allow_loopback: bool) -> bool {
    let lower = host.trim().trim_end_matches('.').to_ascii_lowercase();
    if lower == "metadata.google.internal"
        || lower == "metadata.goog"
        || lower.ends_with(".metadata.google.internal")
        || lower == "instance-data"
    {
        return true;
    }
    match parse_host_ip(host) {
        Some(ip) => is_disallowed_ssrf_ip_addr(ip, allow_loopback),
        None => false,
    }
}

fn is_explicit_loopback_hostname(host: &str) -> bool {
    let trimmed = host.trim();
    if trimmed.eq_ignore_ascii_case("localhost") || trimmed.eq_ignore_ascii_case("localhost.") {
        return true;
    }
    match parse_host_ip(trimmed) {
        Some(IpAddr::V4(v4)) => v4.is_loopback(),
        Some(IpAddr::V6(v6)) => {
            v6.is_loopback() || v6.to_ipv4_mapped().is_some_and(|v4| v4.is_loopback())
        }
        None => false,
    }
}

/// DNS-pinning `reqwest::dns::Resolve` implementation that rejects DNS rebinding or
/// hostname aliases resolving to RFC1918, CGNAT, cloud metadata (`169.254.169.254`,
/// `fd00:ec2::254`, `100.100.100.200`), link-local, or unexpected loopback addresses.
#[derive(Clone, Debug)]
pub(crate) struct SsrfSafeDnsResolver {
    allow_loopback: bool,
}

impl SsrfSafeDnsResolver {
    pub(crate) const fn new(allow_loopback: bool) -> Self {
        Self { allow_loopback }
    }
}

impl Resolve for SsrfSafeDnsResolver {
    fn resolve(&self, name: Name) -> Resolving {
        let host = name.as_str().to_owned();
        let allow_loopback = self.allow_loopback && is_explicit_loopback_hostname(&host);
        Box::pin(async move {
            if is_disallowed_ssrf_host(&host, allow_loopback) {
                return Err(Box::new(std::io::Error::new(
                    std::io::ErrorKind::PermissionDenied,
                    format!("SSRF guard blocked disallowed host `{host}`"),
                )) as Box<dyn std::error::Error + Send + Sync>);
            }
            let host_for_lookup = host.clone();
            let resolved: Vec<SocketAddr> = tokio::task::spawn_blocking(move || {
                (host_for_lookup.as_str(), 0u16)
                    .to_socket_addrs()
                    .map(|iter| iter.collect::<Vec<_>>())
            })
            .await
            .map_err(|e| {
                Box::new(std::io::Error::other(format!("DNS task join error: {e}")))
                    as Box<dyn std::error::Error + Send + Sync>
            })?
            .map_err(|e| Box::new(e) as Box<dyn std::error::Error + Send + Sync>)?;

            let mut safe = Vec::with_capacity(resolved.len());
            for addr in resolved {
                if is_disallowed_ssrf_ip_addr(addr.ip(), allow_loopback) {
                    return Err(Box::new(std::io::Error::new(
                        std::io::ErrorKind::PermissionDenied,
                        format!(
                            "SSRF guard blocked resolved address {} for host `{host}`",
                            addr.ip()
                        ),
                    )) as Box<dyn std::error::Error + Send + Sync>);
                }
                safe.push(addr);
            }
            if safe.is_empty() {
                return Err(Box::new(std::io::Error::new(
                    std::io::ErrorKind::AddrNotAvailable,
                    format!("DNS resolution returned no addresses for `{host}`"),
                )) as Box<dyn std::error::Error + Send + Sync>);
            }
            let iter: Addrs = Box::new(safe.into_iter());
            Ok(iter)
        })
    }
}

pub(crate) fn is_loopback_url(url: &reqwest::Url) -> bool {
    let Some(host) = url.host_str() else {
        return false;
    };
    if host.eq_ignore_ascii_case("localhost") || host.eq_ignore_ascii_case("localhost.") {
        return true;
    }
    match parse_host_ip(host) {
        Some(IpAddr::V4(v4)) => v4.is_loopback(),
        Some(IpAddr::V6(v6)) => {
            v6.is_loopback() || v6.to_ipv4_mapped().is_some_and(|v4| v4.is_loopback())
        }
        None => false,
    }
}

fn build_header_map(headers: &[(String, String)]) -> Result<HeaderMap, AiError> {
    let mut map = HeaderMap::new();
    let mut has_content_type = false;
    for (k, v) in headers {
        let name = HeaderName::from_bytes(k.trim().as_bytes())
            .map_err(|_| AiError::Config(format!("invalid HTTP header name `{}`", k.trim())))?;
        if name == CONTENT_TYPE {
            has_content_type = true;
        }
        let value = HeaderValue::from_str(v).map_err(|_| {
            AiError::Config(format!(
                "invalid HTTP header value for header `{}`",
                name.as_str()
            ))
        })?;
        map.append(name, value);
    }
    if !has_content_type {
        map.insert(CONTENT_TYPE, HeaderValue::from_static("application/json"));
    }
    Ok(map)
}

fn is_sensitive_key_name(name: &str) -> bool {
    let lower = name.trim().to_ascii_lowercase();
    lower == "authorization"
        || lower == "proxy-authorization"
        || lower == "cookie"
        || lower == "x-api-key"
        || lower == "api-key"
        || lower == "x-goog-api-key"
        || lower.contains("token")
        || lower.contains("secret")
        || lower.contains("key")
        || lower.contains("auth")
}

fn extract_secrets(url: &reqwest::Url, headers: &[(String, String)]) -> Vec<String> {
    let mut secrets: Vec<String> = Vec::new();
    let mut push_candidate = |raw: &str| {
        let trimmed = raw.trim();
        if trimmed.len() >= 4 && !secrets.iter().any(|s| s == trimmed) {
            secrets.push(trimmed.to_owned());
        }
    };

    for (name, value) in headers {
        if !is_sensitive_key_name(name) {
            continue;
        }
        push_candidate(value);
        // Also extract bare bearer/token credential after scheme prefix (e.g. "Bearer sk-...").
        if let Some((_, rest)) = value.trim().split_once(char::is_whitespace) {
            push_candidate(rest);
        }
    }

    for (k, v) in url.query_pairs() {
        if is_sensitive_key_name(&k) {
            push_candidate(&v);
        }
    }

    // Also capture raw percent-encoded query values so upstream error bodies echoing the raw URI
    // (e.g. `?key=abc%2Bdef1234`) are still redacted.
    if let Some(raw_query) = url.query() {
        for pair in raw_query.split('&') {
            if let Some((raw_k, raw_v)) = pair.split_once('=') {
                let decoded_k = decode_query_key_lossy(raw_k);
                if is_sensitive_key_name(raw_k) || is_sensitive_key_name(&decoded_k) {
                    push_candidate(raw_v);
                }
            }
        }
    }

    // Replace longer secret strings before substrings so prefixes/tokens are cleanly masked.
    secrets.sort_by_key(|s| std::cmp::Reverse(s.len()));
    secrets
}

fn decode_query_key_lossy(raw: &str) -> String {
    let bytes = raw.as_bytes();
    let mut out = Vec::with_capacity(bytes.len());
    let mut i = 0usize;
    while i < bytes.len() {
        if bytes[i] == b'%'
            && i + 2 < bytes.len()
            && let (Some(hi), Some(lo)) = (hex_nibble(bytes[i + 1]), hex_nibble(bytes[i + 2]))
        {
            out.push((hi << 4) | lo);
            i += 3;
            continue;
        }
        if bytes[i] == b'+' {
            out.push(b' ');
        } else {
            out.push(bytes[i]);
        }
        i += 1;
    }
    String::from_utf8_lossy(&out).into_owned()
}

fn hex_nibble(b: u8) -> Option<u8> {
    match b {
        b'0'..=b'9' => Some(b - b'0'),
        b'a'..=b'f' => Some(b - b'a' + 10),
        b'A'..=b'F' => Some(b - b'A' + 10),
        _ => None,
    }
}

pub(crate) fn redact_secrets_in_text(text: &str, secrets: &[String]) -> String {
    let mut out = text.to_owned();
    for secret in secrets {
        let trimmed = secret.trim();
        if trimmed.len() < 4 {
            continue;
        }
        let masked = redact_secret(trimmed);
        if out.contains(trimmed) {
            out = out.replace(trimmed, &masked);
        }
        // Also redact percent-encoded variants (e.g. `?key=sk%2D...`).
        let pct_upper = percent_encode_secret(trimmed, true);
        if pct_upper != trimmed && out.contains(&pct_upper) {
            out = out.replace(&pct_upper, &masked);
        }
        let pct_lower = percent_encode_secret(trimmed, false);
        if pct_lower != trimmed && pct_lower != pct_upper && out.contains(&pct_lower) {
            out = out.replace(&pct_lower, &masked);
        }
    }
    scrub_common_credential_patterns(&out)
}

fn percent_encode_secret(s: &str, uppercase: bool) -> String {
    let mut out = String::with_capacity(s.len());
    for b in s.bytes() {
        if b.is_ascii_alphanumeric() || matches!(b, b'-' | b'_' | b'.' | b'~') {
            out.push(b as char);
        } else if uppercase {
            use std::fmt::Write as _;
            let _ = write!(out, "%{b:02X}");
        } else {
            use std::fmt::Write as _;
            let _ = write!(out, "%{b:02x}");
        }
    }
    out
}

/// Redacts common leaked API credential patterns (`Bearer <tok>`, `sk-...`, `AIza...`)
/// even when the raw secret was not explicitly passed to the redactor (e.g. CLI stderr).
pub(crate) fn scrub_common_credential_patterns(text: &str) -> String {
    let mut out = text.to_owned();
    for prefix in ["Bearer ", "bearer ", "sk-ant-", "sk-proj-", "sk-or-", "sk-", "AIza"] {
        let mut cursor = 0usize;
        while let Some(pos) = out[cursor..].find(prefix) {
            let start = cursor + pos;
            let tok_start = start + prefix.len();
            let rest = &out[tok_start..];
            let tok_len = rest
                .bytes()
                .take_while(|&b| {
                    b.is_ascii_alphanumeric() || matches!(b, b'-' | b'_' | b'.' | b'+' | b'/' | b'=')
                })
                .count();
            let min_len = if prefix.ends_with(' ') { 12 } else { 16 };
            if tok_len >= min_len {
                let replacement = if prefix.ends_with(' ') {
                    format!("{prefix}<redacted>")
                } else {
                    "<redacted-key>".to_owned()
                };
                out.replace_range(start..tok_start + tok_len, &replacement);
                cursor = start + replacement.len();
            } else {
                cursor = tok_start;
            }
        }
    }
    out
}

fn format_status_error(status: reqwest::StatusCode, err_body: &str) -> String {
    let trimmed = err_body.trim();
    let detail = if trimmed.is_empty() {
        format!("HTTP {status}")
    } else {
        format!("HTTP {status}: {trimmed}")
    };
    match status.as_u16() {
        401 | 403 => {
            format!("Invalid or unauthorized API key — check AI & MCP -> Providers ({detail})")
        }
        429 => format!("Rate limited by provider — wait a moment and retry ({detail})"),
        _ => detail,
    }
}

fn format_transport_error(err: &reqwest::Error, secrets: &[String]) -> AiError {
    let raw = err.to_string();
    let without_url = if let Some(url) = err.url() {
        raw.replace(&format!(" for url ({url})"), "")
            .replace(url.as_str(), "<redacted-url>")
    } else {
        raw
    };
    let clean = redact_secrets_in_text(&without_url, secrets);
    let lower = clean.to_ascii_lowercase();
    let is_reachability = err.is_connect()
        || err.is_timeout()
        || lower.contains("dns")
        || lower.contains("failed to lookup")
        || lower.contains("connection refused")
        || lower.contains("connect error");
    if is_reachability {
        AiError::Http(format!(
            "Cannot reach provider — check internet connection or local server ({clean})"
        ))
    } else {
        AiError::Http(clean)
    }
}
