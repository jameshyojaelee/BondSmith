use thiserror::Error;

/// Unified error type for `bondsmith-lookup` operations, license firewall enforcement,
/// privacy/egress controls, isolated SQLite shards, and ORD deposit export.
#[derive(Debug, Error)]
pub enum LookupError {
    /// Outbound network egress was attempted while `StrictOffline` / zero-egress mode is active.
    #[error("outbound network egress blocked in StrictOffline mode: {attempted_url}")]
    EgressBlockedOffline { attempted_url: String },

    /// Outbound URL scheme is not HTTPS.
    #[error("outbound egress requires https:// scheme, rejected: {url}")]
    EgressSchemeNotHttps { url: String },

    /// Outbound host is an IP literal, loopback, link-local, or private network address.
    #[error("outbound egress forbids IP literals and private/loopback hosts: {host}")]
    EgressPrivateOrIpHost { host: String },

    /// Outbound host is not in the hardcoded federated allowlist.
    #[error("outbound host is not on the federated allowlist: {host}")]
    EgressHostNotAllowed { host: String },

    /// Outbound URL contains forbidden credentials or non-443 port.
    #[error("outbound URL rejected by egress policy: {reason}")]
    EgressUrlPolicyViolation { reason: String },

    /// Per-host rate limit was exceeded.
    #[error("rate limit exceeded for host {host}; retry after {retry_after_ms} ms")]
    RateLimitExceeded { host: String, retry_after_ms: u64 },

    /// Record or source was rejected by the Legal Data License Firewall.
    #[error("license firewall hard-rejected source '{source_name}' ({license}): {reason}")]
    LicenseFirewallRejected {
        source_name: String,
        license: String,
        reason: String,
    },

    /// ShareAlike / Clean / User shard physical isolation invariant was violated.
    #[error("shard isolation violation: {message}")]
    ShardIsolationViolation { message: String },

    /// A required local SQLite shard file is missing or unreadable.
    #[error("required shard '{shard}' missing at path '{path}'")]
    ShardMissing { shard: String, path: String },

    /// Invalid standard 27-character InChIKey.
    #[error("invalid standard 27-character InChIKey: '{value}'")]
    InvalidInchiKey { value: String },

    /// Invalid or unsupported SMILES input.
    #[error("invalid SMILES '{value}': {reason}")]
    InvalidSmiles { value: String, reason: String },

    /// Invalid ORD deposit export request.
    #[error("invalid ORD deposit request: {reason}")]
    InvalidExportRequest { reason: String },

    /// Error from an opt-in federated transport implementation.
    #[error("federated transport error: {message}")]
    TransportError { message: String },

    /// SQLite database error.
    #[error("sqlite error: {0}")]
    Database(#[from] rusqlite::Error),

    /// Filesystem I/O error.
    #[error("I/O error: {0}")]
    Io(#[from] std::io::Error),

    /// JSON serialization/deserialization error.
    #[error("JSON error: {0}")]
    Json(#[from] serde_json::Error),
}
