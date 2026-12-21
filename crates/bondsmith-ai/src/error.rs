//! Error types for `bondsmith-ai`.

use thiserror::Error;

/// Unified error type across AI providers, local config, shared tools, and MCP transport.
#[derive(Debug, Error)]
pub enum AiError {
    #[error("configuration error: {0}")]
    Config(String),

    #[error("I/O error: {0}")]
    Io(#[from] std::io::Error),

    #[error("JSON serialization error: {0}")]
    Json(#[from] serde_json::Error),

    #[error("HTTP request error: {0}")]
    Http(String),

    #[error("provider `{provider}` error: {message}")]
    Provider { provider: String, message: String },

    #[error("unknown tool `{0}`")]
    UnknownTool(String),

    #[error("invalid tool arguments for `{tool}`: {message}")]
    InvalidArgs { tool: String, message: String },

    #[error("chemistry bridge error: {0}")]
    Chemistry(String),

    #[error("NMR processing error: {0}")]
    Nmr(String),

    #[error("scene model error: {0}")]
    Scene(String),

    #[error("renderer not attached: {0}")]
    NoRenderer(String),

    #[error("tool-calling loop exceeded maximum of {0} rounds")]
    MaxToolRoundsExceeded(usize),

    #[error("request cancelled")]
    Cancelled,
}
