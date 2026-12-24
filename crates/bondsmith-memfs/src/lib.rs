//! `std` for the browser build.
//!
//! On `wasm32-unknown-unknown` every `std::fs` call fails, and `Instant::now`, `SystemTime::now`,
//! `env::temp_dir` and `process::id` panic. BondSmith's engine uses all of them (zip extraction,
//! atomic exports, timings), so crates in the WASM build declare
//!
//! ```ignore
//! #[cfg(target_arch = "wasm32")]
//! extern crate bondsmith_memfs as std;
//! ```
//!
//! and their unchanged `std::…` paths resolve here: the real `std`, with the modules below
//! replaced. Native builds never compile that line and keep using the real `std` directly.
//!
//! One gap cannot be closed this way: `Path::exists`, `Path::is_file`, `Path::is_dir` and
//! `Path::canonicalize` are inherent methods that always reach the real `std::fs`, so on wasm32
//! they report "missing" for every path. Code shared with the browser build must ask
//! `fs::metadata` instead, which is what those methods do internally.

pub use std::*;

pub mod fs;
pub mod time;

/// `std::env` with a temp directory and current directory that exist in the in-memory filesystem.
pub mod env {
    pub use ::std::env::*;
    use ::std::path::PathBuf;

    #[must_use]
    pub fn temp_dir() -> PathBuf {
        PathBuf::from("/tmp")
    }

    pub fn current_dir() -> ::std::io::Result<PathBuf> {
        Ok(PathBuf::from("/"))
    }
}

/// `std::process` with a constant process id (there is only one "process" in a page).
pub mod process {
    pub use std::process::*;

    #[must_use]
    pub const fn id() -> u32 {
        1
    }
}

#[cfg(test)]
mod tests {
    use std::path::Path;

    #[test]
    fn env_paths_are_rooted_in_memfs() {
        assert_eq!(crate::env::temp_dir(), Path::new("/tmp"));
        assert_eq!(crate::env::current_dir().unwrap(), Path::new("/"));
    }
}
