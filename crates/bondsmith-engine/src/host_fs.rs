//! Host filesystem abstraction (`std::fs` on native targets, `bondsmith-memfs` on `wasm32`).
//!
//! Engine subsystems can accept `&dyn HostFs` for deterministic testing and target-independent
//! storage while keeping zero `tauri` or platform-dialog dependencies.

use std::fmt;
use std::io;
use std::path::{Path, PathBuf};

/// Minimal filesystem operations required by `bondsmith-engine` across native and WASM hosts.
pub trait HostFs: fmt::Debug + Send + Sync {
    /// Human-readable backend identifier (`"native"` or `"memfs"`).
    fn kind(&self) -> &'static str;

    /// Returns `true` when backed by a real host OS filesystem.
    fn is_native(&self) -> bool;

    /// Reads the entire contents of `path`.
    fn read(&self, path: &Path) -> io::Result<Vec<u8>>;

    /// Reads `path` as UTF-8 text.
    fn read_to_string(&self, path: &Path) -> io::Result<String> {
        let bytes = self.read(path)?;
        String::from_utf8(bytes).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
    }

    /// Writes `bytes` to `path`, creating or truncating the file.
    fn write(&self, path: &Path, bytes: &[u8]) -> io::Result<()>;

    /// Recursively creates `path` and all missing parent directories.
    fn create_dir_all(&self, path: &Path) -> io::Result<()>;

    /// Removes a file at `path`.
    fn remove_file(&self, path: &Path) -> io::Result<()>;

    /// Recursively removes a directory at `path`.
    fn remove_dir_all(&self, path: &Path) -> io::Result<()>;

    /// Returns `true` if `path` exists and is a regular file.
    fn is_file(&self, path: &Path) -> bool;

    /// Returns `true` if `path` exists and is a directory.
    fn is_dir(&self, path: &Path) -> bool;

    /// Returns the host temporary directory path.
    fn temp_dir(&self) -> PathBuf;
}

/// Native filesystem implementation backed directly by `std::fs` (or `bondsmith-memfs` when
/// compiled for `wasm32-unknown-unknown`).
#[derive(Debug, Default, Clone, Copy)]
pub struct NativeHostFs;

impl HostFs for NativeHostFs {
    fn kind(&self) -> &'static str {
        if cfg!(target_arch = "wasm32") {
            "memfs"
        } else {
            "native"
        }
    }

    fn is_native(&self) -> bool {
        !cfg!(target_arch = "wasm32")
    }

    fn read(&self, path: &Path) -> io::Result<Vec<u8>> {
        std::fs::read(path)
    }

    fn write(&self, path: &Path, bytes: &[u8]) -> io::Result<()> {
        std::fs::write(path, bytes)
    }

    fn create_dir_all(&self, path: &Path) -> io::Result<()> {
        std::fs::create_dir_all(path)
    }

    fn remove_file(&self, path: &Path) -> io::Result<()> {
        std::fs::remove_file(path)
    }

    fn remove_dir_all(&self, path: &Path) -> io::Result<()> {
        std::fs::remove_dir_all(path)
    }

    fn is_file(&self, path: &Path) -> bool {
        std::fs::metadata(path).is_ok_and(|m| m.is_file())
    }

    fn is_dir(&self, path: &Path) -> bool {
        std::fs::metadata(path).is_ok_and(|m| m.is_dir())
    }

    fn temp_dir(&self) -> PathBuf {
        std::env::temp_dir()
    }
}

/// In-memory filesystem implementation explicitly backed by [`bondsmith_memfs`], available on
/// both `wasm32` and native hosts (including unit tests).
#[derive(Debug, Default, Clone, Copy)]
pub struct MemHostFs;

impl HostFs for MemHostFs {
    fn kind(&self) -> &'static str {
        "memfs"
    }

    fn is_native(&self) -> bool {
        false
    }

    fn read(&self, path: &Path) -> io::Result<Vec<u8>> {
        ::bondsmith_memfs::fs::read(path)
    }

    fn write(&self, path: &Path, bytes: &[u8]) -> io::Result<()> {
        ::bondsmith_memfs::fs::write(path, bytes)
    }

    fn create_dir_all(&self, path: &Path) -> io::Result<()> {
        ::bondsmith_memfs::fs::create_dir_all(path)
    }

    fn remove_file(&self, path: &Path) -> io::Result<()> {
        ::bondsmith_memfs::fs::remove_file(path)
    }

    fn remove_dir_all(&self, path: &Path) -> io::Result<()> {
        ::bondsmith_memfs::fs::remove_dir_all(path)
    }

    fn is_file(&self, path: &Path) -> bool {
        ::bondsmith_memfs::fs::metadata(path).is_ok_and(|m| m.is_file())
    }

    fn is_dir(&self, path: &Path) -> bool {
        ::bondsmith_memfs::fs::metadata(path).is_ok_and(|m| m.is_dir())
    }

    fn temp_dir(&self) -> PathBuf {
        ::bondsmith_memfs::env::temp_dir()
    }
}

/// Returns the default [`HostFs`] for the active compilation target (`MemHostFs` on `wasm32`,
/// `NativeHostFs` on native hosts).
#[must_use]
pub fn default_host_fs() -> &'static dyn HostFs {
    #[cfg(target_arch = "wasm32")]
    {
        static MEM: MemHostFs = MemHostFs;
        &MEM
    }
    #[cfg(not(target_arch = "wasm32"))]
    {
        static NATIVE: NativeHostFs = NativeHostFs;
        &NATIVE
    }
}

/// Resolves a relative document/export path against the user's BondSmith studies folder
/// (`~/Documents/BondSmith` on native, `/tmp/bondsmith-studies` on `wasm32` / fallback).
#[must_use]
pub fn resolve_doc_path(raw: &str) -> PathBuf {
    let p = PathBuf::from(raw.trim());
    if p.is_absolute() {
        return p;
    }
    let base = if cfg!(target_arch = "wasm32") {
        std::env::temp_dir().join("bondsmith-studies")
    } else {
        std::env::var_os("HOME")
            .or_else(|| std::env::var_os("USERPROFILE"))
            .map(|h| PathBuf::from(h).join("Documents").join("BondSmith"))
            .unwrap_or_else(|| std::env::temp_dir().join("bondsmith-studies"))
    };
    let _ = std::fs::create_dir_all(&base);
    base.join(p)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mem_host_fs_roundtrip_and_cleanup() {
        let fs = MemHostFs;
        let dir = PathBuf::from("/tmp/bondsmith-engine-hostfs-test");
        let file = dir.join("hello.txt");
        fs.create_dir_all(&dir).expect("create dir");
        assert!(fs.is_dir(&dir));
        fs.write(&file, b"bondsmith").expect("write");
        assert!(fs.is_file(&file));
        assert_eq!(fs.read_to_string(&file).expect("read"), "bondsmith");
        fs.remove_file(&file).expect("remove file");
        assert!(!fs.is_file(&file));
        fs.remove_dir_all(&dir).expect("remove dir");
        assert!(!fs.is_dir(&dir));
    }
}
