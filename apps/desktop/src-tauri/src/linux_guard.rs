//! Selective Linux WebKitGTK 4.1 DMA-BUF startup guard & 3-second crash-sentinel.
//!
//! Must be called at the very top of `main()` while single-threaded BEFORE GTK/Tauri
//! or any worker threads spawn.
//!
//! Behavior:
//! - Honors `BONDSMITH_GPU_MODE=auto|dmabuf|no-dmabuf|software` and CLI `--safe-graphics`.
//! - In `auto` mode on Linux, detects `/proc/driver/nvidia/version` or `/dev/nvidia0`
//!   and sets `WEBKIT_DISABLE_DMABUF_RENDERER=1` (plus `__NV_DISABLE_EXPLICIT_SYNC=1`
//!   under Wayland) while leaving AMD/Intel Mesa DMA-BUF hardware acceleration untouched.
//! - Maintains a 3-second crash sentinel file (`gpu_sentinel.json`) so if a previous launch
//!   terminated within 3 seconds of window creation, the next launch automatically steps down
//!   `auto -> no-dmabuf -> software` and surfaces a non-intrusive notice to the UI.

use serde::{Deserialize, Serialize};
use std::path::{Path, PathBuf};
#[cfg(target_os = "linux")]
use std::time::{SystemTime, UNIX_EPOCH};

pub const CRASH_SENTINEL_WINDOW_SECS: u64 = 3;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum GpuMode {
    Auto,
    Dmabuf,
    NoDmabuf,
    Software,
}

impl GpuMode {
    pub fn parse(raw: &str) -> Self {
        match raw.trim().to_ascii_lowercase().as_str() {
            "dmabuf" => Self::Dmabuf,
            "no-dmabuf" | "nodmabuf" => Self::NoDmabuf,
            "software" | "safe" => Self::Software,
            _ => Self::Auto,
        }
    }

    pub fn step_down(self) -> Self {
        match self {
            Self::Auto | Self::Dmabuf => Self::NoDmabuf,
            Self::NoDmabuf => Self::Software,
            Self::Software => Self::Software,
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CrashSentinel {
    pub pending: bool,
    pub mode: GpuMode,
    pub launched_at_unix_secs: u64,
}

#[derive(Debug, Clone, Serialize)]
pub struct LinuxGraphicsGuardReport {
    pub platform: &'static str,
    pub requested_mode: GpuMode,
    pub effective_mode: GpuMode,
    pub safe_graphics_flag: bool,
    pub nvidia_detected: bool,
    pub wayland_detected: bool,
    pub crash_sentinel_stepped_down: bool,
    pub env_vars_applied: Vec<(String, String)>,
    pub notice: Option<String>,
}

#[derive(Debug, Clone)]
pub struct GuardEnvironment {
    pub env_gpu_mode: Option<String>,
    pub safe_graphics_flag: bool,
    pub has_nvidia: bool,
    pub is_wayland: bool,
    pub existing_disable_dmabuf: bool,
    pub existing_nv_disable_sync: bool,
    pub previous_sentinel: Option<CrashSentinel>,
}

/// Pure decision function (testable on all OSes without mutating process env).
pub fn evaluate_linux_guard(env: &GuardEnvironment) -> LinuxGraphicsGuardReport {
    let explicit_mode = env.env_gpu_mode.as_deref().map(GpuMode::parse);
    let requested_mode = if env.safe_graphics_flag {
        GpuMode::Software
    } else {
        explicit_mode.unwrap_or(GpuMode::Auto)
    };

    let mut crash_sentinel_stepped_down = false;
    let effective_mode = if env.safe_graphics_flag || explicit_mode.is_some() {
        requested_mode
    } else if let Some(prev) = &env.previous_sentinel {
        if prev.pending {
            crash_sentinel_stepped_down = true;
            prev.mode.step_down()
        } else {
            requested_mode
        }
    } else {
        requested_mode
    };

    let mut env_vars_applied: Vec<(String, String)> = Vec::new();

    match effective_mode {
        GpuMode::Dmabuf => {}
        GpuMode::Software => {
            env_vars_applied.push(("WEBKIT_DISABLE_DMABUF_RENDERER".into(), "1".into()));
            env_vars_applied.push(("WEBKIT_DISABLE_COMPOSITING_MODE".into(), "1".into()));
        }
        GpuMode::NoDmabuf => {
            env_vars_applied.push(("WEBKIT_DISABLE_DMABUF_RENDERER".into(), "1".into()));
        }
        GpuMode::Auto => {
            if env.has_nvidia && !env.existing_disable_dmabuf {
                env_vars_applied.push(("WEBKIT_DISABLE_DMABUF_RENDERER".into(), "1".into()));
                if env.is_wayland && !env.existing_nv_disable_sync {
                    env_vars_applied.push(("__NV_DISABLE_EXPLICIT_SYNC".into(), "1".into()));
                }
            }
        }
    }

    let notice = if crash_sentinel_stepped_down {
        Some(format!(
            "Previous launch exited within {}s; stepped graphics mode down to {:?}.",
            CRASH_SENTINEL_WINDOW_SECS, effective_mode
        ))
    } else if env.safe_graphics_flag {
        Some("Launched with --safe-graphics (software compositing enabled).".into())
    } else if effective_mode == GpuMode::Auto && env.has_nvidia {
        Some("NVIDIA driver detected on Linux; disabled WebKitGTK DMA-BUF renderer automatically.".into())
    } else {
        None
    };

    LinuxGraphicsGuardReport {
        platform: std::env::consts::OS,
        requested_mode,
        effective_mode,
        safe_graphics_flag: env.safe_graphics_flag,
        nvidia_detected: env.has_nvidia,
        wayland_detected: env.is_wayland,
        crash_sentinel_stepped_down,
        env_vars_applied,
        notice,
    }
}

pub fn sentinel_file_path() -> Option<PathBuf> {
    if let Ok(xdg_state) = std::env::var("XDG_STATE_HOME")
        && !xdg_state.is_empty() {
            return Some(PathBuf::from(xdg_state).join("bondsmith").join("gpu_sentinel.json"));
        }
    std::env::var_os("HOME").map(|home| {
        PathBuf::from(home)
            .join(".local")
            .join("state")
            .join("bondsmith")
            .join("gpu_sentinel.json")
    })
}

pub fn read_sentinel(path: &Path) -> Option<CrashSentinel> {
    let raw = std::fs::read_to_string(path).ok()?;
    serde_json::from_str(&raw).ok()
}

pub fn write_sentinel(path: &Path, sentinel: &CrashSentinel) {
    if let Some(parent) = path.parent() {
        let _ = std::fs::create_dir_all(parent);
    }
    if let Ok(json) = serde_json::to_string_pretty(sentinel) {
        let _ = std::fs::write(path, json);
    }
}

#[cfg(target_os = "linux")]
fn unix_now_secs() -> u64 {
    SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map(|d| d.as_secs())
        .unwrap_or(0)
}

/// Runs the selective Linux WebKitGTK DMA-BUF guard at process startup (single-threaded).
/// On non-Linux hosts returns a clean report without modifying any environment variables.
pub fn configure_linux_webkit_quirks() -> LinuxGraphicsGuardReport {
    let safe_graphics_flag = std::env::args().any(|arg| arg == "--safe-graphics");

    #[cfg(not(target_os = "linux"))]
    {
        LinuxGraphicsGuardReport {
            platform: std::env::consts::OS,
            requested_mode: if safe_graphics_flag {
                GpuMode::Software
            } else {
                GpuMode::Auto
            },
            effective_mode: if safe_graphics_flag {
                GpuMode::Software
            } else {
                GpuMode::Auto
            },
            safe_graphics_flag,
            nvidia_detected: false,
            wayland_detected: false,
            crash_sentinel_stepped_down: false,
            env_vars_applied: Vec::new(),
            notice: None,
        }
    }

    #[cfg(target_os = "linux")]
    {
        let sentinel_path = sentinel_file_path();
        let previous_sentinel = sentinel_path.as_deref().and_then(read_sentinel);

        let env = GuardEnvironment {
            env_gpu_mode: std::env::var("BONDSMITH_GPU_MODE").ok(),
            safe_graphics_flag,
            has_nvidia: Path::new("/proc/driver/nvidia/version").exists()
                || Path::new("/dev/nvidia0").exists(),
            is_wayland: std::env::var_os("WAYLAND_DISPLAY").is_some(),
            existing_disable_dmabuf: std::env::var_os("WEBKIT_DISABLE_DMABUF_RENDERER").is_some(),
            existing_nv_disable_sync: std::env::var_os("__NV_DISABLE_EXPLICIT_SYNC").is_some(),
            previous_sentinel,
        };

        let report = evaluate_linux_guard(&env);

        // SAFETY: Called at the very top of `main()` before Tauri/GTK or any worker threads start.
        unsafe {
            for (k, v) in &report.env_vars_applied {
                std::env::set_var(k, v);
            }
        }

        let skip_sentinel = std::env::args()
            .any(|arg| arg == "--benchmark-startup" || arg == "--smoke-startup");

        if !skip_sentinel && let Some(path) = sentinel_path {
            write_sentinel(
                &path,
                &CrashSentinel {
                    pending: true,
                    mode: report.effective_mode,
                    launched_at_unix_secs: unix_now_secs(),
                },
            );
        }

        report
    }
}

/// Clears the crash sentinel after the window has survived for `CRASH_SENTINEL_WINDOW_SECS` (3s).
pub fn mark_launch_healthy(effective_mode: GpuMode) {
    #[cfg(target_os = "linux")]
    {
        if let Some(path) = sentinel_file_path() {
            write_sentinel(
                &path,
                &CrashSentinel {
                    pending: false,
                    mode: effective_mode,
                    launched_at_unix_secs: unix_now_secs(),
                },
            );
        }
    }
    #[cfg(not(target_os = "linux"))]
    {
        let _ = effective_mode;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn base_env() -> GuardEnvironment {
        GuardEnvironment {
            env_gpu_mode: None,
            safe_graphics_flag: false,
            has_nvidia: false,
            is_wayland: false,
            existing_disable_dmabuf: false,
            existing_nv_disable_sync: false,
            previous_sentinel: None,
        }
    }

    #[test]
    fn leaves_amd_intel_mesa_dmabuf_untouched_in_auto_mode() {
        let report = evaluate_linux_guard(&base_env());
        assert_eq!(report.effective_mode, GpuMode::Auto);
        assert!(report.env_vars_applied.is_empty());
        assert!(!report.crash_sentinel_stepped_down);
    }

    #[test]
    fn disables_dmabuf_and_explicit_sync_on_nvidia_wayland() {
        let mut env = base_env();
        env.has_nvidia = true;
        env.is_wayland = true;
        let report = evaluate_linux_guard(&env);
        assert_eq!(report.effective_mode, GpuMode::Auto);
        assert_eq!(
            report.env_vars_applied,
            vec![
                ("WEBKIT_DISABLE_DMABUF_RENDERER".into(), "1".into()),
                ("__NV_DISABLE_EXPLICIT_SYNC".into(), "1".into()),
            ]
        );
    }

    #[test]
    fn safe_graphics_forces_software_compositing() {
        let mut env = base_env();
        env.safe_graphics_flag = true;
        let report = evaluate_linux_guard(&env);
        assert_eq!(report.effective_mode, GpuMode::Software);
        assert_eq!(
            report.env_vars_applied,
            vec![
                ("WEBKIT_DISABLE_DMABUF_RENDERER".into(), "1".into()),
                ("WEBKIT_DISABLE_COMPOSITING_MODE".into(), "1".into()),
            ]
        );
    }

    #[test]
    fn crash_sentinel_steps_down_auto_to_no_dmabuf_to_software() {
        let mut env = base_env();
        env.previous_sentinel = Some(CrashSentinel {
            pending: true,
            mode: GpuMode::Auto,
            launched_at_unix_secs: 100,
        });
        let r1 = evaluate_linux_guard(&env);
        assert!(r1.crash_sentinel_stepped_down);
        assert_eq!(r1.effective_mode, GpuMode::NoDmabuf);
        assert_eq!(
            r1.env_vars_applied,
            vec![("WEBKIT_DISABLE_DMABUF_RENDERER".into(), "1".into())]
        );

        env.previous_sentinel = Some(CrashSentinel {
            pending: true,
            mode: GpuMode::NoDmabuf,
            launched_at_unix_secs: 105,
        });
        let r2 = evaluate_linux_guard(&env);
        assert!(r2.crash_sentinel_stepped_down);
        assert_eq!(r2.effective_mode, GpuMode::Software);
        assert_eq!(r2.env_vars_applied.len(), 2);
    }

    #[test]
    fn explicit_dmabuf_override_bypasses_nvidia_and_sentinel() {
        let mut env = base_env();
        env.env_gpu_mode = Some("dmabuf".into());
        env.has_nvidia = true;
        env.is_wayland = true;
        env.previous_sentinel = Some(CrashSentinel {
            pending: true,
            mode: GpuMode::Auto,
            launched_at_unix_secs: 100,
        });
        let report = evaluate_linux_guard(&env);
        assert_eq!(report.effective_mode, GpuMode::Dmabuf);
        assert!(report.env_vars_applied.is_empty());
        assert!(!report.crash_sentinel_stepped_down);
    }
}
