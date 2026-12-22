//! `Instant` / `SystemTime` backed by a clock the host installs with [`set_clock`].

pub use std::time::*;

use std::sync::OnceLock;

static CLOCK: OnceLock<fn() -> f64> = OnceLock::new();

/// Installs the source of "milliseconds since the Unix epoch" (`Date.now()` in the browser). Only
/// the first call has an effect. Until then every reading is 0.
pub fn set_clock(now_ms: fn() -> f64) {
    let _ = CLOCK.set(now_ms);
}

fn now() -> Duration {
    let ms = CLOCK.get().map_or(0.0, |clock| clock());
    Duration::try_from_secs_f64(ms / 1000.0).unwrap_or_default()
}

/// Start of the Unix epoch.
pub const UNIX_EPOCH: SystemTime = SystemTime(Duration::ZERO);

/// Elapsed-time measurements; saturates at zero if the wall clock is set back.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Instant(Duration);

impl Instant {
    #[must_use]
    pub fn now() -> Self {
        Self(now())
    }

    #[must_use]
    pub fn elapsed(&self) -> Duration {
        now().saturating_sub(self.0)
    }

    #[must_use]
    pub fn duration_since(&self, earlier: Self) -> Duration {
        self.0.saturating_sub(earlier.0)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct SystemTime(Duration);

impl SystemTime {
    pub const UNIX_EPOCH: Self = UNIX_EPOCH;

    #[must_use]
    pub fn now() -> Self {
        Self(now())
    }

    /// # Errors
    /// `earlier` is later than `self`.
    pub fn duration_since(&self, earlier: Self) -> Result<Duration, ClockWentBackwards> {
        self.0.checked_sub(earlier.0).ok_or(ClockWentBackwards)
    }
}

/// Stand-in for `std::time::SystemTimeError`, which cannot be constructed outside `std`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ClockWentBackwards;

impl std::fmt::Display for ClockWentBackwards {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("second time provided was later than self")
    }
}

impl std::error::Error for ClockWentBackwards {}
