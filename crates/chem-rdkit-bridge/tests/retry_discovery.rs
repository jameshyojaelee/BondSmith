//! Verifies that a failed `chem_rdkit_bridge::bridge()` discovery attempt does NOT permanently
//! poison subsequent calls (separate integration binary so mutating `BONDSMITH_RDKIT_LIB` has
//! no concurrent test threads in this process).

#![allow(unsafe_code)]

use chem_rdkit_bridge::{BridgeError, LIB_ENV_VAR};

#[test]
fn failed_bridge_discovery_retries_cleanly_without_poisoning() {
    let dir = std::env::temp_dir().join(format!(
        "bondsmith-rdkit-retry-test-{}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();

    let bad1 = dir.join("dummy_first_not_a_lib.dylib");
    let bad2 = dir.join("dummy_second_not_a_lib.dylib");
    std::fs::write(&bad1, b"not a valid shared library 1").unwrap();
    std::fs::write(&bad2, b"not a valid shared library 2").unwrap();

    let prev = std::env::var_os(LIB_ENV_VAR);

    // Attempt 1: points at `bad1`, must fail and leave `is_loaded() == false`.
    // SAFETY: single-test integration binary; no other threads read env vars concurrently.
    unsafe {
        std::env::set_var(LIB_ENV_VAR, &bad1);
    }
    let err1 = chem_rdkit_bridge::bridge().expect_err("dummy file 1 must fail to load");
    assert!(
        !chem_rdkit_bridge::is_loaded(),
        "failed load must not mark bridge as loaded"
    );
    let msg1 = match err1 {
        BridgeError::Unavailable(m) => m,
        other => panic!("expected BridgeError::Unavailable, got {other:?}"),
    };
    assert!(
        msg1.contains("dummy_first_not_a_lib"),
        "first error should reference first bad path: {msg1}"
    );

    // Attempt 2: switch `BONDSMITH_RDKIT_LIB` to `bad2`. If failure had been cached in OnceLock,
    // we would still see `dummy_first_not_a_lib` instead of retrying discovery with `bad2`.
    // SAFETY: single-test integration binary; no other threads read env vars concurrently.
    unsafe {
        std::env::set_var(LIB_ENV_VAR, &bad2);
    }
    let err2 = chem_rdkit_bridge::bridge().expect_err("dummy file 2 must fail to load");
    assert!(!chem_rdkit_bridge::is_loaded());
    let msg2 = match err2 {
        BridgeError::Unavailable(m) => m,
        other => panic!("expected BridgeError::Unavailable, got {other:?}"),
    };
    assert!(
        msg2.contains("dummy_second_not_a_lib"),
        "second attempt must retry discovery rather than returning cached first error: {msg2}"
    );
    assert_ne!(msg1, msg2);

    // Restore original environment and clean up temp files.
    // SAFETY: single-test integration binary; no other threads read env vars concurrently.
    unsafe {
        match prev {
            Some(v) => std::env::set_var(LIB_ENV_VAR, v),
            None => std::env::remove_var(LIB_ENV_VAR),
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
}
