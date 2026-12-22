//! The BMRB spectra (CC0) behind the NMR lab example and the sample list, put where the desktop
//! app would find them on disk.

use std::fs;
use std::io;
use std::path::Path;

/// `EngineCore::discover_bmrb_samples_dir` in the browser.
pub const DIR: &str = "/samples/bmrb";

macro_rules! sample {
    ($name:literal) => {
        (
            $name,
            [
                ("acqus", sample!($name, "acqus")),
                ("fid", sample!($name, "fid")),
                ("pdata/1/procs", sample!($name, "pdata/1/procs")),
            ],
        )
    };
    ($name:literal, $file:literal) => {
        include_bytes!(concat!(
            "../../../tests/oracle/fixtures/bmrb/",
            $name,
            "/",
            $file
        ))
        .as_slice()
    };
}

pub fn mount() -> io::Result<()> {
    for (name, files) in [
        sample!("bmse000427_1H"),
        sample!("bmse000427_DEPT135"),
        sample!("bmse000001_13C"),
    ] {
        let dir = Path::new(DIR).join(name);
        fs::create_dir_all(dir.join("pdata/1"))?;
        for (file, contents) in files {
            fs::write(dir.join(file), contents)?;
        }
    }
    Ok(())
}
