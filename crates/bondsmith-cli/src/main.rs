//! Headless `bondsmith` CLI binary (std-only argument parser, zero external CLI dependencies).

use std::env;
use std::path::PathBuf;
use std::process::ExitCode;

use bondsmith_cli::{
    CliError, VaultIndex, VaultQuery, audit_path, compile_si_from_study_path, diff_paths,
    run_batch,
};
use chem_model::to_canonical_json_string;

const USAGE: &str = "\
bondsmith — Headless chemistry, NMR DSP, PhD Vault, audit, diff & SI compiler

USAGE:
  bondsmith vault index <dir> --index <path> [--json]
  bondsmith vault search --index <path> [--query <text>] [--notebook <id>]
                         [--nucleus <nuc>] [--formula <formula>] [--solvent <solv>]
                         [--exp2d <type>] [--smiles <smiles>] [--limit <n>] [--json]
  bondsmith batch <dir> [--macro <file>] [--out-json <file>]
  bondsmith audit <study_json_or_chemz> [--json]
  bondsmith diff <study_a> <study_b> [--json]
  bondsmith compile-si <study> --out-pdf <pdf> [--out-docx <docx>] [--out-sty <sty>]
  bondsmith --help | --version

EXIT CODES:
  0  Success (or audit passed with zero hard blockers)
  1  Invalid arguments, I/O error, or processing failure
  2  Pre-submission audit found one or more hard blockers
";

fn main() -> ExitCode {
    let args: Vec<String> = env::args().skip(1).collect();
    match dispatch(&args) {
        Ok(code) => ExitCode::from(code),
        Err(msg) => {
            eprintln!("error: {msg}");
            ExitCode::from(1)
        }
    }
}

fn dispatch(args: &[String]) -> Result<u8, String> {
    let Some(cmd) = args.first().map(String::as_str) else {
        print!("{USAGE}");
        return Ok(0);
    };

    match cmd {
        "-h" | "--help" | "help" => {
            print!("{USAGE}");
            Ok(0)
        }
        "-V" | "--version" | "version" => {
            println!("bondsmith {}", env!("CARGO_PKG_VERSION"));
            Ok(0)
        }
        "vault" => cmd_vault(&args[1..]),
        "batch" => cmd_batch(&args[1..]),
        "audit" => cmd_audit(&args[1..]),
        "diff" => cmd_diff(&args[1..]),
        "compile-si" => cmd_compile_si(&args[1..]),
        other => Err(format!(
            "unknown subcommand `{other}` (run `bondsmith --help`)"
        )),
    }
}

fn next_val<'a>(args: &'a [String], i: &mut usize, flag: &str) -> Result<&'a str, String> {
    *i += 1;
    args.get(*i)
        .map(String::as_str)
        .ok_or_else(|| format!("missing value for `{flag}`"))
}

fn cmd_vault(args: &[String]) -> Result<u8, String> {
    let Some(sub) = args.first().map(String::as_str) else {
        return Err("expected `vault index` or `vault search`".to_owned());
    };
    match sub {
        "index" => cmd_vault_index(&args[1..]),
        "search" => cmd_vault_search(&args[1..]),
        other => Err(format!("unknown `vault` subcommand `{other}`")),
    }
}

fn cmd_vault_index(args: &[String]) -> Result<u8, String> {
    let mut dir: Option<PathBuf> = None;
    let mut index_path: Option<PathBuf> = None;
    let mut json_out = false;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--index" | "-i" => {
                index_path = Some(PathBuf::from(next_val(args, &mut i, "--index")?));
            }
            "--json" => json_out = true,
            flag if flag.starts_with('-') => {
                return Err(format!("unknown option `{flag}` for `vault index`"));
            }
            pos => {
                if dir.is_none() {
                    dir = Some(PathBuf::from(pos));
                } else {
                    return Err(format!("unexpected positional argument `{pos}`"));
                }
            }
        }
        i += 1;
    }

    let dir = dir.ok_or_else(|| "missing `<dir>` for `vault index`".to_owned())?;
    let index_path =
        index_path.ok_or_else(|| "missing required `--index <path>` for `vault index`".to_owned())?;

    let index = VaultIndex::build(&dir).map_err(|e| e.to_string())?;
    index.save_gzip(&index_path).map_err(|e| e.to_string())?;

    if json_out {
        let json = to_canonical_json_string(&index.stats).map_err(|e| e.to_string())?;
        print!("{json}");
    } else {
        println!(
            "Indexed {} entries (structures={}, nmr1d={}, nmr2d={}, headers_read={}, binary_opened={}) in {} ms -> {}",
            index.entries.len(),
            index.stats.structures_indexed,
            index.stats.nmr_1d_indexed,
            index.stats.nmr_2d_indexed,
            index.stats.text_headers_read,
            index.stats.binary_nmr_files_opened,
            index.stats.index_duration_ms,
            index_path.display()
        );
    }
    Ok(0)
}

fn cmd_vault_search(args: &[String]) -> Result<u8, String> {
    let mut index_path: Option<PathBuf> = None;
    let mut query = VaultQuery::default();
    let mut json_out = false;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--index" | "-i" => {
                index_path = Some(PathBuf::from(next_val(args, &mut i, "--index")?));
            }
            "--query" | "-q" => {
                query.text = Some(next_val(args, &mut i, "--query")?.to_owned());
            }
            "--notebook" => {
                query.notebook_id = Some(next_val(args, &mut i, "--notebook")?.to_owned());
            }
            "--nucleus" => {
                query.nucleus = Some(next_val(args, &mut i, "--nucleus")?.to_owned());
            }
            "--formula" => {
                query.formula = Some(next_val(args, &mut i, "--formula")?.to_owned());
            }
            "--solvent" => {
                query.solvent = Some(next_val(args, &mut i, "--solvent")?.to_owned());
            }
            "--exp2d" => {
                query.experiment_2d = Some(next_val(args, &mut i, "--exp2d")?.to_owned());
            }
            "--smiles" => {
                query.smiles = Some(next_val(args, &mut i, "--smiles")?.to_owned());
            }
            "--limit" => {
                let raw = next_val(args, &mut i, "--limit")?;
                let lim: usize = raw
                    .parse()
                    .map_err(|_| format!("invalid integer for `--limit`: `{raw}`"))?;
                query.limit = Some(lim);
            }
            "--json" => json_out = true,
            flag if flag.starts_with('-') => {
                return Err(format!("unknown option `{flag}` for `vault search`"));
            }
            pos => {
                return Err(format!("unexpected positional argument `{pos}`"));
            }
        }
        i += 1;
    }

    let index_path = index_path
        .ok_or_else(|| "missing required `--index <path>` for `vault search`".to_owned())?;
    let index = VaultIndex::load_gzip(&index_path).map_err(|e| e.to_string())?;
    let res = index.search(&query).map_err(|e| e.to_string())?;

    if json_out {
        let json = to_canonical_json_string(&res).map_err(|e| e.to_string())?;
        print!("{json}");
    } else {
        println!(
            "Found {} match(es) across {} entries in {:.3} ms:",
            res.total_matches,
            res.total_entries_scanned,
            res.elapsed_us as f64 / 1000.0
        );
        for hit in &res.hits {
            let title = hit.title.as_deref().unwrap_or("-");
            let formula = hit.formula.as_deref().unwrap_or("-");
            let nuc = hit.nucleus.as_deref().unwrap_or("-");
            let solv = hit.solvent.as_deref().unwrap_or("-");
            println!(
                "  [{}] {} | title={} | formula={} | nuc={} | solvent={}",
                hit.format, hit.rel_path, title, formula, nuc, solv
            );
        }
    }
    Ok(0)
}

fn cmd_batch(args: &[String]) -> Result<u8, String> {
    let mut dir: Option<PathBuf> = None;
    let mut macro_path: Option<PathBuf> = None;
    let mut out_json: Option<PathBuf> = None;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--macro" | "-m" => {
                macro_path = Some(PathBuf::from(next_val(args, &mut i, "--macro")?));
            }
            "--out-json" | "-o" => {
                out_json = Some(PathBuf::from(next_val(args, &mut i, "--out-json")?));
            }
            flag if flag.starts_with('-') => {
                return Err(format!("unknown option `{flag}` for `batch`"));
            }
            pos => {
                if dir.is_none() {
                    dir = Some(PathBuf::from(pos));
                } else {
                    return Err(format!("unexpected positional argument `{pos}`"));
                }
            }
        }
        i += 1;
    }

    let dir = dir.ok_or_else(|| "missing `<dir>` for `batch`".to_owned())?;
    let summary = run_batch(&dir, macro_path.as_deref(), out_json.as_deref())
        .map_err(|e: CliError| e.to_string())?;
    let json = to_canonical_json_string(&summary).map_err(|e| e.to_string())?;
    print!("{json}");
    Ok(0)
}

fn cmd_audit(args: &[String]) -> Result<u8, String> {
    let mut input_path: Option<PathBuf> = None;
    let mut json_out = false;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--json" => json_out = true,
            flag if flag.starts_with('-') => {
                return Err(format!("unknown option `{flag}` for `audit`"));
            }
            pos => {
                if input_path.is_none() {
                    input_path = Some(PathBuf::from(pos));
                } else {
                    return Err(format!("unexpected positional argument `{pos}`"));
                }
            }
        }
        i += 1;
    }

    let input_path = input_path
        .ok_or_else(|| "missing `<study_json_or_chemz>` for `audit`".to_owned())?;
    let (report, cli_report) = audit_path(&input_path).map_err(|e| e.to_string())?;

    if json_out {
        let json = to_canonical_json_string(&cli_report).map_err(|e| e.to_string())?;
        print!("{json}");
    } else {
        print!("{}", report.audit_summary_markdown);
    }

    if report.is_submittable { Ok(0) } else { Ok(2) }
}

fn cmd_diff(args: &[String]) -> Result<u8, String> {
    let mut path_a: Option<PathBuf> = None;
    let mut path_b: Option<PathBuf> = None;
    let mut json_out = false;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--json" => json_out = true,
            flag if flag.starts_with('-') => {
                return Err(format!("unknown option `{flag}` for `diff`"));
            }
            pos => {
                if path_a.is_none() {
                    path_a = Some(PathBuf::from(pos));
                } else if path_b.is_none() {
                    path_b = Some(PathBuf::from(pos));
                } else {
                    return Err(format!("unexpected positional argument `{pos}`"));
                }
            }
        }
        i += 1;
    }

    let path_a = path_a.ok_or_else(|| "missing `<study_a>` for `diff`".to_owned())?;
    let path_b = path_b.ok_or_else(|| "missing `<study_b>` for `diff`".to_owned())?;

    let diff = diff_paths(&path_a, &path_b).map_err(|e| e.to_string())?;
    if json_out {
        let json = diff.to_canonical_json().map_err(|e| e.to_string())?;
        print!("{json}");
    } else {
        print!("{}", diff.to_markdown());
    }
    Ok(0)
}

fn cmd_compile_si(args: &[String]) -> Result<u8, String> {
    let mut study_path: Option<PathBuf> = None;
    let mut out_pdf: Option<PathBuf> = None;
    let mut out_docx: Option<PathBuf> = None;
    let mut out_sty: Option<PathBuf> = None;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--out-pdf" => {
                out_pdf = Some(PathBuf::from(next_val(args, &mut i, "--out-pdf")?));
            }
            "--out-docx" => {
                out_docx = Some(PathBuf::from(next_val(args, &mut i, "--out-docx")?));
            }
            "--out-sty" => {
                out_sty = Some(PathBuf::from(next_val(args, &mut i, "--out-sty")?));
            }
            flag if flag.starts_with('-') => {
                return Err(format!("unknown option `{flag}` for `compile-si`"));
            }
            pos => {
                if study_path.is_none() {
                    study_path = Some(PathBuf::from(pos));
                } else {
                    return Err(format!("unexpected positional argument `{pos}`"));
                }
            }
        }
        i += 1;
    }

    let study_path = study_path.ok_or_else(|| "missing `<study>` for `compile-si`".to_owned())?;
    let out_pdf =
        out_pdf.ok_or_else(|| "missing required `--out-pdf <pdf>` for `compile-si`".to_owned())?;

    let summary = compile_si_from_study_path(
        &study_path,
        &out_pdf,
        out_docx.as_deref(),
        out_sty.as_deref(),
    )
    .map_err(|e| e.to_string())?;
    let json = to_canonical_json_string(&summary).map_err(|e| e.to_string())?;
    print!("{json}");
    Ok(0)
}
