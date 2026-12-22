//! Generates the `plugin:bondsmith|*` ACL permissions (`allow-<command>` / `deny-<command>`).

const COMMANDS: &[&str] = include!("src/command_list.rs");

fn main() {
    tauri_plugin::Builder::new(COMMANDS).build();
}
