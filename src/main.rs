// Copyright (C) 2026 CRV Science Network (https://crvscience.com)
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// This program is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with this program.  If not, see <https://gnu.org>.

#![cfg_attr(not(debug_assertions), windows_subsystem = "windows")]
#![deny(unsafe_code)]

//! Unified CLI + Native GUI entrypoint for the ITME v23.0 (`v2.3.0`) Rust Simulation.

use itme_evolution_sim::console::{run_headless, ConsoleOptions};
use itme_evolution_sim::organisms::OrganismKind;
use itme_evolution_sim::regimes::RegimeId;
use std::env;
use std::process;

#[cfg(windows)]
#[allow(unsafe_code)]
fn attach_parent_console_if_cli() {
    if env::args_os().len() > 1 {
        extern "system" {
            fn AttachConsole(dw_process_id: u32) -> i32;
        }
        // Attach to parent console (ATTACH_PARENT_PROCESS = u32::MAX) when launched with CLI args.
        unsafe {
            let _ = AttachConsole(u32::MAX);
        }
    }
}

#[cfg(not(windows))]
fn attach_parent_console_if_cli() {}

fn print_help() {
    println!(
        "\
ITME v23.0 (v2.3.0) Continuous 4.25 Ga Hadean-to-Gaia Multi-Epoch Grand Trajectory & Full ETI Engine
Simulates Molecular (RNA/DNA/Protein), Hominid, and AI substrates across 13 emergent regimes
with anaerobic reductive evolution of aerobic mitochondria into genome-less H2-producing
hydrogenosomes and minimalist ISC-retaining mitosomes (plus bacterial cytosolic SUF rescue to
Monocercomonoides-like MRO->0), apicoplasts, kleptoplasty, 1°/2°/3° endosymbiosis, and eNewick/SVG.

USAGE:
    cargo run --release                          Launch interactive MRO + Apicoplast + Symbiogenesis GUI
    cargo run --release -- --headless [OPTIONS]  Run headless console simulation

OPTIONS:
    --headless, --console         Run in terminal console mode (no display server required)
    --grand-trajectory            Run continuous 4.25 Ga 8-epoch grand trajectory benchmark in headless mode
    --gui                         Force native desktop GUI mode
    --screenshot <FILE>           Render 1600x1000 offscreen GPU screenshot to PNG and exit
    --screenshot-view <1|2|3|4>   Select screenshot view preset (1=Main Menu, 2=Molecular, 3=AI, 4=Biosphere) [default: 1]
    --organism <SLUG>             Select `rna`, `hominid`, `ai`, or `all` [default: all]
    --regime <CODE>               Select `all` (13 regimes) or a specific code (`0.0`, `0.5`, `1.0`,
                                  `1.5-AA`, `1.5-RP`, `2.0-EC`, `2.0-BAL`, `2.0-QS`, `3.0-DAR`,
                                  `3.0-CUL`, `3.5-SYM`, `4.0-ENG`, `4.0-AUT`) [default: all]
    --steps <N>                   Simulation ticks per regime in headless mode [default: 24]
    --seed <U64>                  Deterministic Xoshiro256** PRNG seed [default: 20250813]
    --no-ascii-3d                 Omit inline 3D ASCII & spatial map projections in console output
    --export-csv <FILE>           Export step-by-step ITME v2.3.0 telemetry table to CSV
    --export-epoch-summary-json <FILE>  Export 8-epoch habitability & biodiversity turnover comparative JSON
    --export-epoch-summary-csv <FILE>   Export 8-epoch habitability & biodiversity turnover comparative CSV
    --sweep-seeds <N>                   Run N-seed baseline/geothermal/extractive sensitivity sweep (implies --headless)
    --export-sensitivity-json <FILE>    Export multi-seed planetary sensitivity sweep JSON
    --export-sensitivity-csv <FILE>     Export multi-seed planetary sensitivity sweep CSV
    --export-svg <FILE>           Export 3D/2D projected structural stage atlas to SVG
    --export-newick <FILE>        Export Extended Newick (eNewick #H + MRO/APICO/KLEPTO NHX) networks
    --export-phylo-svg <FILE>     Export anastomosing SVG phylogram (Mito->Hydro, Hydro->MitoS & MRO->0)
    --export-phylo-audit-json <FILE>    Export reticulate phylogeny, MRO/EGT & Price-equation audit JSON
    --export-phylo-audit-csv <FILE>     Export reticulate phylogeny, MRO/EGT & Price-equation audit CSV
    --export-spatial-audit-json <FILE>  Export spatial biodiversity, Whittaker beta & Moran's I audit JSON
    --export-spatial-audit-csv <FILE>   Export spatial biodiversity, Whittaker beta & Moran's I audit CSV
    --export-thermo-audit-json <FILE>   Export thermodynamic exergy, Landauer efficiency & planetary boundary audit JSON
    --export-thermo-audit-csv <FILE>    Export thermodynamic exergy, Landauer efficiency & planetary boundary audit CSV
    --export-criticality-json <FILE>    Export early-warning signals (AR1/Kendall tau) & Pettitt regime-shift criticality audit JSON
    --export-criticality-csv <FILE>     Export early-warning signals (AR1/Kendall tau) & Pettitt regime-shift criticality audit CSV
    --export-selection-audit-json <FILE>  Export multilevel Price selection partitioning, Crow I, Fisher rate & ETI policing audit JSON
    --export-selection-audit-csv <FILE>   Export multilevel Price selection partitioning & per-clade fitness/leverage CSV
    --export-macroevo-audit-json <FILE>   Export macroevolutionary LTT, Pybus-Harvey gamma, Colless/Sackin balance, Van Valen CV & 4x4 trophic Markov audit JSON
    --export-macroevo-audit-csv <FILE>    Export Lineage-Through-Time (LTT) & Foote per-capita origination/extinction turnover CSV
    -V, --version                 Print version information and exit
    -h, --help                    Print this help message"
    );
}

fn main() {
    attach_parent_console_if_cli();
    let args: Vec<String> = env::args().skip(1).collect();
    let mut headless = false;
    let mut force_gui = false;
    let mut screenshot_path: Option<String> = None;
    #[cfg_attr(not(feature = "gui"), allow(unused_variables, unused_assignments))]
    let mut screenshot_view: u8 = 1;
    let mut opts = ConsoleOptions::default();

    let mut i = 0usize;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => {
                print_help();
                return;
            }
            "-V" | "--version" => {
                println!("itme_evolution_sim {}", env!("CARGO_PKG_VERSION"));
                return;
            }
            "--headless" | "--console" => {
                headless = true;
            }
            "--grand-trajectory" => {
                headless = true;
                opts.grand_trajectory = true;
            }
            "--gui" => {
                force_gui = true;
            }
            "--no-ascii-3d" => {
                opts.show_ascii_3d = false;
            }
            "--organism" => {
                i += 1;
                let Some(val) = args.get(i) else {
                    eprintln!("Error: --organism requires a value (`rna`, `hominid`, `ai`, or `all`).");
                    process::exit(2);
                };
                if val.eq_ignore_ascii_case("all") {
                    opts.organisms = OrganismKind::ALL.to_vec();
                } else if let Some(org) = OrganismKind::from_slug(val) {
                    opts.organisms = vec![org];
                } else {
                    eprintln!("Error: unknown organism '{val}'. Expected `rna`, `hominid`, `ai`, or `all`.");
                    process::exit(2);
                }
            }
            "--regime" => {
                i += 1;
                let Some(val) = args.get(i) else {
                    eprintln!("Error: --regime requires a regime code or `all`.");
                    process::exit(2);
                };
                if val.eq_ignore_ascii_case("all") {
                    opts.regimes = RegimeId::ALL.to_vec();
                } else if let Some(reg) = RegimeId::from_slug(val) {
                    opts.regimes = vec![reg];
                } else {
                    eprintln!("Error: unknown regime '{val}'. Run `--help` for valid codes.");
                    process::exit(2);
                }
            }
            "--steps" => {
                i += 1;
                let Some(val) = args.get(i) else {
                    eprintln!("Error: --steps requires an integer.");
                    process::exit(2);
                };
                opts.steps_per_regime = val
                    .parse::<usize>()
                    .unwrap_or_else(|_| {
                        eprintln!("Error: invalid --steps integer '{val}'.");
                        process::exit(2);
                    })
                    .max(1);
            }
            "--seed" => {
                i += 1;
                let Some(val) = args.get(i) else {
                    eprintln!("Error: --seed requires an unsigned integer.");
                    process::exit(2);
                };
                opts.seed = val.parse::<u64>().unwrap_or_else(|_| {
                    eprintln!("Error: invalid --seed integer '{val}'.");
                    process::exit(2);
                });
            }
            "--export-csv" => {
                i += 1;
                let Some(val) = args.get(i) else {
                    eprintln!("Error: --export-csv requires a file path.");
                    process::exit(2);
                };
                opts.csv_path = Some(val.clone());
            }
            "--export-epoch-summary-json" => {
                i += 1;
                let Some(val) = args.get(i) else {
                    eprintln!("Error: --export-epoch-summary-json requires a file path.");
                    process::exit(2);
                };
                opts.epoch_summary_json_path = Some(val.clone());
            }
            "--export-epoch-summary-csv" => {
                i += 1;
                let Some(val) = args.get(i) else {
                    eprintln!("Error: --export-epoch-summary-csv requires a file path.");
                    process::exit(2);
                };
                opts.epoch_summary_csv_path = Some(val.clone());
            }
            "--sweep-seeds" => {
                i += 1;
                let Some(val) = args.get(i) else {
                    eprintln!("Error: --sweep-seeds requires an integer count (1..=32).");
                    process::exit(2);
                };
                let parsed = val.parse::<usize>().unwrap_or_else(|_| {
                    eprintln!("Error: invalid --sweep-seeds integer '{val}'.");
                    process::exit(2);
                });
                opts.sweep_seeds = Some(parsed.clamp(1, 32));
                headless = true;
            }
            "--export-sensitivity-json" => {
                i += 1;
                let Some(val) = args.get(i) else {
                    eprintln!("Error: --export-sensitivity-json requires a file path.");
                    process::exit(2);
                };
                opts.sensitivity_json_path = Some(val.clone());
            }
            "--export-sensitivity-csv" => {
                i += 1;
                let Some(val) = args.get(i) else {
                    eprintln!("Error: --export-sensitivity-csv requires a file path.");
                    process::exit(2);
                };
                opts.sensitivity_csv_path = Some(val.clone());
            }
            "--export-svg" => {
                i += 1;
                let Some(val) = args.get(i) else {
                    eprintln!("Error: --export-svg requires a file path.");
                    process::exit(2);
                };
                opts.svg_path = Some(val.clone());
            }
            "--export-newick" => {
                i += 1;
                let Some(val) = args.get(i) else {
                    eprintln!("Error: --export-newick requires a file path.");
                    process::exit(2);
                };
                opts.newick_path = Some(val.clone());
            }
            "--export-phylo-svg" => {
                i += 1;
                let Some(val) = args.get(i) else {
                    eprintln!("Error: --export-phylo-svg requires a file path.");
                    process::exit(2);
                };
                opts.phylo_svg_path = Some(val.clone());
            }
            "--export-phylo-audit-json" => {
                i += 1;
                let Some(val) = args.get(i) else {
                    eprintln!("Error: --export-phylo-audit-json requires a file path.");
                    process::exit(2);
                };
                opts.phylo_audit_json_path = Some(val.clone());
            }
            "--export-phylo-audit-csv" => {
                i += 1;
                let Some(val) = args.get(i) else {
                    eprintln!("Error: --export-phylo-audit-csv requires a file path.");
                    process::exit(2);
                };
                opts.phylo_audit_csv_path = Some(val.clone());
            }
            "--export-spatial-audit-json" => {
                i += 1;
                let Some(val) = args.get(i) else {
                    eprintln!("Error: --export-spatial-audit-json requires a file path.");
                    process::exit(2);
                };
                opts.spatial_audit_json_path = Some(val.clone());
            }
            "--export-spatial-audit-csv" => {
                i += 1;
                let Some(val) = args.get(i) else {
                    eprintln!("Error: --export-spatial-audit-csv requires a file path.");
                    process::exit(2);
                };
                opts.spatial_audit_csv_path = Some(val.clone());
            }
            "--export-thermo-audit-json" => {
                i += 1;
                let Some(val) = args.get(i) else {
                    eprintln!("Error: --export-thermo-audit-json requires a file path.");
                    process::exit(2);
                };
                opts.thermo_audit_json_path = Some(val.clone());
            }
            "--export-thermo-audit-csv" => {
                i += 1;
                let Some(val) = args.get(i) else {
                    eprintln!("Error: --export-thermo-audit-csv requires a file path.");
                    process::exit(2);
                };
                opts.thermo_audit_csv_path = Some(val.clone());
            }
            "--export-criticality-json" => {
                i += 1;
                let Some(val) = args.get(i) else {
                    eprintln!("Error: --export-criticality-json requires a file path.");
                    process::exit(2);
                };
                opts.criticality_audit_json_path = Some(val.clone());
            }
            "--export-criticality-csv" => {
                i += 1;
                let Some(val) = args.get(i) else {
                    eprintln!("Error: --export-criticality-csv requires a file path.");
                    process::exit(2);
                };
                opts.criticality_audit_csv_path = Some(val.clone());
            }
            "--export-selection-audit-json" => {
                i += 1;
                let Some(val) = args.get(i) else {
                    eprintln!("Error: --export-selection-audit-json requires a file path.");
                    process::exit(2);
                };
                opts.selection_audit_json_path = Some(val.clone());
            }
            "--export-selection-audit-csv" => {
                i += 1;
                let Some(val) = args.get(i) else {
                    eprintln!("Error: --export-selection-audit-csv requires a file path.");
                    process::exit(2);
                };
                opts.selection_audit_csv_path = Some(val.clone());
            }
            "--export-macroevo-audit-json" => {
                i += 1;
                let Some(val) = args.get(i) else {
                    eprintln!("Error: --export-macroevo-audit-json requires a file path.");
                    process::exit(2);
                };
                opts.macroevo_audit_json_path = Some(val.clone());
            }
            "--export-macroevo-audit-csv" => {
                i += 1;
                let Some(val) = args.get(i) else {
                    eprintln!("Error: --export-macroevo-audit-csv requires a file path.");
                    process::exit(2);
                };
                opts.macroevo_audit_csv_path = Some(val.clone());
            }
            "--screenshot" => {
                i += 1;
                let Some(val) = args.get(i) else {
                    eprintln!("Error: --screenshot requires an output PNG file path.");
                    process::exit(2);
                };
                screenshot_path = Some(val.clone());
            }
            "--screenshot-view" => {
                i += 1;
                let Some(val) = args.get(i) else {
                    eprintln!("Error: --screenshot-view requires a view index (1, 2, 3, or 4).");
                    process::exit(2);
                };
                screenshot_view = val.parse::<u8>().unwrap_or_else(|_| {
                    eprintln!("Error: invalid --screenshot-view value '{val}' (expected 1, 2, 3, or 4).");
                    process::exit(2);
                });
            }
            other => {
                eprintln!("Unknown flag '{other}'. Run with `--help` for usage.");
                process::exit(2);
            }
        }
        i += 1;
    }

    if let Some(ref out_path) = screenshot_path {
        #[cfg(feature = "gui")]
        {
            if let Err(err) =
                itme_evolution_sim::gui::run_screenshot(out_path, opts.seed, screenshot_view)
            {
                eprintln!("Offscreen screenshot capture error: {err}");
                process::exit(1);
            }
            return;
        }
        #[cfg(not(feature = "gui"))]
        {
            let _ = (out_path, screenshot_view);
            eprintln!("Error: --screenshot requires `--features gui`.");
            process::exit(1);
        }
    }

    if headless && !force_gui {
        if let Err(err) = run_headless(&opts) {
            eprintln!("Headless simulation error: {err}");
            process::exit(1);
        }
        return;
    }

    #[cfg(feature = "gui")]
    {
        if let Err(err) = itme_evolution_sim::gui::run_gui(opts.seed) {
            eprintln!(
                "Notice: Native GUI could not initialize ({err}). Falling back to headless console mode...\n"
            );
            if let Err(e2) = run_headless(&opts) {
                eprintln!("Headless fallback failed: {e2}");
                process::exit(1);
            }
        }
    }

    #[cfg(not(feature = "gui"))]
    {
        let _ = force_gui;
        println!("Built without `gui` feature; executing headless console mode.");
        if let Err(err) = run_headless(&opts) {
            eprintln!("Headless simulation error: {err}");
            process::exit(1);
        }
    }
}
