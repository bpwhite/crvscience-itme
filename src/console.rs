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

//! Headless console mode (`--headless`) for the ITME v12.0 (`v1.2.0`) Anaerobic Mitochondrial
//! Reduction (`Hydrogenosomes` & `Mitosomes`), Apicoplast, Kleptoplasty & Serial Endosymbiosis Engine.

use crate::engine::{SimulationMode, SimulationWorld};
use crate::geometry::{render_ascii_3d, render_stage_atlas_svg, Camera3D};
use crate::model::TrophicGuild;
use crate::organisms::OrganismKind;
use crate::regimes::RegimeId;
use crate::spatial::render_ascii_spatial_grid;
use std::fs;
use std::io;
use std::path::Path;

#[derive(Clone, Debug)]
pub struct ConsoleOptions {
    pub organisms: Vec<OrganismKind>,
    pub regimes: Vec<RegimeId>,
    pub steps_per_regime: usize,
    pub seed: u64,
    pub show_ascii_3d: bool,
    pub csv_path: Option<String>,
    pub epoch_summary_json_path: Option<String>,
    pub epoch_summary_csv_path: Option<String>,
    pub sensitivity_json_path: Option<String>,
    pub sensitivity_csv_path: Option<String>,
    pub sweep_seeds: Option<usize>,
    pub svg_path: Option<String>,
    pub newick_path: Option<String>,
    pub phylo_svg_path: Option<String>,
    pub phylo_audit_json_path: Option<String>,
    pub phylo_audit_csv_path: Option<String>,
    pub spatial_audit_json_path: Option<String>,
    pub spatial_audit_csv_path: Option<String>,
    pub thermo_audit_json_path: Option<String>,
    pub thermo_audit_csv_path: Option<String>,
    pub criticality_audit_json_path: Option<String>,
    pub criticality_audit_csv_path: Option<String>,
    pub selection_audit_json_path: Option<String>,
    pub selection_audit_csv_path: Option<String>,
    pub macroevo_audit_json_path: Option<String>,
    pub macroevo_audit_csv_path: Option<String>,
    pub grand_trajectory: bool,
}

impl Default for ConsoleOptions {
    fn default() -> Self {
        Self {
            organisms: OrganismKind::ALL.to_vec(),
            regimes: RegimeId::ALL.to_vec(),
            steps_per_regime: 24,
            seed: 20250813,
            show_ascii_3d: true,
            csv_path: None,
            epoch_summary_json_path: None,
            epoch_summary_csv_path: None,
            sensitivity_json_path: None,
            sensitivity_csv_path: None,
            sweep_seeds: None,
            svg_path: None,
            newick_path: None,
            phylo_svg_path: None,
            phylo_audit_json_path: None,
            phylo_audit_csv_path: None,
            spatial_audit_json_path: None,
            spatial_audit_csv_path: None,
            thermo_audit_json_path: None,
            thermo_audit_csv_path: None,
            criticality_audit_json_path: None,
            criticality_audit_csv_path: None,
            selection_audit_json_path: None,
            selection_audit_csv_path: None,
            macroevo_audit_json_path: None,
            macroevo_audit_csv_path: None,
            grand_trajectory: false,
        }
    }
}

pub fn run_grand_trajectory_headless(opts: &ConsoleOptions) -> io::Result<()> {
    println!("===================================================================================================================================");
    println!(" ITME v23.0 (v2.3.0) — CONTINUOUS 4.25 Ga HADEAN-TO-GAIA MULTI-EPOCH GRAND TRAJECTORY BENCHMARK");
    println!("===================================================================================================================================");
    let mut world = SimulationWorld::new(
        OrganismKind::ArtificialIntelligence,
        RegimeId::R35Symbiogenetic,
        SimulationMode::OrganicSandbox,
        opts.steps_per_regime.max(12),
        opts.seed,
    );
    let summaries = world.run_continuous_grand_trajectory(opts.steps_per_regime.max(12));
    println!(
        " {:<22} {:>7} {:>6} {:>9} {:>10} {:>8} {:>9} {:>8}  {}",
        "Epoch", "Age(Ga)", "Chan", "MI(bits)", "Lev(L_I)", "O2(PAL)", "CO2(ppm)", "Exergy", "Transition Landmark"
    );
    println!(" {}", "-".repeat(126));
    let csv_out = SimulationWorld::export_grand_trajectory_csv(&summaries);
    for s in &summaries {
        println!(
            " {:<22} {:>7.3} {:>6} {:>9.2} {:>10.3} {:>8.2} {:>9.0} {:>8.2}  {}",
            s.epoch.code(),
            s.geologic_age_ga,
            s.heritable_channels_active,
            s.heritable_mutual_info_bits,
            s.informational_leverage_li,
            s.planetary_o2,
            s.planetary_co2_ppm,
            s.planetary_exergy_budget,
            s.landmark_summary
        );
    }
    if let Some(ref cp) = opts.csv_path {
        write_file_creating_dirs(cp, &csv_out)?;
        println!("[Export] Wrote ITME v23.0 (v2.3.0) grand trajectory CSV to: {cp}");
    }
    if opts.epoch_summary_json_path.is_some() || opts.epoch_summary_csv_path.is_some() {
        let digest = SimulationWorld::build_epoch_comparative_digest(
            &summaries,
            opts.seed,
            opts.steps_per_regime.max(12),
        );
        if let Some(ref jp) = opts.epoch_summary_json_path {
            write_file_creating_dirs(jp, &SimulationWorld::export_epoch_comparative_json(&digest))?;
            println!("[Export] Wrote ITME v23.0 multi-epoch habitability & turnover JSON to: {jp}");
        }
        if let Some(ref cp) = opts.epoch_summary_csv_path {
            write_file_creating_dirs(cp, &SimulationWorld::export_epoch_comparative_csv(&digest))?;
            println!("[Export] Wrote ITME v23.0 multi-epoch habitability & turnover CSV to: {cp}");
        }
    }
    if opts.sweep_seeds.is_some()
        || opts.sensitivity_json_path.is_some()
        || opts.sensitivity_csv_path.is_some()
    {
        run_sensitivity_sweep_outputs(opts)?;
    }
    if let Some(ref sp) = opts.svg_path {
        write_file_creating_dirs(sp, &world.build_stage_atlas_svg())?;
        println!("[Export] Wrote ITME v23.0 (v2.3.0) structural stage atlas SVG to: {sp}");
    }
    if let Some(ref np) = opts.newick_path {
        write_file_creating_dirs(np, &world.export_newick(true))?;
        println!("[Export] Wrote ITME v23.0 (v2.3.0) Extended Newick (eNewick) networks to: {np}");
    }
    if let Some(ref psp) = opts.phylo_svg_path {
        write_file_creating_dirs(psp, &world.export_phylogram_svg())?;
        println!("[Export] Wrote ITME v23.0 (v2.3.0) SVG phylogram to: {psp}");
    }
    if opts.phylo_audit_json_path.is_some() || opts.phylo_audit_csv_path.is_some() {
        let audit = world.compute_phylo_network_audit();
        if let Some(ref jp) = opts.phylo_audit_json_path {
            write_file_creating_dirs(jp, &SimulationWorld::export_phylo_network_audit_json(&audit))?;
            println!("[Export] Wrote ITME v23.0 reticulate phylogeny & transition audit JSON to: {jp}");
        }
        if let Some(ref cp) = opts.phylo_audit_csv_path {
            write_file_creating_dirs(cp, &SimulationWorld::export_phylo_network_audit_csv(&audit))?;
            println!("[Export] Wrote ITME v23.0 reticulate phylogeny & transition audit CSV to: {cp}");
        }
    }
    if opts.spatial_audit_json_path.is_some() || opts.spatial_audit_csv_path.is_some() {
        let spatial_audit = world.compute_spatial_ecology_audit();
        if let Some(ref jp) = opts.spatial_audit_json_path {
            write_file_creating_dirs(
                jp,
                &SimulationWorld::export_spatial_ecology_audit_json(&spatial_audit),
            )?;
            println!("[Export] Wrote ITME v23.0 spatial biodiversity & Moran's I audit JSON to: {jp}");
        }
        if let Some(ref cp) = opts.spatial_audit_csv_path {
            write_file_creating_dirs(
                cp,
                &SimulationWorld::export_spatial_ecology_audit_csv(&spatial_audit),
            )?;
            println!("[Export] Wrote ITME v23.0 spatial biodiversity & Moran's I audit CSV to: {cp}");
        }
    }
    if opts.thermo_audit_json_path.is_some() || opts.thermo_audit_csv_path.is_some() {
        let thermo_audit = world.compute_thermodynamic_boundary_audit();
        if let Some(ref jp) = opts.thermo_audit_json_path {
            write_file_creating_dirs(
                jp,
                &SimulationWorld::export_thermo_boundary_audit_json(&thermo_audit),
            )?;
            println!("[Export] Wrote ITME v23.0 thermodynamic exergy & planetary boundary audit JSON to: {jp}");
        }
        if let Some(ref cp) = opts.thermo_audit_csv_path {
            write_file_creating_dirs(
                cp,
                &SimulationWorld::export_thermo_boundary_audit_csv(&thermo_audit),
            )?;
            println!("[Export] Wrote ITME v23.0 thermodynamic exergy & planetary boundary audit CSV to: {cp}");
        }
    }
    if opts.criticality_audit_json_path.is_some() || opts.criticality_audit_csv_path.is_some() {
        let crit_audit = world.compute_criticality_ews_audit();
        if let Some(ref jp) = opts.criticality_audit_json_path {
            write_file_creating_dirs(
                jp,
                &SimulationWorld::export_criticality_ews_audit_json(&crit_audit),
            )?;
            println!("[Export] Wrote ITME v23.0 early-warning signals & regime-shift criticality audit JSON to: {jp}");
        }
        if let Some(ref cp) = opts.criticality_audit_csv_path {
            write_file_creating_dirs(
                cp,
                &SimulationWorld::export_criticality_ews_audit_csv(&crit_audit),
            )?;
            println!("[Export] Wrote ITME v23.0 early-warning signals & regime-shift criticality audit CSV to: {cp}");
        }
    }
    if opts.selection_audit_json_path.is_some() || opts.selection_audit_csv_path.is_some() {
        let sel_audit = world.compute_multilevel_selection_audit();
        if let Some(ref jp) = opts.selection_audit_json_path {
            write_file_creating_dirs(
                jp,
                &SimulationWorld::export_multilevel_selection_audit_json(&sel_audit),
            )?;
            println!("[Export] Wrote ITME v23.0 multilevel selection & ETI policing audit JSON to: {jp}");
        }
        if let Some(ref cp) = opts.selection_audit_csv_path {
            write_file_creating_dirs(
                cp,
                &SimulationWorld::export_multilevel_selection_audit_csv(&sel_audit),
            )?;
            println!("[Export] Wrote ITME v23.0 multilevel selection & ETI policing audit CSV to: {cp}");
        }
    }
    if opts.macroevo_audit_json_path.is_some() || opts.macroevo_audit_csv_path.is_some() {
        let macro_audit = world.compute_macroevo_diversification_audit();
        if let Some(ref jp) = opts.macroevo_audit_json_path {
            write_file_creating_dirs(
                jp,
                &SimulationWorld::export_macroevo_diversification_audit_json(&macro_audit),
            )?;
            println!("[Export] Wrote ITME v23.0 macroevolutionary diversification & trophic Markov audit JSON to: {jp}");
        }
        if let Some(ref cp) = opts.macroevo_audit_csv_path {
            write_file_creating_dirs(
                cp,
                &SimulationWorld::export_macroevo_diversification_audit_csv(&macro_audit),
            )?;
            println!("[Export] Wrote ITME v23.0 macroevolutionary LTT & Foote turnover CSV to: {cp}");
        }
    }
    Ok(())
}

pub fn run_headless(opts: &ConsoleOptions) -> io::Result<()> {
    if opts.grand_trajectory {
        return run_grand_trajectory_headless(opts);
    }
    println!("=========================================================================================================================================================================");
    println!(" INFORMATION-THEORETIC MODEL OF EVOLUTION (ITME v23.0 / v2.3.0) — ANAEROBIC MROs (HYDROGENOSOMES & MITOSOMES), APICOPLASTS, KLEPTOPLASTY & 1°/2°/3° ENDOSYMBIOSIS");
    println!(
        " Organisms: {} | Regimes: {} | Steps/Regime: {} | PRNG Seed: {}",
        opts.organisms.len(),
        opts.regimes.len(),
        opts.steps_per_regime,
        opts.seed
    );
    println!("=========================================================================================================================================================================");

    let mut csv_buf = String::new();
    if opts.csv_path.is_some() {
        csv_buf.push_str(SimulationWorld::TELEMETRY_CSV_HEADER);
    }

    let mut newick_buf = String::new();
    let mut last_phylo_svg = String::new();
    let mut last_phylo_audit = None;
    let mut last_spatial_audit = None;
    let mut last_thermo_audit = None;
    let mut last_criticality_audit = None;
    let mut last_selection_audit = None;
    let mut last_macroevo_audit = None;
    let mut svg_panels = Vec::new();
    let cam = Camera3D::default();

    for &org in &opts.organisms {
        println!("\n-------------------------------------------------------------------------------------------------------------------------------------------------------------------------");
        println!(" MODEL ORGANISM: {}", org.title());
        println!(" Contextual Alphabet: {}", org.alphabet_description());
        println!("-------------------------------------------------------------------------------------------------------------------------------------------------------------------------");
        println!(
            " {:<10} {:<23} {:>6} {:>6} {:>11} {:>9} {:>7} {:>7} {:>5} {:>5}  {:<18}",
            "Regime",
            "Emergent Stage",
            "Order",
            "O_pop",
            "P/Syn/Hol/X",
            "Hy/Mi/Am0",
            "Apic/P",
            "KP/Fix",
            "Fuse",
            "MRO>0",
            "Emergent Dc"
        );
        println!(" {}", "-".repeat(162));

        let mut world = SimulationWorld::new(
            org,
            opts.regimes[0],
            SimulationMode::OrganicSandbox,
            opts.steps_per_regime,
            opts.seed,
        );

        for (r_idx, &regime) in opts.regimes.iter().enumerate() {
            let preserve = r_idx > 2;
            world.apply_regime_preset(regime, preserve);

            for _ in 0..opts.steps_per_regime {
                world.step();
                if opts.csv_path.is_some() {
                    let m = world.latest_metrics();
                    csv_buf.push_str(&SimulationWorld::format_telemetry_csv_row(org, regime, m));
                }
            }

            let m = world.latest_metrics().clone();
            let exact_match = world.classified_regime == regime;
            let dc_mark = if exact_match { "OK" } else { "~" };
            let guild_str = format!(
                "{}/{}/{}/{}",
                m.producer_count, m.syntroph_count, m.holobiont_count, m.predator_count
            );
            let mro_str = format!(
                "{}/{}/{}",
                m.hydrogenosome_count, m.mitosome_count, m.amiteukaryote_count
            );
            let apic_str = format!(
                "{}/{:.1}",
                m.apicoplast_parasite_count, m.mean_apicoplast_pathways
            );
            let kp_str = format!("{}/{}", m.kleptoplastic_host_count, m.klepto_fixation_events);

            println!(
                " {:<10} {:<23} {:>6.2} {:>6.2} {:>11} {:>9} {:>7} {:>7} {:>5} {:>5}  {} [{}]",
                world.classified_regime.code(),
                truncate_str(world.classified_regime.name(), 23),
                m.order_o,
                m.ecosystem_order_pop,
                guild_str,
                mro_str,
                apic_str,
                kp_str,
                m.endosymbiotic_fusions,
                m.mro_complete_loss_events,
                m.diagnostic,
                dc_mark
            );

            if opts.newick_path.is_some() && regime >= RegimeId::R30FullyDarwinian {
                newick_buf.push_str(&format!(
                    "# {} | {} | step={} | Fusions(#H)={} | Mito->Hydro={} | Hydro->MitoS={} | MRO->0={} | Holo->Apico={}\n{}\n\n",
                    org.title(),
                    regime.full_title(),
                    m.step,
                    m.endosymbiotic_fusions,
                    m.hydrogenosome_transition_events,
                    m.mitosome_transition_events,
                    m.mro_complete_loss_events,
                    m.apicoplast_transition_events,
                    world.export_newick(true)
                ));
            }
            if opts.phylo_svg_path.is_some()
                && (regime == RegimeId::R35Symbiogenetic
                    || (last_phylo_svg.is_empty() && regime >= RegimeId::R30FullyDarwinian))
            {
                last_phylo_svg = world.export_phylogram_svg();
            }

            let scene = world.current_scene();
            if opts.svg_path.is_some() {
                let panel_title = format!("{} | {}", org.short_title(), regime.code());
                let metric_line = format!(
                    "O={:.2} Hydro={} MitoS={} Apico={}",
                    m.order_o,
                    m.hydrogenosome_count,
                    m.mitosome_count,
                    m.apicoplast_parasite_count
                );
                svg_panels.push((panel_title, metric_line, scene.clone()));
            }

            let highlight_stage = opts.regimes.len() <= 3
                || matches!(
                    regime,
                    RegimeId::R00Static
                        | RegimeId::R20ProtoDarwinian
                        | RegimeId::R30FullyDarwinian
                        | RegimeId::R35Symbiogenetic
                        | RegimeId::R30PseudoSoftInheritance
                );

            if opts.show_ascii_3d && highlight_stage {
                println!(
                    "\n   [3D Structure, Spatial Web & MRO/Apicoplast Network] {} @ {} — {}",
                    org.short_title(),
                    regime.full_title(),
                    org.regime_narrative(regime)
                );
                if let Some(best) = world.best_unit() {
                    println!(
                        "   Champion @ ({}, {}) [{} {}° | MRO:{} | Sp {}]: {}",
                        best.grid_x,
                        best.grid_y,
                        best.guild.short_code(),
                        best.endo_tier,
                        best.mro_class.short_code(),
                        best.species_id,
                        best.formatted_blueprint(10)
                    );
                }
                let ascii = render_ascii_3d(&scene, &cam, 56, 13);
                for line in ascii.lines() {
                    println!("   {}", line);
                }
                if regime >= RegimeId::R30FullyDarwinian {
                    let coords: Vec<(usize, usize, usize, TrophicGuild)> = world
                        .population
                        .iter()
                        .map(|u| (u.grid_x, u.grid_y, u.species_id, u.guild))
                        .collect();
                    let map_ascii = render_ascii_spatial_grid(&world.grid, &coords);
                    print!("{}", map_ascii);
                    let nhx_preview = world.export_newick(true);
                    println!(
                        "   eNewick+MRO Network: {}",
                        truncate_str(&nhx_preview, 122)
                    );
                }
            }
        }

        if opts.newick_path.is_some() && newick_buf.is_empty() {
            newick_buf.push_str(&world.export_newick(true));
            newick_buf.push('\n');
        }
        if opts.phylo_svg_path.is_some() && last_phylo_svg.is_empty() {
            last_phylo_svg = world.export_phylogram_svg();
        }
        if opts.phylo_audit_json_path.is_some() || opts.phylo_audit_csv_path.is_some() {
            last_phylo_audit = Some(world.compute_phylo_network_audit());
        }
        if opts.spatial_audit_json_path.is_some() || opts.spatial_audit_csv_path.is_some() {
            last_spatial_audit = Some(world.compute_spatial_ecology_audit());
        }
        if opts.thermo_audit_json_path.is_some() || opts.thermo_audit_csv_path.is_some() {
            last_thermo_audit = Some(world.compute_thermodynamic_boundary_audit());
        }
        if opts.criticality_audit_json_path.is_some() || opts.criticality_audit_csv_path.is_some() {
            last_criticality_audit = Some(world.compute_criticality_ews_audit());
        }
        if opts.selection_audit_json_path.is_some() || opts.selection_audit_csv_path.is_some() {
            last_selection_audit = Some(world.compute_multilevel_selection_audit());
        }
        if opts.macroevo_audit_json_path.is_some() || opts.macroevo_audit_csv_path.is_some() {
            last_macroevo_audit = Some(world.compute_macroevo_diversification_audit());
        }
    }

    if let Some(ref path) = opts.csv_path {
        write_file_creating_dirs(path, &csv_buf)?;
        println!(
            "\n[Export] Wrote ITME v23.0 (v2.3.0) anaerobic MRO, apicoplast & symbiogenesis CSV to: {}",
            path
        );
    }

    if let Some(ref path) = opts.svg_path {
        let svg_doc = render_stage_atlas_svg(
            "ITME v23.0 (v2.3.0) Anaerobic MROs (Hydrogenosomes & Mitosomes), Apicoplasts & Endosymbiosis Atlas",
            &svg_panels,
        );
        write_file_creating_dirs(path, &svg_doc)?;
        println!(
            "[Export] Wrote ITME v23.0 (v2.3.0) 3D/2D structural stage atlas SVG to: {}",
            path
        );
    }

    if let Some(ref path) = opts.newick_path {
        write_file_creating_dirs(path, &newick_buf)?;
        println!(
            "[Export] Wrote Extended Newick (eNewick #H + MRO/APICO/KLEPTO NHX) networks to: {}",
            path
        );
    }

    if let Some(ref path) = opts.phylo_svg_path {
        write_file_creating_dirs(path, &last_phylo_svg)?;
        println!(
            "[Export] Wrote anastomosing SVG phylogram (Mito->Hydro, Hydro->MitoS, MRO->0 & Holo->Apico) to: {}",
            path
        );
    }

    if let Some(ref audit) = last_phylo_audit {
        if let Some(ref path) = opts.phylo_audit_json_path {
            write_file_creating_dirs(path, &SimulationWorld::export_phylo_network_audit_json(audit))?;
            println!(
                "[Export] Wrote ITME v23.0 reticulate phylogeny & transition audit JSON to: {path}"
            );
        }
        if let Some(ref path) = opts.phylo_audit_csv_path {
            write_file_creating_dirs(path, &SimulationWorld::export_phylo_network_audit_csv(audit))?;
            println!(
                "[Export] Wrote ITME v23.0 reticulate phylogeny & transition audit CSV to: {path}"
            );
        }
    }

    if let Some(ref audit) = last_spatial_audit {
        if let Some(ref path) = opts.spatial_audit_json_path {
            write_file_creating_dirs(
                path,
                &SimulationWorld::export_spatial_ecology_audit_json(audit),
            )?;
            println!(
                "[Export] Wrote ITME v23.0 spatial biodiversity & Moran's I audit JSON to: {path}"
            );
        }
        if let Some(ref path) = opts.spatial_audit_csv_path {
            write_file_creating_dirs(
                path,
                &SimulationWorld::export_spatial_ecology_audit_csv(audit),
            )?;
            println!(
                "[Export] Wrote ITME v23.0 spatial biodiversity & Moran's I audit CSV to: {path}"
            );
        }
    }

    if let Some(ref audit) = last_thermo_audit {
        if let Some(ref path) = opts.thermo_audit_json_path {
            write_file_creating_dirs(
                path,
                &SimulationWorld::export_thermo_boundary_audit_json(audit),
            )?;
            println!(
                "[Export] Wrote ITME v23.0 thermodynamic exergy & planetary boundary audit JSON to: {path}"
            );
        }
        if let Some(ref path) = opts.thermo_audit_csv_path {
            write_file_creating_dirs(
                path,
                &SimulationWorld::export_thermo_boundary_audit_csv(audit),
            )?;
            println!(
                "[Export] Wrote ITME v23.0 thermodynamic exergy & planetary boundary audit CSV to: {path}"
            );
        }
    }

    if let Some(ref audit) = last_criticality_audit {
        if let Some(ref path) = opts.criticality_audit_json_path {
            write_file_creating_dirs(
                path,
                &SimulationWorld::export_criticality_ews_audit_json(audit),
            )?;
            println!(
                "[Export] Wrote ITME v23.0 early-warning signals & regime-shift criticality audit JSON to: {path}"
            );
        }
        if let Some(ref path) = opts.criticality_audit_csv_path {
            write_file_creating_dirs(
                path,
                &SimulationWorld::export_criticality_ews_audit_csv(audit),
            )?;
            println!(
                "[Export] Wrote ITME v23.0 early-warning signals & regime-shift criticality audit CSV to: {path}"
            );
        }
    }

    if let Some(ref audit) = last_selection_audit {
        if let Some(ref path) = opts.selection_audit_json_path {
            write_file_creating_dirs(
                path,
                &SimulationWorld::export_multilevel_selection_audit_json(audit),
            )?;
            println!(
                "[Export] Wrote ITME v23.0 multilevel selection & ETI policing audit JSON to: {path}"
            );
        }
        if let Some(ref path) = opts.selection_audit_csv_path {
            write_file_creating_dirs(
                path,
                &SimulationWorld::export_multilevel_selection_audit_csv(audit),
            )?;
            println!(
                "[Export] Wrote ITME v23.0 multilevel selection & ETI policing audit CSV to: {path}"
            );
        }
    }

    if let Some(ref audit) = last_macroevo_audit {
        if let Some(ref path) = opts.macroevo_audit_json_path {
            write_file_creating_dirs(
                path,
                &SimulationWorld::export_macroevo_diversification_audit_json(audit),
            )?;
            println!(
                "[Export] Wrote ITME v23.0 macroevolutionary diversification & trophic Markov audit JSON to: {path}"
            );
        }
        if let Some(ref path) = opts.macroevo_audit_csv_path {
            write_file_creating_dirs(
                path,
                &SimulationWorld::export_macroevo_diversification_audit_csv(audit),
            )?;
            println!(
                "[Export] Wrote ITME v23.0 macroevolutionary LTT & Foote turnover CSV to: {path}"
            );
        }
    }

    if opts.epoch_summary_json_path.is_some() || opts.epoch_summary_csv_path.is_some() {
        let digest = SimulationWorld::run_multi_epoch_comparative_digest(
            opts.steps_per_regime.max(12),
            opts.seed,
        );
        if let Some(ref path) = opts.epoch_summary_json_path {
            write_file_creating_dirs(path, &SimulationWorld::export_epoch_comparative_json(&digest))?;
            println!(
                "[Export] Wrote ITME v23.0 multi-epoch habitability & turnover JSON to: {path}"
            );
        }
        if let Some(ref path) = opts.epoch_summary_csv_path {
            write_file_creating_dirs(path, &SimulationWorld::export_epoch_comparative_csv(&digest))?;
            println!(
                "[Export] Wrote ITME v23.0 multi-epoch habitability & turnover CSV to: {path}"
            );
        }
    }

    if opts.sweep_seeds.is_some()
        || opts.sensitivity_json_path.is_some()
        || opts.sensitivity_csv_path.is_some()
    {
        run_sensitivity_sweep_outputs(opts)?;
    }

    println!("\nHeadless ITME v23.0 (v2.3.0) anaerobic MRO, apicoplast & symbiogenesis simulation completed.");
    Ok(())
}

fn run_sensitivity_sweep_outputs(opts: &ConsoleOptions) -> io::Result<()> {
    let n_seeds = opts.sweep_seeds.unwrap_or(5).clamp(1, 32);
    let ticks = opts.steps_per_regime.clamp(4, 24);
    let report = SimulationWorld::run_planetary_sensitivity_sweep(opts.seed, n_seeds, ticks);
    println!("\n-----------------------------------------------------------------------------------------------------------------------------------");
    println!(
        " ITME v23.0 MULTI-SEED SENSITIVITY SWEEP (base_seed={}, seeds={}, ticks/epoch={})",
        report.base_seed, report.seed_count, report.ticks_per_epoch
    );
    println!(
        " {:<36} {:>14} {:>14} {:>10} {:>10} {:>8} {:>8}",
        "Condition", "O_pop (mean±sd)", "MI_bits", "O2(PAL)", "CO2(ppm)", "Habit.", "Gaia%"
    );
    for c in &report.conditions {
        println!(
            " {:<36} {:>7.1}±{:<6.1} {:>7.1}±{:<6.1} {:>10.3} {:>10.1} {:>8.3} {:>7.1}%",
            c.label,
            c.opop_final.mean,
            c.opop_final.std_dev,
            c.heritable_mi_bits.mean,
            c.heritable_mi_bits.std_dev,
            c.o2_pal.mean,
            c.co2_ppm.mean,
            c.habitability_index.mean,
            c.gaia_closure_fraction * 100.0
        );
    }
    if let Some(ref jp) = opts.sensitivity_json_path {
        write_file_creating_dirs(jp, &SimulationWorld::export_sensitivity_sweep_json(&report))?;
        println!("[Export] Wrote ITME v23.0 multi-seed sensitivity sweep JSON to: {jp}");
    }
    if let Some(ref cp) = opts.sensitivity_csv_path {
        write_file_creating_dirs(cp, &SimulationWorld::export_sensitivity_sweep_csv(&report))?;
        println!("[Export] Wrote ITME v23.0 multi-seed sensitivity sweep CSV to: {cp}");
    }
    Ok(())
}

fn write_file_creating_dirs(path: &str, contents: &str) -> io::Result<()> {
    if let Some(parent) = Path::new(path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent)?;
        }
    }
    fs::write(path, contents)
}

fn truncate_str(s: &str, max_chars: usize) -> String {
    if s.chars().count() <= max_chars {
        s.to_string()
    } else {
        let mut t: String = s.chars().take(max_chars.saturating_sub(2)).collect();
        t.push_str("..");
        t
    }
}
