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

//! Macroevolutionary Diversification, Lineage-Through-Time (`LTT`), Pybus–Harvey (2000) `gamma`
//! Tempo Statistic, Colless/Sackin Tree Balance, Van Valen (1973) Red Queen Survivorship Law,
//! Foote (2000) Per-Capita Origination/Extinction Rates, and 4x4 Trophic-Guild Markov Transition
//! & Phylogenetic Niche Conservatism (`PNC`) Audit (`src/macroevo.rs`).

use crate::model::{ItmeMetrics, TrophicGuild};
use crate::phylogeny::{PhyloNode, PhylogenyTracker};
use std::collections::{BTreeMap, VecDeque};
use std::fmt::Write as _;

const GUILDS: [TrophicGuild; 4] = [
    TrophicGuild::Producer,
    TrophicGuild::Syntroph,
    TrophicGuild::PredatorParasite,
    TrophicGuild::Holobiont,
];

#[inline]
fn guild_idx(g: TrophicGuild) -> usize {
    match g {
        TrophicGuild::Producer => 0,
        TrophicGuild::Syntroph => 1,
        TrophicGuild::PredatorParasite => 2,
        TrophicGuild::Holobiont => 3,
    }
}

#[inline]
fn finite_or(v: f64, fallback: f64) -> f64 {
    if v.is_finite() {
        v
    } else {
        fallback
    }
}

fn json_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for ch in s.chars() {
        match ch {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c => out.push(c),
        }
    }
    out
}

/// One tick point along the Lineage-Through-Time (`LTT`) macroevolutionary diversification curve.
#[derive(Debug, Clone)]
pub struct LttTickPoint {
    pub step: usize,
    pub alive_lineages: usize,
    pub births: usize,
    pub deaths: usize,
    pub speciation_splits: usize,
    pub reticulations: usize,
    pub milestone_events: usize,
    pub foote_origination_rate: f64,
    pub foote_extinction_rate: f64,
    pub ecosystem_order_pop: f64,
}

/// One row of the 4x4 empirical parent->child Trophic-Guild Markov transition matrix.
#[derive(Debug, Clone)]
pub struct TrophicTransitionRow {
    pub from_guild: String,
    pub edge_count: usize,
    pub prob_to_producer: f64,
    pub prob_to_syntroph: f64,
    pub prob_to_predator: f64,
    pub prob_to_holobiont: f64,
    pub retention_probability: f64,
}

/// Complete Macroevolutionary Diversification, Tree Balance, Survivorship & Trophic-Markov Audit.
#[derive(Debug, Clone)]
pub struct MacroevoDiversificationAudit {
    pub regime_code: String,
    pub total_nodes: usize,
    pub extant_lineages: usize,
    pub extinct_lineages: usize,
    pub max_step: usize,
    pub peak_richness: usize,
    pub peak_richness_step: usize,
    /// Mean per-lineage origination rate `lambda` (births / lineage-tick).
    pub birth_rate_lambda: f64,
    /// Mean per-lineage extinction rate `mu` (deaths / lineage-tick).
    pub death_rate_mu: f64,
    /// Net diversification rate `r = lambda - mu`.
    pub net_diversification_r: f64,
    /// Extinction fraction `epsilon = mu / lambda` (`0` = pure Yule, `~1` = equilibrium turnover).
    pub extinction_fraction_epsilon: f64,
    /// Mean Foote (2000) per-capita origination rate across active intervals.
    pub mean_foote_origination: f64,
    /// Mean Foote (2000) per-capita extinction rate across active intervals.
    pub mean_foote_extinction: f64,
    /// Pybus & Harvey (2000) `gamma`-statistic (`< 0` early-burst radiation, `> 0` late acceleration).
    pub pybus_harvey_gamma: f64,
    pub radiation_tempo_class: String,
    /// Normalized Colless tree imbalance in `[0.0, 1.0]` (`0` = perfectly balanced, `1` = pectinate).
    pub colless_imbalance_norm: f64,
    /// Mean root-to-tip depth (`Sackin / N_tips`).
    pub mean_root_to_tip_depth: f64,
    pub mean_extinct_lifespan_ticks: f64,
    pub std_extinct_lifespan_ticks: f64,
    /// Van Valen survivorship CV (`std / mean`; `~1.0` = Red Queen constant-hazard exponential).
    pub van_valen_lifespan_cv: f64,
    pub survivorship_regime: String,
    pub mean_extant_age_ticks: f64,
    /// Total parent->child vertical edges analyzed for trophic guild transitions.
    pub total_trophic_edges: usize,
    /// Phylogenetic Niche Conservatism (`PNC` = diagonal retention share in `[0, 1]`).
    pub phylogenetic_niche_conservatism: f64,
    /// Markov transition entropy rate (`bits / parent-child edge`) in `[0, 2]`.
    pub trophic_markov_entropy_bits: f64,
    /// Ratio of reticulate events (HGT + endosymbiosis) to vertical speciation splits.
    pub reticulation_to_cladogenesis_ratio: f64,
    pub dominant_guild_shift: String,
    pub trophic_matrix: Vec<TrophicTransitionRow>,
    pub ltt_series: Vec<LttTickPoint>,
}

/// Computes the Pybus & Harvey (2000) `gamma`-statistic from sorted internal branching times
/// on `[t_root, end_time]`. Returns `0.0` when fewer than 3 branching intervals exist.
pub fn compute_pybus_harvey_gamma(branch_times: &[f64], end_time: f64) -> f64 {
    if branch_times.len() < 2 {
        return 0.0;
    }
    let mut times: Vec<f64> = branch_times
        .iter()
        .copied()
        .filter(|t| t.is_finite())
        .collect();
    if times.len() < 2 {
        return 0.0;
    }
    times.sort_by(|a, b| a.total_cmp(b));
    let t_end = end_time.max(*times.last().unwrap_or(&0.0));

    // n = number of lineages at present = branch_times.len() + 1 (starting from 2 lineages at first split)
    let n = times.len() + 1;
    if n <= 2 {
        return 0.0;
    }

    // Inter-node waiting times g_2, g_3, ..., g_n (indexed 0..times.len())
    let mut g: Vec<f64> = Vec::with_capacity(times.len());
    for i in 0..times.len() {
        let next_t = if i + 1 < times.len() {
            times[i + 1]
        } else {
            t_end
        };
        g.push((next_t - times[i]).max(0.0));
    }

    // Total tree length T = sum_{k=2..=n} k * g_k
    let mut total_t = 0.0_f64;
    let mut cum_weighted = 0.0_f64;
    let mut prefix_sum = 0.0_f64;
    for (idx, &gk) in g.iter().enumerate() {
        let k = (idx + 2) as f64;
        let term = k * gk;
        total_t += term;
        if idx + 1 < g.len() {
            prefix_sum += term;
            cum_weighted += prefix_sum;
        }
    }

    if total_t <= 1.0e-12 {
        return 0.0;
    }
    let denom_n = (n - 2) as f64;
    let mean_cum = cum_weighted / denom_n;
    let num = mean_cum - 0.5 * total_t;
    let sd = total_t * (1.0 / (12.0 * denom_n)).sqrt();
    if sd <= 1.0e-12 {
        0.0
    } else {
        finite_or(num / sd, 0.0)
    }
}

/// Iteratively computes normalized Colless tree imbalance in `[0, 1]` and mean root-to-tip depth
/// on the vertical parent->children tree backbone (no recursion, safe for arbitrary depth).
pub fn compute_tree_balance_indices(
    nodes: &BTreeMap<u64, PhyloNode>,
    root_id: u64,
) -> (f64, f64) {
    if !nodes.contains_key(&root_id) || nodes.len() < 3 {
        return (0.0, 0.0);
    }

    // BFS from root to collect traversal order and depth while preventing any cycle revisit
    let mut order: Vec<u64> = Vec::with_capacity(nodes.len());
    let mut depth: BTreeMap<u64, usize> = BTreeMap::new();
    let mut tree_children: BTreeMap<u64, Vec<u64>> = BTreeMap::new();
    let mut queue = VecDeque::new();
    depth.insert(root_id, 0);
    queue.push_back(root_id);

    while let Some(u) = queue.pop_front() {
        order.push(u);
        let d_u = depth.get(&u).copied().unwrap_or(0);
        if let Some(node) = nodes.get(&u) {
            let mut valid_kids = Vec::new();
            for &c in &node.children {
                if nodes.contains_key(&c) && !depth.contains_key(&c) {
                    depth.insert(c, d_u + 1);
                    valid_kids.push(c);
                    queue.push_back(c);
                }
            }
            tree_children.insert(u, valid_kids);
        }
    }

    // Post-order leaf counts and Colless imbalance sum
    let mut leaf_count: BTreeMap<u64, usize> = BTreeMap::new();
    let mut total_tips = 0usize;
    let mut sackin_sum = 0usize;
    let mut colless_sum = 0usize;

    for &u in order.iter().rev() {
        let kids = tree_children.get(&u).map(Vec::as_slice).unwrap_or(&[]);
        if kids.is_empty() {
            leaf_count.insert(u, 1);
            total_tips += 1;
            sackin_sum += depth.get(&u).copied().unwrap_or(0);
        } else {
            let mut sum_l = 0usize;
            let mut min_l = usize::MAX;
            let mut max_l = 0usize;
            for &c in kids {
                let lc = leaf_count.get(&c).copied().unwrap_or(1);
                sum_l += lc;
                if lc < min_l {
                    min_l = lc;
                }
                if lc > max_l {
                    max_l = lc;
                }
            }
            if kids.len() >= 2 && max_l >= min_l {
                colless_sum += max_l - min_l;
            }
            leaf_count.insert(u, sum_l);
        }
    }

    let mean_depth = if total_tips > 0 {
        (sackin_sum as f64) / (total_tips as f64)
    } else {
        0.0
    };
    let colless_norm = if total_tips >= 3 {
        let max_colless = ((total_tips - 1) * (total_tips - 2)) as f64 / 2.0;
        if max_colless > 0.0 {
            ((colless_sum as f64) / max_colless).clamp(0.0, 1.0)
        } else {
            0.0
        }
    } else {
        0.0
    };
    (colless_norm, mean_depth)
}

fn has_major_milestone_flag(n: &PhyloNode) -> bool {
    n.is_homochiral_symmetry_transition
        || n.is_sgc_crystallization_transition
        || n.is_raf_protocell_transition
        || n.is_darwinian_threshold_transition
        || n.is_rnr_dna_transition
        || n.is_thymine_udg_transition
        || n.is_goe_transition
        || n.is_egt_lockin
        || n.is_nucleomorph_loss
        || n.is_klepto_tipping_point
        || n.is_apicoplast_transition
        || n.is_hydrogenosome_transition
        || n.is_mitosome_transition
        || n.is_mro_complete_loss
        || n.is_clonal_multicell_transition
        || n.is_germ_soma_transition
        || n.is_eusocial_transition
        || n.is_superorganism_transition
        || n.is_agriculture_transition
        || n.is_obligate_crop_transition
        || n.is_cultural_ratchet_transition
        || n.is_symbolic_teaching_transition
        || n.is_written_archive_transition
        || n.is_peer_institution_transition
        || n.is_machine_symbiosis_transition
        || n.is_formal_verifier_transition
        || n.is_homeostatic_awakening_transition
}

/// Computes a complete [`MacroevoDiversificationAudit`] from `PhylogenyTracker` and `history`.
pub fn compute_macroevo_diversification_audit(
    phylogeny: &PhylogenyTracker,
    history: &[ItmeMetrics],
    regime_code: &str,
) -> MacroevoDiversificationAudit {
    let total_nodes = phylogeny.nodes.len();
    let max_history_step = history.last().map(|m| m.step).unwrap_or(0);
    let max_node_step = phylogeny
        .nodes
        .values()
        .map(|n| n.death_step.unwrap_or(n.birth_step).max(n.birth_step))
        .max()
        .unwrap_or(0);
    let max_step = max_history_step.max(max_node_step);

    if total_nodes == 0 {
        return MacroevoDiversificationAudit {
            regime_code: regime_code.to_string(),
            total_nodes: 0,
            extant_lineages: 0,
            extinct_lineages: 0,
            max_step,
            peak_richness: 0,
            peak_richness_step: 0,
            birth_rate_lambda: 0.0,
            death_rate_mu: 0.0,
            net_diversification_r: 0.0,
            extinction_fraction_epsilon: 0.0,
            mean_foote_origination: 0.0,
            mean_foote_extinction: 0.0,
            pybus_harvey_gamma: 0.0,
            radiation_tempo_class: "Insufficient Data".to_string(),
            colless_imbalance_norm: 0.0,
            mean_root_to_tip_depth: 0.0,
            mean_extinct_lifespan_ticks: 0.0,
            std_extinct_lifespan_ticks: 0.0,
            van_valen_lifespan_cv: 0.0,
            survivorship_regime: "Insufficient Data".to_string(),
            mean_extant_age_ticks: 0.0,
            total_trophic_edges: 0,
            phylogenetic_niche_conservatism: 0.0,
            trophic_markov_entropy_bits: 0.0,
            reticulation_to_cladogenesis_ratio: 0.0,
            dominant_guild_shift: "None".to_string(),
            trophic_matrix: Vec::new(),
            ltt_series: Vec::new(),
        };
    }

    let mut extant_lineages = 0usize;
    let mut extinct_lineages = 0usize;
    let mut extinct_lifespans: Vec<f64> = Vec::new();
    let mut extant_ages: Vec<f64> = Vec::new();
    let mut split_times: Vec<f64> = Vec::new();

    // 4x4 Trophic-Guild Markov transition matrix from parent -> child vertical edges
    let mut guild_counts = [[0usize; 4]; 4];
    let mut total_trophic_edges = 0usize;

    // Step-indexed event accumulators (capped cleanly at max_step + 1)
    let span = max_step + 1;
    let mut births_at = vec![0usize; span];
    let mut deaths_at = vec![0usize; span];
    let mut splits_at = vec![0usize; span];
    let mut retics_at = vec![0usize; span];
    let mut milestones_at = vec![0usize; span];

    let mut total_retic_nodes = 0usize;
    let mut total_split_nodes = 0usize;

    for node in phylogeny.nodes.values() {
        let b = node.birth_step.min(max_step);
        births_at[b] += 1;
        if node.is_speciation_split {
            splits_at[b] += 1;
            total_split_nodes += 1;
        }
        if node.reticulation_kind.is_some() {
            retics_at[b] += 1;
            total_retic_nodes += 1;
        }
        if has_major_milestone_flag(node) {
            milestones_at[b] += 1;
        }

        // Internal branching times for Pybus-Harvey gamma: birth step of every node with >= 2 children
        if node.children.len() >= 2 {
            split_times.push(node.birth_step as f64);
        }

        if node.extant {
            extant_lineages += 1;
            extant_ages.push(max_step.saturating_sub(node.birth_step) as f64);
        } else {
            extinct_lineages += 1;
            let d = node.death_step.unwrap_or(node.birth_step).min(max_step);
            deaths_at[d] += 1;
            let life = d.saturating_sub(node.birth_step).max(1) as f64;
            extinct_lifespans.push(life);
        }

        if let Some(pid) = node.parent_id {
            if let Some(parent) = phylogeny.nodes.get(&pid) {
                let gi = guild_idx(parent.guild);
                let gj = guild_idx(node.guild);
                guild_counts[gi][gj] += 1;
                total_trophic_edges += 1;
            }
        }
    }

    // Build history map step -> O_pop
    let mut opop_by_step: BTreeMap<usize, f64> = BTreeMap::new();
    for m in history {
        opop_by_step.insert(m.step, finite_or(m.ecosystem_order_pop, 0.0));
    }

    // Construct LTT curve and Foote (2000) per-capita origination / extinction rates
    let mut ltt_series = Vec::with_capacity(span);
    let mut alive_now = 0isize;
    let mut peak_richness = 0usize;
    let mut peak_richness_step = 0usize;
    let mut lineage_ticks_sum = 0.0_f64;
    let mut total_births_after_t0 = 0usize;
    let mut total_deaths = 0usize;
    let mut foote_orig_sum = 0.0_f64;
    let mut foote_ext_sum = 0.0_f64;
    let mut foote_active_ticks = 0usize;

    for t in 0..span {
        let prev_alive = alive_now.max(0) as usize;
        let bt = births_at[t];
        let dt = deaths_at[t];
        alive_now = (alive_now + (bt as isize) - (dt as isize)).max(0);
        let cur_alive = alive_now as usize;

        if cur_alive > peak_richness {
            peak_richness = cur_alive;
            peak_richness_step = t;
        }

        let (f_orig, f_ext) = if t > 0 && prev_alive > 0 && cur_alive > 0 {
            let n_bt = prev_alive.saturating_sub(dt).min(cur_alive).max(1) as f64;
            let p_hat = -((n_bt / (cur_alive as f64)).clamp(1.0e-6, 1.0)).ln();
            let q_hat = -((n_bt / (prev_alive as f64)).clamp(1.0e-6, 1.0)).ln();
            foote_orig_sum += p_hat;
            foote_ext_sum += q_hat;
            foote_active_ticks += 1;
            (p_hat, q_hat)
        } else {
            (0.0, 0.0)
        };

        if t > 0 {
            lineage_ticks_sum += prev_alive.max(1) as f64;
            total_births_after_t0 += bt;
            total_deaths += dt;
        }

        let opop = opop_by_step.get(&t).copied().unwrap_or(0.0);
        ltt_series.push(LttTickPoint {
            step: t,
            alive_lineages: cur_alive,
            births: bt,
            deaths: dt,
            speciation_splits: splits_at[t],
            reticulations: retics_at[t],
            milestone_events: milestones_at[t],
            foote_origination_rate: finite_or(f_orig, 0.0),
            foote_extinction_rate: finite_or(f_ext, 0.0),
            ecosystem_order_pop: opop,
        });
    }

    let birth_rate_lambda = if lineage_ticks_sum > 0.0 {
        (total_births_after_t0 as f64) / lineage_ticks_sum
    } else {
        0.0
    };
    let death_rate_mu = if lineage_ticks_sum > 0.0 {
        (total_deaths as f64) / lineage_ticks_sum
    } else {
        0.0
    };
    let net_diversification_r = birth_rate_lambda - death_rate_mu;
    let extinction_fraction_epsilon = if birth_rate_lambda > 1.0e-9 {
        death_rate_mu / birth_rate_lambda
    } else {
        0.0
    };
    let mean_foote_origination = if foote_active_ticks > 0 {
        foote_orig_sum / (foote_active_ticks as f64)
    } else {
        0.0
    };
    let mean_foote_extinction = if foote_active_ticks > 0 {
        foote_ext_sum / (foote_active_ticks as f64)
    } else {
        0.0
    };

    // Pybus-Harvey gamma
    let pybus_harvey_gamma = compute_pybus_harvey_gamma(&split_times, max_step as f64);
    let radiation_tempo_class = if split_times.len() < 2 {
        "Single-Branch / Linear"
    } else if pybus_harvey_gamma < -1.0 {
        "Early-Burst Adaptive Radiation"
    } else if pybus_harvey_gamma > 1.0 {
        "Late-Acceleration / High Turnover"
    } else {
        "Constant-Rate Yule / Balanced"
    }
    .to_string();

    // Tree balance
    let (colless_imbalance_norm, mean_root_to_tip_depth) =
        compute_tree_balance_indices(&phylogeny.nodes, phylogeny.root_id);

    // Van Valen survivorship CV
    let (mean_extinct_lifespan_ticks, std_extinct_lifespan_ticks, van_valen_lifespan_cv) =
        if extinct_lifespans.is_empty() {
            (0.0, 0.0, 0.0)
        } else {
            let n = extinct_lifespans.len() as f64;
            let mean = extinct_lifespans.iter().sum::<f64>() / n;
            let var = extinct_lifespans
                .iter()
                .map(|&v| (v - mean).powi(2))
                .sum::<f64>()
                / n;
            let sd = var.sqrt();
            let cv = if mean > 1.0e-9 { sd / mean } else { 0.0 };
            (mean, sd, cv)
        };

    let survivorship_regime = if extinct_lifespans.len() < 3 {
        "Low Extinction Sample"
    } else if (0.75..=1.25).contains(&van_valen_lifespan_cv) {
        "Red Queen Constant-Hazard (Van Valen Law)"
    } else if van_valen_lifespan_cv < 0.75 {
        "Age-Dependent / Senescent Hazard"
    } else {
        "Heavy-Tailed / Infant Mortality + Persistent Cores"
    }
    .to_string();

    let mean_extant_age_ticks = if extant_ages.is_empty() {
        0.0
    } else {
        extant_ages.iter().sum::<f64>() / (extant_ages.len() as f64)
    };

    // 4x4 Trophic-Guild Markov Transition Matrix & Phylogenetic Niche Conservatism (PNC)
    let mut diag_sum = 0usize;
    let mut trophic_markov_entropy_bits = 0.0_f64;
    let mut best_offdiag_count = 0usize;
    let mut dominant_guild_shift = "None".to_string();
    let mut trophic_matrix = Vec::with_capacity(4);

    for i in 0..4 {
        let row_sum: usize = guild_counts[i].iter().sum();
        diag_sum += guild_counts[i][i];
        let mut probs = [0.0_f64; 4];
        if row_sum > 0 {
            let weight_i = (row_sum as f64) / (total_trophic_edges.max(1) as f64);
            let mut h_row = 0.0_f64;
            for j in 0..4 {
                let p = (guild_counts[i][j] as f64) / (row_sum as f64);
                probs[j] = p;
                if p > 1.0e-12 {
                    h_row -= p * p.log2();
                }
                if i != j && guild_counts[i][j] > best_offdiag_count {
                    best_offdiag_count = guild_counts[i][j];
                    dominant_guild_shift = format!(
                        "{} -> {} ({})",
                        GUILDS[i].short_code(),
                        GUILDS[j].short_code(),
                        guild_counts[i][j]
                    );
                }
            }
            trophic_markov_entropy_bits += weight_i * h_row;
        }
        trophic_matrix.push(TrophicTransitionRow {
            from_guild: GUILDS[i].short_code().to_string(),
            edge_count: row_sum,
            prob_to_producer: probs[0],
            prob_to_syntroph: probs[1],
            prob_to_predator: probs[2],
            prob_to_holobiont: probs[3],
            retention_probability: probs[i],
        });
    }

    let phylogenetic_niche_conservatism = if total_trophic_edges > 0 {
        (diag_sum as f64) / (total_trophic_edges as f64)
    } else {
        1.0
    };
    let reticulation_to_cladogenesis_ratio = if total_split_nodes > 0 {
        (total_retic_nodes as f64) / (total_split_nodes as f64)
    } else {
        total_retic_nodes as f64
    };

    MacroevoDiversificationAudit {
        regime_code: regime_code.to_string(),
        total_nodes,
        extant_lineages,
        extinct_lineages,
        max_step,
        peak_richness,
        peak_richness_step,
        birth_rate_lambda: finite_or(birth_rate_lambda, 0.0),
        death_rate_mu: finite_or(death_rate_mu, 0.0),
        net_diversification_r: finite_or(net_diversification_r, 0.0),
        extinction_fraction_epsilon: finite_or(extinction_fraction_epsilon, 0.0),
        mean_foote_origination: finite_or(mean_foote_origination, 0.0),
        mean_foote_extinction: finite_or(mean_foote_extinction, 0.0),
        pybus_harvey_gamma: finite_or(pybus_harvey_gamma, 0.0),
        radiation_tempo_class,
        colless_imbalance_norm: finite_or(colless_imbalance_norm, 0.0),
        mean_root_to_tip_depth: finite_or(mean_root_to_tip_depth, 0.0),
        mean_extinct_lifespan_ticks: finite_or(mean_extinct_lifespan_ticks, 0.0),
        std_extinct_lifespan_ticks: finite_or(std_extinct_lifespan_ticks, 0.0),
        van_valen_lifespan_cv: finite_or(van_valen_lifespan_cv, 0.0),
        survivorship_regime,
        mean_extant_age_ticks: finite_or(mean_extant_age_ticks, 0.0),
        total_trophic_edges,
        phylogenetic_niche_conservatism: finite_or(phylogenetic_niche_conservatism, 0.0),
        trophic_markov_entropy_bits: finite_or(trophic_markov_entropy_bits, 0.0),
        reticulation_to_cladogenesis_ratio: finite_or(reticulation_to_cladogenesis_ratio, 0.0),
        dominant_guild_shift,
        trophic_matrix,
        ltt_series,
    }
}

/// Formats a [`MacroevoDiversificationAudit`] as deterministic RFC 8259 JSON.
pub fn format_macroevo_audit_json(audit: &MacroevoDiversificationAudit) -> String {
    let mut s = String::with_capacity(4096);
    s.push_str("{\n");
    let _ = writeln!(s, "  \"schema_version\": \"itme-macroevo-diversification-audit/v1\",");
    let _ = writeln!(
        s,
        "  \"regime_code\": \"{}\",",
        json_escape(&audit.regime_code)
    );
    let _ = writeln!(s, "  \"total_nodes\": {},", audit.total_nodes);
    let _ = writeln!(s, "  \"extant_lineages\": {},", audit.extant_lineages);
    let _ = writeln!(s, "  \"extinct_lineages\": {},", audit.extinct_lineages);
    let _ = writeln!(s, "  \"max_step\": {},", audit.max_step);
    let _ = writeln!(s, "  \"peak_richness\": {},", audit.peak_richness);
    let _ = writeln!(s, "  \"peak_richness_step\": {},", audit.peak_richness_step);
    let _ = writeln!(
        s,
        "  \"birth_rate_lambda\": {:.6},",
        audit.birth_rate_lambda
    );
    let _ = writeln!(s, "  \"death_rate_mu\": {:.6},", audit.death_rate_mu);
    let _ = writeln!(
        s,
        "  \"net_diversification_r\": {:.6},",
        audit.net_diversification_r
    );
    let _ = writeln!(
        s,
        "  \"extinction_fraction_epsilon\": {:.6},",
        audit.extinction_fraction_epsilon
    );
    let _ = writeln!(
        s,
        "  \"mean_foote_origination\": {:.6},",
        audit.mean_foote_origination
    );
    let _ = writeln!(
        s,
        "  \"mean_foote_extinction\": {:.6},",
        audit.mean_foote_extinction
    );
    let _ = writeln!(
        s,
        "  \"pybus_harvey_gamma\": {:.5},",
        audit.pybus_harvey_gamma
    );
    let _ = writeln!(
        s,
        "  \"radiation_tempo_class\": \"{}\",",
        json_escape(&audit.radiation_tempo_class)
    );
    let _ = writeln!(
        s,
        "  \"colless_imbalance_norm\": {:.5},",
        audit.colless_imbalance_norm
    );
    let _ = writeln!(
        s,
        "  \"mean_root_to_tip_depth\": {:.4},",
        audit.mean_root_to_tip_depth
    );
    let _ = writeln!(
        s,
        "  \"mean_extinct_lifespan_ticks\": {:.4},",
        audit.mean_extinct_lifespan_ticks
    );
    let _ = writeln!(
        s,
        "  \"std_extinct_lifespan_ticks\": {:.4},",
        audit.std_extinct_lifespan_ticks
    );
    let _ = writeln!(
        s,
        "  \"van_valen_lifespan_cv\": {:.5},",
        audit.van_valen_lifespan_cv
    );
    let _ = writeln!(
        s,
        "  \"survivorship_regime\": \"{}\",",
        json_escape(&audit.survivorship_regime)
    );
    let _ = writeln!(
        s,
        "  \"mean_extant_age_ticks\": {:.4},",
        audit.mean_extant_age_ticks
    );
    let _ = writeln!(
        s,
        "  \"total_trophic_edges\": {},",
        audit.total_trophic_edges
    );
    let _ = writeln!(
        s,
        "  \"phylogenetic_niche_conservatism\": {:.5},",
        audit.phylogenetic_niche_conservatism
    );
    let _ = writeln!(
        s,
        "  \"trophic_markov_entropy_bits\": {:.5},",
        audit.trophic_markov_entropy_bits
    );
    let _ = writeln!(
        s,
        "  \"reticulation_to_cladogenesis_ratio\": {:.5},",
        audit.reticulation_to_cladogenesis_ratio
    );
    let _ = writeln!(
        s,
        "  \"dominant_guild_shift\": \"{}\",",
        json_escape(&audit.dominant_guild_shift)
    );

    s.push_str("  \"trophic_matrix\": [\n");
    for (idx, row) in audit.trophic_matrix.iter().enumerate() {
        let comma = if idx + 1 < audit.trophic_matrix.len() {
            ","
        } else {
            ""
        };
        let _ = writeln!(
            s,
            "    {{\"from_guild\": \"{}\", \"edge_count\": {}, \"prob_to_producer\": {:.5}, \"prob_to_syntroph\": {:.5}, \"prob_to_predator\": {:.5}, \"prob_to_holobiont\": {:.5}, \"retention_probability\": {:.5}}}{}",
            json_escape(&row.from_guild),
            row.edge_count,
            row.prob_to_producer,
            row.prob_to_syntroph,
            row.prob_to_predator,
            row.prob_to_holobiont,
            row.retention_probability,
            comma
        );
    }
    s.push_str("  ],\n");

    s.push_str("  \"ltt_series\": [\n");
    for (idx, pt) in audit.ltt_series.iter().enumerate() {
        let comma = if idx + 1 < audit.ltt_series.len() {
            ","
        } else {
            ""
        };
        let _ = writeln!(
            s,
            "    {{\"step\": {}, \"alive_lineages\": {}, \"births\": {}, \"deaths\": {}, \"speciation_splits\": {}, \"reticulations\": {}, \"milestone_events\": {}, \"foote_origination_rate\": {:.5}, \"foote_extinction_rate\": {:.5}, \"ecosystem_order_pop\": {:.4}}}{}",
            pt.step,
            pt.alive_lineages,
            pt.births,
            pt.deaths,
            pt.speciation_splits,
            pt.reticulations,
            pt.milestone_events,
            pt.foote_origination_rate,
            pt.foote_extinction_rate,
            pt.ecosystem_order_pop,
            comma
        );
    }
    s.push_str("  ]\n");
    s.push_str("}\n");
    s
}

/// Formats the Lineage-Through-Time (`LTT`) & Foote per-capita turnover table as RFC 4180 CSV.
pub fn format_macroevo_audit_csv(audit: &MacroevoDiversificationAudit) -> String {
    let mut s = String::with_capacity(2048);
    s.push_str("step,alive_lineages,births,deaths,speciation_splits,reticulations,milestone_events,foote_origination_rate,foote_extinction_rate,ecosystem_order_pop\n");
    for pt in &audit.ltt_series {
        let _ = writeln!(
            s,
            "{},{},{},{},{},{},{},{:.5},{:.5},{:.4}",
            pt.step,
            pt.alive_lineages,
            pt.births,
            pt.deaths,
            pt.speciation_splits,
            pt.reticulations,
            pt.milestone_events,
            pt.foote_origination_rate,
            pt.foote_extinction_rate,
            pt.ecosystem_order_pop
        );
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::engine::{SimulationMode, SimulationWorld};
    use crate::organisms::OrganismKind;
    use crate::regimes::RegimeId;

    #[test]
    fn pybus_harvey_gamma_distinguishes_early_burst_from_late_burst() {
        // Early-burst adaptive radiation: splits clustered near t = 0..10 out of end_time = 100
        let early_splits = [0.0, 2.0, 4.0, 6.0, 8.0, 10.0];
        let gamma_early = compute_pybus_harvey_gamma(&early_splits, 100.0);
        assert!(
            gamma_early < -1.0,
            "expected negative early-burst gamma < -1.0, got {gamma_early}"
        );

        // Late acceleration: splits clustered near t = 90..99 out of end_time = 100
        let late_splits = [0.0, 90.0, 92.0, 94.0, 96.0, 98.0];
        let gamma_late = compute_pybus_harvey_gamma(&late_splits, 100.0);
        assert!(
            gamma_late > 1.0,
            "expected positive late-burst gamma > 1.0, got {gamma_late}"
        );

        // Degenerate / NaN-safe guard
        assert_eq!(compute_pybus_harvey_gamma(&[], 100.0), 0.0);
        assert_eq!(compute_pybus_harvey_gamma(&[f64::NAN, 1.0], 10.0), 0.0);
    }

    #[test]
    fn macroevo_diversification_audit_runs_on_grand_trajectory_and_exports_json_csv() {
        let mut world = SimulationWorld::new(
            OrganismKind::ArtificialIntelligence,
            RegimeId::R35Symbiogenetic,
            SimulationMode::OrganicSandbox,
            8,
            20250813,
        );
        let _epochs = world.run_continuous_grand_trajectory(8);
        let audit = world.compute_macroevo_diversification_audit();

        assert!(audit.total_nodes > 5);
        assert!(audit.extant_lineages > 0);
        assert!(audit.peak_richness >= audit.extant_lineages);
        assert!(audit.birth_rate_lambda >= 0.0 && audit.death_rate_mu >= 0.0);
        assert!((0.0..=1.0).contains(&audit.colless_imbalance_norm));
        assert!((0.0..=1.0).contains(&audit.phylogenetic_niche_conservatism));
        assert!(audit.trophic_markov_entropy_bits >= 0.0 && audit.trophic_markov_entropy_bits <= 2.001);
        assert_eq!(audit.trophic_matrix.len(), 4);
        for row in &audit.trophic_matrix {
            if row.edge_count > 0 {
                let sum = row.prob_to_producer
                    + row.prob_to_syntroph
                    + row.prob_to_predator
                    + row.prob_to_holobiont;
                assert!(
                    (sum - 1.0).abs() < 1e-6,
                    "trophic row {} probabilities must sum to 1.0, got {sum}",
                    row.from_guild
                );
            }
        }
        assert_eq!(audit.ltt_series.len(), audit.max_step + 1);

        let json = SimulationWorld::export_macroevo_diversification_audit_json(&audit);
        assert!(json.contains("\"schema_version\": \"itme-macroevo-diversification-audit/v1\""));
        assert!(json.contains("\"pybus_harvey_gamma\":"));
        assert!(json.contains("\"phylogenetic_niche_conservatism\":"));
        assert!(json.contains("\"trophic_matrix\": ["));

        let csv = SimulationWorld::export_macroevo_diversification_audit_csv(&audit);
        assert_eq!(csv.lines().count(), 1 + audit.ltt_series.len());
        assert!(csv.contains("foote_origination_rate"));
    }
}
