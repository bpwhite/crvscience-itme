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

//! Multilevel Price-Equation Selection Partitioning (Price, 1972; Okasha, 2006),
//! Crow's Opportunity for Selection (`I = Var(w) / w_bar^2`), Fisher's Fundamental
//! Theorem Additive Fitness-Increase Rate (`Var(w) / w_bar`), Clade Niche Differentiation
//! (`R^2_clade`), and ETI Conflict-Policing Efficiency Audit.

use crate::model::{ItmeMetrics, MachineSynthesisState, PlanetaryState};
use crate::organisms::ModeledUnit;
use std::collections::BTreeMap;
use std::fmt::Write as _;

/// Snapshot of policing vs. collapse counters accumulated on `SimulationWorld`.
#[derive(Debug, Clone, Copy, Default)]
pub struct PolicingCounterSnapshot {
    pub apoptotic_culls: usize,
    pub neoplastic_collapses: usize,
    pub policed_eggs: usize,
    pub colony_anarchy_collapses: usize,
    pub antimicrobial_shields: usize,
    pub garden_blight_collapses: usize,
    pub peer_retraction_audits: usize,
    pub archive_corruption_collapses: usize,
    pub formal_proofs_verified: usize,
    pub recursive_model_collapses: usize,
}

/// Per-clade (`species_id`) fitness, informational leverage, and within-clade selection row.
#[derive(Debug, Clone)]
pub struct CladeSelectionRow {
    pub species_id: usize,
    pub member_count: usize,
    pub pop_share: f64,
    pub mean_fitness: f64,
    pub var_fitness: f64,
    pub mean_leverage_li: f64,
    pub var_leverage_li: f64,
    pub mean_complexity_c: f64,
    pub within_clade_cov_w_li: f64,
    pub dominant_guild: String,
}

/// Complete Multilevel Selection, Price Partitioning & ETI Conflict-Policing Audit.
#[derive(Debug, Clone)]
pub struct MultilevelSelectionAudit {
    pub regime_code: String,
    pub history_steps: usize,
    pub final_step: usize,
    pub population_size: usize,
    pub clade_count: usize,
    pub mean_fitness: f64,
    pub fitness_variance: f64,
    /// Crow's Index of Opportunity for Selection `I = Var(w) / w_bar^2`.
    pub crows_opportunity_i: f64,
    /// Fisher's Fundamental Theorem additive fitness-increase rate `Var(w) / w_bar`.
    pub fisher_fitness_rate: f64,
    pub fitness_gini: f64,
    pub leverage_gini: f64,
    pub mean_leverage_li: f64,
    /// Total Price selection differential on `L_I`: `Cov(w, L_I) / w_bar`.
    pub total_selection_li: f64,
    /// Between-clade (higher-level / macro) selection: `Cov_g(W_g, Z_g) / w_bar`.
    pub between_clade_selection_li: f64,
    /// Within-clade (lower-level / micro) selection: `E_g[Cov(w_gi, z_gi)] / w_bar`.
    pub within_clade_selection_li: f64,
    /// Algebraic identity residual `|S_total - (S_between + S_within)|`.
    pub price_identity_residual: f64,
    /// Fraction of absolute selection operating between clades `|S_bet| / (|S_bet| + |S_with|)`.
    pub multilevel_between_share: f64,
    /// Total Price selection differential on functional complexity `C`.
    pub total_selection_complexity: f64,
    /// Clade niche differentiation `R^2_clade = Var_between(L_I) / Var_total(L_I)`.
    pub clade_r2_leverage: f64,
    /// Cumulative `Cov(w, z) / w_bar` across trajectory history.
    pub cumulative_price_selection: f64,
    /// Cumulative `E[w * Delta z] / w_bar` across trajectory history.
    pub cumulative_price_transmission: f64,
    pub positive_selection_tick_pct: f64,
    /// ETI Individuality tier population shares (`%`).
    pub holobiont_pct: f64,
    pub multicellular_pct: f64,
    pub eusocial_pct: f64,
    pub agricultural_pct: f64,
    pub cultural_pct: f64,
    pub archival_pct: f64,
    pub formal_ai_pct: f64,
    pub gaia_steward_pct: f64,
    /// Conflict-suppression policing totals vs. collapses.
    pub total_policing_events: usize,
    pub total_conflict_collapses: usize,
    /// Composite conflict-policing efficiency in `[0.0, 1.0]`.
    pub policing_efficiency_index: f64,
    pub selection_regime: String,
    pub clades: Vec<CladeSelectionRow>,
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

/// Computes the standard Gini coefficient in `[0.0, 1.0]` for a slice of non-negative values.
pub fn compute_gini_coefficient(vals: &[f64]) -> f64 {
    if vals.len() < 2 {
        return 0.0;
    }
    let mut sorted: Vec<f64> = vals
        .iter()
        .map(|&v| finite_or(v, 0.0).max(0.0))
        .collect();
    sorted.sort_by(|a, b| a.total_cmp(b));
    let total: f64 = sorted.iter().sum();
    if total <= 1.0e-12 {
        return 0.0;
    }
    let n = sorted.len() as f64;
    let mut weighted_sum = 0.0_f64;
    for (idx, &v) in sorted.iter().enumerate() {
        weighted_sum += (2.0 * (idx as f64 + 1.0) - n - 1.0) * v;
    }
    (weighted_sum / (n * total)).clamp(0.0, 1.0)
}

/// Computes exact multilevel Price-equation partitioning (`S_total = S_between + S_within`)
/// over `(clade_id, fitness, trait_val)` samples.
///
/// Returns `(mean_w, var_w, mean_z, var_z, s_total, s_between, s_within, r2_clade)`.
pub fn partition_multilevel_price(
    samples: &[(usize, f64, f64)],
) -> (f64, f64, f64, f64, f64, f64, f64, f64) {
    let n = samples.len();
    if n == 0 {
        return (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
    }
    let nf = n as f64;
    let mean_w = samples.iter().map(|s| finite_or(s.1, 0.0)).sum::<f64>() / nf;
    let mean_z = samples.iter().map(|s| finite_or(s.2, 0.0)).sum::<f64>() / nf;

    let mut var_w = 0.0_f64;
    let mut var_z = 0.0_f64;
    let mut cov_tot = 0.0_f64;
    let mut groups: BTreeMap<usize, Vec<(f64, f64)>> = BTreeMap::new();

    for &(cid, w_raw, z_raw) in samples {
        let w = finite_or(w_raw, 0.0);
        let z = finite_or(z_raw, 0.0);
        let dw = w - mean_w;
        let dz = z - mean_z;
        var_w += dw * dw;
        var_z += dz * dz;
        cov_tot += dw * dz;
        groups.entry(cid).or_default().push((w, z));
    }
    var_w /= nf;
    var_z /= nf;
    cov_tot /= nf;

    let mut cov_between = 0.0_f64;
    let mut cov_within = 0.0_f64;
    let mut var_z_between = 0.0_f64;

    for members in groups.values() {
        let ng = members.len() as f64;
        let p_g = ng / nf;
        let w_g = members.iter().map(|m| m.0).sum::<f64>() / ng;
        let z_g = members.iter().map(|m| m.1).sum::<f64>() / ng;
        cov_between += p_g * (w_g - mean_w) * (z_g - mean_z);
        var_z_between += p_g * (z_g - mean_z).powi(2);
        let cov_g = members
            .iter()
            .map(|&(w, z)| (w - w_g) * (z - z_g))
            .sum::<f64>()
            / ng;
        cov_within += p_g * cov_g;
    }

    let denom_w = if mean_w.abs() > 1.0e-12 { mean_w } else { 1.0 };
    let s_total = cov_tot / denom_w;
    let s_between = cov_between / denom_w;
    let s_within = cov_within / denom_w;
    let r2_clade = if var_z > 1.0e-12 {
        (var_z_between / var_z).clamp(0.0, 1.0)
    } else {
        0.0
    };

    (
        finite_or(mean_w, 0.0),
        finite_or(var_w.max(0.0), 0.0),
        finite_or(mean_z, 0.0),
        finite_or(var_z.max(0.0), 0.0),
        finite_or(s_total, 0.0),
        finite_or(s_between, 0.0),
        finite_or(s_within, 0.0),
        finite_or(r2_clade, 0.0),
    )
}

/// Computes a complete [`MultilevelSelectionAudit`] from extant population units,
/// trajectory history, and policing counters.
pub fn compute_multilevel_selection_audit(
    population: &[ModeledUnit],
    history: &[ItmeMetrics],
    policing: PolicingCounterSnapshot,
    regime_code: &str,
) -> MultilevelSelectionAudit {
    let history_steps = history.len();
    let final_step = history.last().map(|m| m.step).unwrap_or(0);

    let cumulative_price_selection: f64 = history
        .iter()
        .map(|m| finite_or(m.price.selection_covariance, 0.0))
        .sum();
    let cumulative_price_transmission: f64 = history
        .iter()
        .map(|m| finite_or(m.price.transmission_bias, 0.0))
        .sum();
    let positive_selection_tick_pct = if history.is_empty() {
        0.0
    } else {
        let pos = history
            .iter()
            .filter(|m| m.price.selection_covariance > 1.0e-9)
            .count();
        (pos as f64) * 100.0 / (history.len() as f64)
    };

    let total_policing_events = policing.apoptotic_culls
        + policing.policed_eggs
        + policing.antimicrobial_shields
        + policing.peer_retraction_audits
        + policing.formal_proofs_verified;
    let total_conflict_collapses = policing.neoplastic_collapses
        + policing.colony_anarchy_collapses
        + policing.garden_blight_collapses
        + policing.archive_corruption_collapses
        + policing.recursive_model_collapses;
    let policing_efficiency_index = if total_policing_events + total_conflict_collapses == 0 {
        1.0
    } else {
        (total_policing_events as f64)
            / ((total_policing_events + total_conflict_collapses) as f64)
    };

    if population.is_empty() {
        return MultilevelSelectionAudit {
            regime_code: regime_code.to_string(),
            history_steps,
            final_step,
            population_size: 0,
            clade_count: 0,
            mean_fitness: 0.0,
            fitness_variance: 0.0,
            crows_opportunity_i: 0.0,
            fisher_fitness_rate: 0.0,
            fitness_gini: 0.0,
            leverage_gini: 0.0,
            mean_leverage_li: 0.0,
            total_selection_li: 0.0,
            between_clade_selection_li: 0.0,
            within_clade_selection_li: 0.0,
            price_identity_residual: 0.0,
            multilevel_between_share: 0.0,
            total_selection_complexity: 0.0,
            clade_r2_leverage: 0.0,
            cumulative_price_selection,
            cumulative_price_transmission,
            positive_selection_tick_pct,
            holobiont_pct: 0.0,
            multicellular_pct: 0.0,
            eusocial_pct: 0.0,
            agricultural_pct: 0.0,
            cultural_pct: 0.0,
            archival_pct: 0.0,
            formal_ai_pct: 0.0,
            gaia_steward_pct: 0.0,
            total_policing_events,
            total_conflict_collapses,
            policing_efficiency_index,
            selection_regime: "Extinct / Empty".to_string(),
            clades: Vec::new(),
        };
    }

    let n = population.len();
    let nf = n as f64;

    let mut li_samples: Vec<(usize, f64, f64)> = Vec::with_capacity(n);
    let mut comp_samples: Vec<(usize, f64, f64)> = Vec::with_capacity(n);
    let mut fitness_vals: Vec<f64> = Vec::with_capacity(n);
    let mut leverage_vals: Vec<f64> = Vec::with_capacity(n);
    let mut by_clade: BTreeMap<usize, Vec<&ModeledUnit>> = BTreeMap::new();

    let mut holobiont_cnt = 0usize;
    let mut multicell_cnt = 0usize;
    let mut eusocial_cnt = 0usize;
    let mut agro_cnt = 0usize;
    let mut cultural_cnt = 0usize;
    let mut archival_cnt = 0usize;
    let mut formal_ai_cnt = 0usize;
    let mut gaia_cnt = 0usize;

    for u in population {
        let w = finite_or(u.fitness, 0.0).max(0.0);
        let s_eff = finite_or(u.structure_s, 2.0).max(2.0);
        let c_val = finite_or(u.complexity_c, 0.08).max(0.0);
        let li = c_val / s_eff;

        li_samples.push((u.species_id, w, li));
        comp_samples.push((u.species_id, w, c_val));
        fitness_vals.push(w);
        leverage_vals.push(li);
        by_clade.entry(u.species_id).or_default().push(u);

        if u.endo_tier > 0 || !u.endosymbiont_sequence.is_empty() {
            holobiont_cnt += 1;
        }
        if u.multicell_state.is_multicellular() {
            multicell_cnt += 1;
        }
        if u.eusocial_state.is_eusocial() {
            eusocial_cnt += 1;
        }
        if u.agriculture_state.is_farming() {
            agro_cnt += 1;
        }
        if u.cultural_state.is_cumulative_ratchet() {
            cultural_cnt += 1;
        }
        if u.exosomatic_state.has_written_archive() {
            archival_cnt += 1;
        }
        if matches!(
            u.machine_synthesis_state,
            MachineSynthesisState::MachineVerifiedSymbiosis
        ) {
            formal_ai_cnt += 1;
        }
        if matches!(u.planetary_epoch, PlanetaryState::HomeostaticAwakening) {
            gaia_cnt += 1;
        }
    }

    let (
        mean_fitness,
        fitness_variance,
        mean_leverage_li,
        _var_li,
        total_selection_li,
        between_clade_selection_li,
        within_clade_selection_li,
        clade_r2_leverage,
    ) = partition_multilevel_price(&li_samples);
    let (_, _, _, _, total_selection_complexity, _, _, _) =
        partition_multilevel_price(&comp_samples);

    let price_identity_residual =
        (total_selection_li - (between_clade_selection_li + within_clade_selection_li)).abs();
    let mls_denom = between_clade_selection_li.abs() + within_clade_selection_li.abs();
    let multilevel_between_share = if mls_denom > 1.0e-12 {
        (between_clade_selection_li.abs() / mls_denom).clamp(0.0, 1.0)
    } else {
        0.0
    };

    let crows_opportunity_i = if mean_fitness > 1.0e-12 {
        finite_or(fitness_variance / (mean_fitness * mean_fitness), 0.0)
    } else {
        0.0
    };
    let fisher_fitness_rate = if mean_fitness > 1.0e-12 {
        finite_or(fitness_variance / mean_fitness, 0.0)
    } else {
        0.0
    };

    let fitness_gini = compute_gini_coefficient(&fitness_vals);
    let leverage_gini = compute_gini_coefficient(&leverage_vals);

    let mut clades = Vec::with_capacity(by_clade.len());
    for (species_id, members) in by_clade {
        let ng = members.len() as f64;
        let pop_share = ng / nf;
        let mean_w = members
            .iter()
            .map(|u| finite_or(u.fitness, 0.0).max(0.0))
            .sum::<f64>()
            / ng;
        let mean_li = members
            .iter()
            .map(|u| finite_or(u.complexity_c, 0.08).max(0.0) / finite_or(u.structure_s, 2.0).max(2.0))
            .sum::<f64>()
            / ng;
        let mean_c = members
            .iter()
            .map(|u| finite_or(u.complexity_c, 0.08).max(0.0))
            .sum::<f64>()
            / ng;
        let var_w = members
            .iter()
            .map(|u| (finite_or(u.fitness, 0.0).max(0.0) - mean_w).powi(2))
            .sum::<f64>()
            / ng;
        let var_li = members
            .iter()
            .map(|u| {
                let li = finite_or(u.complexity_c, 0.08).max(0.0)
                    / finite_or(u.structure_s, 2.0).max(2.0);
                (li - mean_li).powi(2)
            })
            .sum::<f64>()
            / ng;
        let cov_w_li = members
            .iter()
            .map(|u| {
                let w = finite_or(u.fitness, 0.0).max(0.0);
                let li = finite_or(u.complexity_c, 0.08).max(0.0)
                    / finite_or(u.structure_s, 2.0).max(2.0);
                (w - mean_w) * (li - mean_li)
            })
            .sum::<f64>()
            / ng;

        let mut guild_counts: BTreeMap<&'static str, usize> = BTreeMap::new();
        for u in &members {
            *guild_counts.entry(u.guild.short_code()).or_insert(0) += 1;
        }
        let dominant_guild = guild_counts
            .into_iter()
            .max_by_key(|&(_, c)| c)
            .map(|(g, _)| g.to_string())
            .unwrap_or_else(|| "Unknown".to_string());

        clades.push(CladeSelectionRow {
            species_id,
            member_count: members.len(),
            pop_share,
            mean_fitness: finite_or(mean_w, 0.0),
            var_fitness: finite_or(var_w.max(0.0), 0.0),
            mean_leverage_li: finite_or(mean_li, 0.0),
            var_leverage_li: finite_or(var_li.max(0.0), 0.0),
            mean_complexity_c: finite_or(mean_c, 0.0),
            within_clade_cov_w_li: finite_or(cov_w_li, 0.0),
            dominant_guild,
        });
    }
    clades.sort_by(|a, b| {
        b.member_count
            .cmp(&a.member_count)
            .then_with(|| a.species_id.cmp(&b.species_id))
    });

    let pct = |c: usize| -> f64 { (c as f64) * 100.0 / nf };
    let selection_regime = if crows_opportunity_i < 0.005 {
        "Quasi-Neutral / Stabilizing".to_string()
    } else if multilevel_between_share >= 0.60 && between_clade_selection_li > 0.0 {
        "Macro-Clade / Higher-Level Driven".to_string()
    } else if total_selection_li < -1.0e-4 {
        "Purifying / Complexity Retrenchment".to_string()
    } else {
        "Within-Clade Adaptive Expansion".to_string()
    };

    MultilevelSelectionAudit {
        regime_code: regime_code.to_string(),
        history_steps,
        final_step,
        population_size: n,
        clade_count: clades.len(),
        mean_fitness,
        fitness_variance,
        crows_opportunity_i,
        fisher_fitness_rate,
        fitness_gini,
        leverage_gini,
        mean_leverage_li,
        total_selection_li,
        between_clade_selection_li,
        within_clade_selection_li,
        price_identity_residual,
        multilevel_between_share,
        total_selection_complexity,
        clade_r2_leverage,
        cumulative_price_selection,
        cumulative_price_transmission,
        positive_selection_tick_pct,
        holobiont_pct: pct(holobiont_cnt),
        multicellular_pct: pct(multicell_cnt),
        eusocial_pct: pct(eusocial_cnt),
        agricultural_pct: pct(agro_cnt),
        cultural_pct: pct(cultural_cnt),
        archival_pct: pct(archival_cnt),
        formal_ai_pct: pct(formal_ai_cnt),
        gaia_steward_pct: pct(gaia_cnt),
        total_policing_events,
        total_conflict_collapses,
        policing_efficiency_index,
        selection_regime,
        clades,
    }
}

/// Formats a [`MultilevelSelectionAudit`] into deterministic RFC 8259 JSON.
pub fn format_selection_audit_json(audit: &MultilevelSelectionAudit) -> String {
    let mut out = String::with_capacity(4096);
    let _ = writeln!(out, "{{");
    let _ = writeln!(out, "  \"schema_version\": \"1.0\",");
    let _ = writeln!(out, "  \"regime_code\": \"{}\",", json_escape(&audit.regime_code));
    let _ = writeln!(out, "  \"history_steps\": {},", audit.history_steps);
    let _ = writeln!(out, "  \"final_step\": {},", audit.final_step);
    let _ = writeln!(out, "  \"population_size\": {},", audit.population_size);
    let _ = writeln!(out, "  \"clade_count\": {},", audit.clade_count);
    let _ = writeln!(out, "  \"mean_fitness\": {:.6},", audit.mean_fitness);
    let _ = writeln!(out, "  \"fitness_variance\": {:.6},", audit.fitness_variance);
    let _ = writeln!(out, "  \"crows_opportunity_i\": {:.6},", audit.crows_opportunity_i);
    let _ = writeln!(out, "  \"fisher_fitness_rate\": {:.6},", audit.fisher_fitness_rate);
    let _ = writeln!(out, "  \"fitness_gini\": {:.6},", audit.fitness_gini);
    let _ = writeln!(out, "  \"leverage_gini\": {:.6},", audit.leverage_gini);
    let _ = writeln!(out, "  \"mean_leverage_li\": {:.6},", audit.mean_leverage_li);
    let _ = writeln!(out, "  \"total_selection_li\": {:.6},", audit.total_selection_li);
    let _ = writeln!(
        out,
        "  \"between_clade_selection_li\": {:.6},",
        audit.between_clade_selection_li
    );
    let _ = writeln!(
        out,
        "  \"within_clade_selection_li\": {:.6},",
        audit.within_clade_selection_li
    );
    let _ = writeln!(
        out,
        "  \"price_identity_residual\": {:.3e},",
        audit.price_identity_residual
    );
    let _ = writeln!(
        out,
        "  \"multilevel_between_share\": {:.6},",
        audit.multilevel_between_share
    );
    let _ = writeln!(
        out,
        "  \"total_selection_complexity\": {:.6},",
        audit.total_selection_complexity
    );
    let _ = writeln!(out, "  \"clade_r2_leverage\": {:.6},", audit.clade_r2_leverage);
    let _ = writeln!(
        out,
        "  \"cumulative_price_selection\": {:.6},",
        audit.cumulative_price_selection
    );
    let _ = writeln!(
        out,
        "  \"cumulative_price_transmission\": {:.6},",
        audit.cumulative_price_transmission
    );
    let _ = writeln!(
        out,
        "  \"positive_selection_tick_pct\": {:.2},",
        audit.positive_selection_tick_pct
    );
    let _ = writeln!(out, "  \"eti_census_pct\": {{");
    let _ = writeln!(out, "    \"holobiont\": {:.2},", audit.holobiont_pct);
    let _ = writeln!(out, "    \"multicellular\": {:.2},", audit.multicellular_pct);
    let _ = writeln!(out, "    \"eusocial\": {:.2},", audit.eusocial_pct);
    let _ = writeln!(out, "    \"agricultural\": {:.2},", audit.agricultural_pct);
    let _ = writeln!(out, "    \"cultural\": {:.2},", audit.cultural_pct);
    let _ = writeln!(out, "    \"archival\": {:.2},", audit.archival_pct);
    let _ = writeln!(out, "    \"formal_ai\": {:.2},", audit.formal_ai_pct);
    let _ = writeln!(out, "    \"gaia_steward\": {:.2}", audit.gaia_steward_pct);
    let _ = writeln!(out, "  }},");
    let _ = writeln!(out, "  \"total_policing_events\": {},", audit.total_policing_events);
    let _ = writeln!(
        out,
        "  \"total_conflict_collapses\": {},",
        audit.total_conflict_collapses
    );
    let _ = writeln!(
        out,
        "  \"policing_efficiency_index\": {:.6},",
        audit.policing_efficiency_index
    );
    let _ = writeln!(
        out,
        "  \"selection_regime\": \"{}\",",
        json_escape(&audit.selection_regime)
    );
    let _ = writeln!(out, "  \"clades\": [");
    for (idx, c) in audit.clades.iter().enumerate() {
        let comma = if idx + 1 < audit.clades.len() { "," } else { "" };
        let _ = writeln!(
            out,
            "    {{\"species_id\": {}, \"member_count\": {}, \"pop_share\": {:.6}, \"mean_fitness\": {:.6}, \"var_fitness\": {:.6}, \"mean_leverage_li\": {:.6}, \"var_leverage_li\": {:.6}, \"mean_complexity_c\": {:.6}, \"within_clade_cov_w_li\": {:.6}, \"dominant_guild\": \"{}\"}}{}",
            c.species_id,
            c.member_count,
            c.pop_share,
            c.mean_fitness,
            c.var_fitness,
            c.mean_leverage_li,
            c.var_leverage_li,
            c.mean_complexity_c,
            c.within_clade_cov_w_li,
            json_escape(&c.dominant_guild),
            comma
        );
    }
    let _ = writeln!(out, "  ]");
    let _ = writeln!(out, "}}");
    out
}

/// Formats a [`MultilevelSelectionAudit`] into a tidy per-clade RFC 4180 CSV table.
pub fn format_selection_audit_csv(audit: &MultilevelSelectionAudit) -> String {
    let mut out = String::with_capacity(1024);
    let _ = writeln!(
        out,
        "species_id,member_count,pop_share,mean_fitness,var_fitness,mean_leverage_li,var_leverage_li,mean_complexity_c,within_clade_cov_w_li,dominant_guild"
    );
    for c in &audit.clades {
        let _ = writeln!(
            out,
            "{},{},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{}",
            c.species_id,
            c.member_count,
            c.pop_share,
            c.mean_fitness,
            c.var_fitness,
            c.mean_leverage_li,
            c.var_leverage_li,
            c.mean_complexity_c,
            c.within_clade_cov_w_li,
            c.dominant_guild
        );
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::engine::{SimulationMode, SimulationWorld};
    use crate::organisms::OrganismKind;
    use crate::regimes::RegimeId;

    #[test]
    fn multilevel_price_identity_holds_to_machine_precision() {
        // Two clades with distinct means and non-trivial within-clade covariances
        let samples = vec![
            (1usize, 1.0_f64, 2.0_f64),
            (1usize, 2.0_f64, 3.0_f64),
            (1usize, 3.0_f64, 4.0_f64),
            (2usize, 4.0_f64, 10.0_f64),
            (2usize, 6.0_f64, 8.0_f64),
            (2usize, 5.0_f64, 9.0_f64),
        ];
        let (mean_w, var_w, _mean_z, _var_z, s_tot, s_bet, s_with, r2) =
            partition_multilevel_price(&samples);
        assert!((mean_w - 3.5).abs() < 1e-12);
        assert!(var_w > 0.0);
        assert!(
            (s_tot - (s_bet + s_with)).abs() < 1e-12,
            "Price identity violated: s_tot={s_tot}, s_bet+s_with={}",
            s_bet + s_with
        );
        // Clade 1 has positive within cov, clade 2 has negative within cov; between-clade cov is strongly positive
        assert!(s_bet > 0.0);
        assert!(r2 > 0.85 && r2 <= 1.0);

        // Gini check on uniform vs skewed distribution
        assert!(compute_gini_coefficient(&[5.0, 5.0, 5.0, 5.0]).abs() < 1e-12);
        assert!(compute_gini_coefficient(&[0.0, 0.0, 0.0, 10.0]) > 0.70);
    }

    #[test]
    fn grand_trajectory_selection_audit_produces_valid_metrics_and_exports() {
        let mut world = SimulationWorld::new(
            OrganismKind::ArtificialIntelligence,
            RegimeId::R35Symbiogenetic,
            SimulationMode::OrganicSandbox,
            8,
            20250813,
        );
        let _ = world.run_continuous_grand_trajectory(8);
        let audit = world.compute_multilevel_selection_audit();

        assert!(audit.population_size > 0);
        assert!(audit.clade_count >= 1);
        assert!(audit.price_identity_residual < 1e-10);
        assert!(audit.crows_opportunity_i >= 0.0 && audit.crows_opportunity_i.is_finite());
        assert!(audit.fisher_fitness_rate >= 0.0 && audit.fisher_fitness_rate.is_finite());
        assert!((0.0..=1.0).contains(&audit.fitness_gini));
        assert!((0.0..=1.0).contains(&audit.leverage_gini));
        assert!((0.0..=1.0).contains(&audit.multilevel_between_share));
        assert!((0.0..=1.0).contains(&audit.clade_r2_leverage));
        assert!((0.0..=1.0).contains(&audit.policing_efficiency_index));

        let json = SimulationWorld::export_multilevel_selection_audit_json(&audit);
        assert!(json.contains("\"crows_opportunity_i\":"));
        assert!(json.contains("\"between_clade_selection_li\":"));
        assert!(json.contains("\"eti_census_pct\":"));
        assert!(json.contains("\"clades\": ["));

        let csv = SimulationWorld::export_multilevel_selection_audit_csv(&audit);
        assert_eq!(csv.lines().count(), 1 + audit.clades.len());
    }
}
