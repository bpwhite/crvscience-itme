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

//! Thermodynamic Exergy, Landauer Maintenance Efficiency, Multi-Channel Information
//! Portfolio Diversity & Rockström-Style Planetary Boundary Margin Audit.

use crate::model::ItmeMetrics;
use std::fmt::Write as _;

/// Trajectory-level thermodynamic efficiency, 4-channel information portfolio,
/// Eigen error-threshold headroom, and planetary boundary safety-margin audit.
#[derive(Debug, Clone)]
pub struct ThermodynamicBoundaryAudit {
    pub regime_code: String,
    pub history_steps: usize,
    pub final_step: usize,
    pub mean_net_exergy_phi: f64,
    pub final_net_exergy_phi: f64,
    pub mean_landauer_cost_q: f64,
    pub final_landauer_cost_q: f64,
    pub cumulative_landauer_dissipation: f64,
    /// Fraction of gross harvested exergy retained above Landauer maintenance cost `[-1.0, 1.0]`.
    pub landauer_efficiency_eta: f64,
    pub mean_entropy_production_rate: f64,
    pub final_entropy_production_rate: f64,
    pub mean_planetary_exergy_budget: f64,
    pub final_chemical_disequilibrium_bits: f64,
    pub genetic_structure_bits: f64,
    pub cultural_repertoire_bits: f64,
    pub exosomatic_archive_bits: f64,
    pub verified_theorem_bits: f64,
    pub total_multichannel_bits: f64,
    pub non_genetic_info_share: f64,
    /// Shannon diversity `H_chan` across the 4 heritable channels (`[0.0, 2.0]` bits).
    pub channel_shannon_diversity_bits: f64,
    /// Relative Eigen error-threshold headroom `(L_eigen_max - L_RNA) / max(1, L_eigen_max)`.
    pub eigen_headroom_ratio: f64,
    /// Atmospheric O2 margin relative to the 0.25 PAL GOE threshold (`O2 - 0.25`).
    pub o2_goe_margin: f64,
    /// Atmospheric CO2 headroom below the 1,000 ppm hothouse boundary `(1000 - CO2) / 1000`.
    pub co2_hothouse_headroom: f64,
    pub final_nutrient_pool: f64,
    /// Planetary boundary safety index `clamp(1.0 - boundary_transgression_load, 0.0, 1.0)`.
    pub boundary_safety_index: f64,
    pub final_downside_stability_st: f64,
    pub final_ecosystem_order_pop: f64,
    pub final_order_velocity_vo: f64,
    pub planetary_status: String,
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

/// Computes a [`ThermodynamicBoundaryAudit`] from a trajectory's `ItmeMetrics` history.
pub fn compute_thermodynamic_boundary_audit(
    history: &[ItmeMetrics],
    regime_code: &str,
) -> ThermodynamicBoundaryAudit {
    let Some(last) = history.last() else {
        return ThermodynamicBoundaryAudit {
            regime_code: regime_code.to_string(),
            history_steps: 0,
            final_step: 0,
            mean_net_exergy_phi: 0.0,
            final_net_exergy_phi: 0.0,
            mean_landauer_cost_q: 0.0,
            final_landauer_cost_q: 0.0,
            cumulative_landauer_dissipation: 0.0,
            landauer_efficiency_eta: 0.0,
            mean_entropy_production_rate: 0.0,
            final_entropy_production_rate: 0.0,
            mean_planetary_exergy_budget: 0.0,
            final_chemical_disequilibrium_bits: 0.0,
            genetic_structure_bits: 0.0,
            cultural_repertoire_bits: 0.0,
            exosomatic_archive_bits: 0.0,
            verified_theorem_bits: 0.0,
            total_multichannel_bits: 0.0,
            non_genetic_info_share: 0.0,
            channel_shannon_diversity_bits: 0.0,
            eigen_headroom_ratio: 0.0,
            o2_goe_margin: -0.25,
            co2_hothouse_headroom: 0.0,
            final_nutrient_pool: 0.0,
            boundary_safety_index: 1.0,
            final_downside_stability_st: 0.0,
            final_ecosystem_order_pop: 0.0,
            final_order_velocity_vo: 0.0,
            planetary_status: "Empty".to_string(),
        };
    };

    let n = history.len() as f64;
    let mut sum_phi = 0.0;
    let mut sum_q = 0.0;
    let mut sum_epr = 0.0;
    let mut sum_exergy = 0.0;
    for m in history {
        sum_phi += m.net_exergy_phi;
        sum_q += m.landauer_cost_q;
        sum_epr += m.entropy_production_rate;
        sum_exergy += m.planetary_exergy_budget;
    }

    let mean_net_exergy_phi = sum_phi / n;
    let mean_landauer_cost_q = sum_q / n;
    let mean_entropy_production_rate = sum_epr / n;
    let mean_planetary_exergy_budget = sum_exergy / n;

    let gross_proxy = last.net_exergy_phi.max(0.0) + last.landauer_cost_q.max(0.0);
    let landauer_efficiency_eta = if gross_proxy > 1e-12 {
        (last.net_exergy_phi / gross_proxy).clamp(-1.0, 1.0)
    } else {
        0.0
    };

    let ch_gen = last.structure_s.max(0.0);
    let ch_cul = last.mean_cultural_repertoire_bits.max(0.0);
    let ch_arc = last.mean_exosomatic_archive_bits.max(0.0);
    let ch_thm = last.mean_verified_theorem_bits.max(0.0);
    let total_multichannel_bits = ch_gen + ch_cul + ch_arc + ch_thm;
    let non_genetic_info_share = if total_multichannel_bits > 1e-12 {
        ((ch_cul + ch_arc + ch_thm) / total_multichannel_bits).clamp(0.0, 1.0)
    } else {
        0.0
    };

    let mut channel_shannon_diversity_bits = 0.0;
    if total_multichannel_bits > 1e-12 {
        for &c in &[ch_gen, ch_cul, ch_arc, ch_thm] {
            let p = c / total_multichannel_bits;
            if p > 1e-12 {
                channel_shannon_diversity_bits -= p * p.log2();
            }
        }
    }

    let l_eigen = (last.eigen_max_length_nt.max(1)) as f64;
    let eigen_headroom_ratio = ((l_eigen - last.mean_rna_oligomer_nt) / l_eigen).clamp(-2.0, 1.0);
    let o2_goe_margin = last.planetary_o2_level - 0.25;
    let co2_hothouse_headroom = (1000.0 - last.planetary_co2_ppm) / 1000.0;
    let boundary_safety_index = (1.0 - last.boundary_transgression_load).clamp(0.0, 1.0);

    let planetary_status = if boundary_safety_index < 0.65 || last.planetary_co2_ppm > 1000.0 {
        "Boundary-Stress"
    } else if last.planetary_o2_level >= 0.75
        && last.planetary_co2_ppm <= 450.0
        && boundary_safety_index >= 0.85
    {
        "Gaia-Homeostatic"
    } else if last.planetary_o2_level >= 0.25 {
        "Oxic-Transition"
    } else {
        "Anoxic-Prebiotic"
    }
    .to_string();

    ThermodynamicBoundaryAudit {
        regime_code: regime_code.to_string(),
        history_steps: history.len(),
        final_step: last.step,
        mean_net_exergy_phi,
        final_net_exergy_phi: last.net_exergy_phi,
        mean_landauer_cost_q,
        final_landauer_cost_q: last.landauer_cost_q,
        cumulative_landauer_dissipation: sum_q,
        landauer_efficiency_eta,
        mean_entropy_production_rate,
        final_entropy_production_rate: last.entropy_production_rate,
        mean_planetary_exergy_budget,
        final_chemical_disequilibrium_bits: last.chemical_disequilibrium_bits,
        genetic_structure_bits: ch_gen,
        cultural_repertoire_bits: ch_cul,
        exosomatic_archive_bits: ch_arc,
        verified_theorem_bits: ch_thm,
        total_multichannel_bits,
        non_genetic_info_share,
        channel_shannon_diversity_bits,
        eigen_headroom_ratio,
        o2_goe_margin,
        co2_hothouse_headroom,
        final_nutrient_pool: last.planetary_nutrient_pool,
        boundary_safety_index,
        final_downside_stability_st: last.stability_st,
        final_ecosystem_order_pop: last.ecosystem_order_pop,
        final_order_velocity_vo: last.order_velocity_vo,
        planetary_status,
    }
}

/// Formats a [`ThermodynamicBoundaryAudit`] as deterministic RFC 8259 JSON.
pub fn format_thermo_boundary_audit_json(a: &ThermodynamicBoundaryAudit) -> String {
    let mut s = String::with_capacity(1024);
    let _ = writeln!(s, "{{");
    let _ = writeln!(s, "  \"regime_code\": \"{}\",", json_escape(&a.regime_code));
    let _ = writeln!(s, "  \"history_steps\": {},", a.history_steps);
    let _ = writeln!(s, "  \"final_step\": {},", a.final_step);
    let _ = writeln!(s, "  \"mean_net_exergy_phi\": {:.6},", a.mean_net_exergy_phi);
    let _ = writeln!(s, "  \"final_net_exergy_phi\": {:.6},", a.final_net_exergy_phi);
    let _ = writeln!(s, "  \"mean_landauer_cost_q\": {:.6},", a.mean_landauer_cost_q);
    let _ = writeln!(s, "  \"final_landauer_cost_q\": {:.6},", a.final_landauer_cost_q);
    let _ = writeln!(s, "  \"cumulative_landauer_dissipation\": {:.6},", a.cumulative_landauer_dissipation);
    let _ = writeln!(s, "  \"landauer_efficiency_eta\": {:.6},", a.landauer_efficiency_eta);
    let _ = writeln!(s, "  \"mean_entropy_production_rate\": {:.6},", a.mean_entropy_production_rate);
    let _ = writeln!(s, "  \"final_entropy_production_rate\": {:.6},", a.final_entropy_production_rate);
    let _ = writeln!(s, "  \"mean_planetary_exergy_budget\": {:.6},", a.mean_planetary_exergy_budget);
    let _ = writeln!(s, "  \"final_chemical_disequilibrium_bits\": {:.6},", a.final_chemical_disequilibrium_bits);
    let _ = writeln!(s, "  \"genetic_structure_bits\": {:.6},", a.genetic_structure_bits);
    let _ = writeln!(s, "  \"cultural_repertoire_bits\": {:.6},", a.cultural_repertoire_bits);
    let _ = writeln!(s, "  \"exosomatic_archive_bits\": {:.6},", a.exosomatic_archive_bits);
    let _ = writeln!(s, "  \"verified_theorem_bits\": {:.6},", a.verified_theorem_bits);
    let _ = writeln!(s, "  \"total_multichannel_bits\": {:.6},", a.total_multichannel_bits);
    let _ = writeln!(s, "  \"non_genetic_info_share\": {:.6},", a.non_genetic_info_share);
    let _ = writeln!(s, "  \"channel_shannon_diversity_bits\": {:.6},", a.channel_shannon_diversity_bits);
    let _ = writeln!(s, "  \"eigen_headroom_ratio\": {:.6},", a.eigen_headroom_ratio);
    let _ = writeln!(s, "  \"o2_goe_margin\": {:.6},", a.o2_goe_margin);
    let _ = writeln!(s, "  \"co2_hothouse_headroom\": {:.6},", a.co2_hothouse_headroom);
    let _ = writeln!(s, "  \"final_nutrient_pool\": {:.6},", a.final_nutrient_pool);
    let _ = writeln!(s, "  \"boundary_safety_index\": {:.6},", a.boundary_safety_index);
    let _ = writeln!(s, "  \"final_downside_stability_st\": {:.6},", a.final_downside_stability_st);
    let _ = writeln!(s, "  \"final_ecosystem_order_pop\": {:.6},", a.final_ecosystem_order_pop);
    let _ = writeln!(s, "  \"final_order_velocity_vo\": {:.6},", a.final_order_velocity_vo);
    let _ = writeln!(s, "  \"planetary_status\": \"{}\"", json_escape(&a.planetary_status));
    let _ = writeln!(s, "}}");
    s
}

/// Formats a [`ThermodynamicBoundaryAudit`] as a tidy single-row RFC 4180 CSV ledger.
pub fn format_thermo_boundary_audit_csv(a: &ThermodynamicBoundaryAudit) -> String {
    let mut s = String::from(
        "regime_code,history_steps,final_step,mean_net_exergy_phi,final_net_exergy_phi,mean_landauer_cost_q,cumulative_landauer_dissipation,landauer_efficiency_eta,mean_entropy_production_rate,mean_planetary_exergy_budget,final_chemical_disequilibrium_bits,total_multichannel_bits,non_genetic_info_share,channel_shannon_diversity_bits,eigen_headroom_ratio,o2_goe_margin,co2_hothouse_headroom,final_nutrient_pool,boundary_safety_index,final_downside_stability_st,final_ecosystem_order_pop,planetary_status\n",
    );
    let _ = writeln!(
        s,
        "{},{},{},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{}",
        a.regime_code,
        a.history_steps,
        a.final_step,
        a.mean_net_exergy_phi,
        a.final_net_exergy_phi,
        a.mean_landauer_cost_q,
        a.cumulative_landauer_dissipation,
        a.landauer_efficiency_eta,
        a.mean_entropy_production_rate,
        a.mean_planetary_exergy_budget,
        a.final_chemical_disequilibrium_bits,
        a.total_multichannel_bits,
        a.non_genetic_info_share,
        a.channel_shannon_diversity_bits,
        a.eigen_headroom_ratio,
        a.o2_goe_margin,
        a.co2_hothouse_headroom,
        a.final_nutrient_pool,
        a.boundary_safety_index,
        a.final_downside_stability_st,
        a.final_ecosystem_order_pop,
        a.planetary_status,
    );
    s
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::engine::{SimulationMode, SimulationWorld};
    use crate::organisms::OrganismKind;
    use crate::regimes::RegimeId;

    #[test]
    fn thermo_boundary_audit_tracks_exergy_channels_and_planetary_margins() {
        let mut world = SimulationWorld::new(
            OrganismKind::ALL[0],
            RegimeId::ALL[0],
            SimulationMode::GuidedCurriculum,
            6,
            20250813,
        );
        let _epochs = world.run_continuous_grand_trajectory(6);
        let audit = world.compute_thermodynamic_boundary_audit();

        assert!(audit.history_steps >= 48);
        assert!(audit.cumulative_landauer_dissipation > 0.0);
        assert!((-1.0..=1.0).contains(&audit.landauer_efficiency_eta));
        assert!(audit.total_multichannel_bits > 0.0);
        assert!((0.0..=1.0).contains(&audit.non_genetic_info_share));
        assert!((0.0..=2.0001).contains(&audit.channel_shannon_diversity_bits));
        assert!((0.0..=1.0).contains(&audit.boundary_safety_index));
        assert!(audit.o2_goe_margin > 0.0, "Post-GOE Gaia trajectory should have O2 > 0.25");

        let json = format_thermo_boundary_audit_json(&audit);
        assert!(json.contains("\"landauer_efficiency_eta\""));
        assert!(json.contains("\"channel_shannon_diversity_bits\""));
        assert!(json.contains("\"planetary_status\""));

        let csv = format_thermo_boundary_audit_csv(&audit);
        assert_eq!(csv.lines().count(), 2);
    }
}
