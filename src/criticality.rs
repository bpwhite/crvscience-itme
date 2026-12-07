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

//! Early-Warning Signals (Scheffer et al., 2009; Dakos et al., 2012) for Critical Slowing Down,
//! Pettitt (1979) non-parametric regime-shift changepoint detection, and lag-1 geochemical vs.
//! biospheric cross-correlation coupling diagnostics.

use crate::model::ItmeMetrics;
use std::fmt::Write as _;

/// Critical slowing down & Pettitt regime-shift diagnostics for a single telemetry observable.
#[derive(Debug, Clone)]
pub struct SeriesEwsMetrics {
    pub observable: String,
    pub sample_count: usize,
    pub global_mean: f64,
    pub global_std_dev: f64,
    pub coefficient_of_variation: f64,
    /// Global lag-1 autocorrelation `AR(1)` in `[-1.0, 1.0]`.
    pub lag1_autocorr: f64,
    /// Standardized third central moment (skewness).
    pub skewness: f64,
    /// Rolling window size used for early-warning trend estimation.
    pub rolling_window: usize,
    /// Kendall's tau rank correlation of rolling `AR(1)` over time (`[-1.0, 1.0]`).
    pub kendall_tau_ar1: f64,
    /// Kendall's tau rank correlation of rolling variance over time (`[-1.0, 1.0]`).
    pub kendall_tau_variance: f64,
    pub final_window_ar1: f64,
    pub final_window_variance: f64,
    /// Detected Pettitt changepoint step (`ItmeMetrics.step`).
    pub changepoint_step: usize,
    /// Maximum Pettitt `|U_t|` rank statistic.
    pub pettitt_u_stat: f64,
    /// Approximate two-sided Pettitt p-value `2 * exp(-6 * K^2 / (n^3 + n^2))`.
    pub pettitt_p_value: f64,
    pub pre_shift_mean: f64,
    pub post_shift_mean: f64,
}

/// Complete Trajectory Early-Warning Signals, Changepoint & Biotic-Geochemical Coupling Audit.
#[derive(Debug, Clone)]
pub struct CriticalityEwsAudit {
    pub regime_code: String,
    pub history_steps: usize,
    pub final_step: usize,
    pub series: Vec<SeriesEwsMetrics>,
    /// Lag-1 correlation `Corr(O2[t], O_pop[t+1])` (planetary forcing -> biosphere).
    pub o2_leads_order_r1: f64,
    /// Lag-1 correlation `Corr(O_pop[t], O2[t+1])` (biosphere -> planetary oxygenation).
    pub order_leads_o2_r1: f64,
    /// Lag-1 correlation `Corr(CO2[t], O_pop[t+1])`.
    pub co2_leads_order_r1: f64,
    /// Lag-1 correlation `Corr(O_pop[t], CO2[t+1])`.
    pub order_leads_co2_r1: f64,
    pub dominant_coupling_direction: String,
    /// Composite critical-slowing-down warning index in `[0.0, 1.0]`.
    pub composite_ews_score: f64,
    pub criticality_regime: String,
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

fn mean_and_variance(vals: &[f64]) -> (f64, f64) {
    if vals.is_empty() {
        return (0.0, 0.0);
    }
    let n = vals.len() as f64;
    let mean = vals.iter().sum::<f64>() / n;
    let var = vals.iter().map(|&v| (v - mean).powi(2)).sum::<f64>() / n;
    (mean, var)
}

/// Computes lag-1 Pearson autocorrelation `AR(1)` of `vals` in `[-1.0, 1.0]`.
pub fn lag1_autocorrelation(vals: &[f64]) -> f64 {
    if vals.len() < 3 {
        return 0.0;
    }
    let n = vals.len() - 1;
    let x = &vals[..n];
    let y = &vals[1..];
    pearson_corr(x, y)
}

fn pearson_corr(x: &[f64], y: &[f64]) -> f64 {
    let n = x.len().min(y.len());
    if n < 2 {
        return 0.0;
    }
    let nf = n as f64;
    let mx = x.iter().take(n).sum::<f64>() / nf;
    let my = y.iter().take(n).sum::<f64>() / nf;
    let mut cov = 0.0;
    let mut vx = 0.0;
    let mut vy = 0.0;
    for i in 0..n {
        let dx = x[i] - mx;
        let dy = y[i] - my;
        cov += dx * dy;
        vx += dx * dx;
        vy += dy * dy;
    }
    let denom = (vx * vy).sqrt();
    if denom <= 1e-15 {
        0.0
    } else {
        (cov / denom).clamp(-1.0, 1.0)
    }
}

/// Computes Kendall's tau-b rank correlation of `vals` against time index `0..vals.len()`.
pub fn kendall_tau_trend(vals: &[f64]) -> f64 {
    let n = vals.len();
    if n < 2 {
        return 0.0;
    }
    let mut concordant = 0i64;
    let mut discordant = 0i64;
    for i in 0..n {
        for j in (i + 1)..n {
            let diff = vals[j] - vals[i];
            if diff > 1e-12 {
                concordant += 1;
            } else if diff < -1e-12 {
                discordant += 1;
            }
        }
    }
    let total_pairs = (n * (n - 1) / 2) as f64;
    if total_pairs <= 0.0 {
        0.0
    } else {
        ((concordant - discordant) as f64 / total_pairs).clamp(-1.0, 1.0)
    }
}

/// Detects the dominant Pettitt (1979) non-parametric changepoint in `vals`.
/// Returns `(split_idx, max_abs_u, approx_p_value, pre_mean, post_mean)`.
pub fn pettitt_changepoint(vals: &[f64]) -> (usize, f64, f64, f64, f64) {
    let n = vals.len();
    if n < 4 {
        let (m, _) = mean_and_variance(vals);
        return (0, 0.0, 1.0, m, m);
    }
    let mut best_t = 0usize;
    let mut best_k = 0.0f64;
    // U_t = sum_{i=0..=t} sum_{j=t+1..n} sgn(vals[i] - vals[j])
    for t in 0..(n - 1) {
        let mut u = 0i64;
        for &vi in vals.iter().take(t + 1) {
            for &vj in vals.iter().skip(t + 1) {
                if vi > vj + 1e-12 {
                    u += 1;
                } else if vj > vi + 1e-12 {
                    u -= 1;
                }
            }
        }
        let abs_u = (u.abs()) as f64;
        if abs_u > best_k {
            best_k = abs_u;
            best_t = t;
        }
    }
    let nf = n as f64;
    let denom = nf.powi(3) + nf.powi(2);
    let p_val = (2.0 * (-6.0 * best_k * best_k / denom.max(1.0)).exp()).clamp(0.0, 1.0);
    let (pre_m, _) = mean_and_variance(&vals[..=best_t]);
    let (post_m, _) = mean_and_variance(&vals[(best_t + 1)..]);
    (best_t, best_k, p_val, pre_m, post_m)
}

fn analyze_series(name: &str, vals: &[f64], steps: &[usize]) -> SeriesEwsMetrics {
    let n = vals.len();
    if n == 0 {
        return SeriesEwsMetrics {
            observable: name.to_string(),
            sample_count: 0,
            global_mean: 0.0,
            global_std_dev: 0.0,
            coefficient_of_variation: 0.0,
            lag1_autocorr: 0.0,
            skewness: 0.0,
            rolling_window: 0,
            kendall_tau_ar1: 0.0,
            kendall_tau_variance: 0.0,
            final_window_ar1: 0.0,
            final_window_variance: 0.0,
            changepoint_step: 0,
            pettitt_u_stat: 0.0,
            pettitt_p_value: 1.0,
            pre_shift_mean: 0.0,
            post_shift_mean: 0.0,
        };
    }

    let (mean, var) = mean_and_variance(vals);
    let std_dev = var.sqrt();
    let cv = if mean.abs() > 1e-12 {
        std_dev / mean.abs()
    } else {
        0.0
    };
    let ar1 = lag1_autocorrelation(vals);
    let skewness = if std_dev > 1e-12 {
        let m3 = vals
            .iter()
            .map(|&v| ((v - mean) / std_dev).powi(3))
            .sum::<f64>()
            / (n as f64);
        m3
    } else {
        0.0
    };

    let win = if n >= 8 {
        (n / 3).clamp(4, 16)
    } else {
        n.min(4)
    };

    let mut roll_ar1 = Vec::new();
    let mut roll_var = Vec::new();
    if win >= 4 && n >= win {
        for start in 0..=(n - win) {
            let slice = &vals[start..(start + win)];
            roll_ar1.push(lag1_autocorrelation(slice));
            roll_var.push(mean_and_variance(slice).1);
        }
    }
    let kendall_tau_ar1 = kendall_tau_trend(&roll_ar1);
    let kendall_tau_variance = kendall_tau_trend(&roll_var);
    let final_window_ar1 = roll_ar1.last().copied().unwrap_or(ar1);
    let final_window_variance = roll_var.last().copied().unwrap_or(var);

    let (cp_idx, u_stat, p_val, pre_m, post_m) = pettitt_changepoint(vals);
    let changepoint_step = steps.get(cp_idx).copied().unwrap_or(cp_idx);

    SeriesEwsMetrics {
        observable: name.to_string(),
        sample_count: n,
        global_mean: mean,
        global_std_dev: std_dev,
        coefficient_of_variation: cv,
        lag1_autocorr: ar1,
        skewness,
        rolling_window: win,
        kendall_tau_ar1,
        kendall_tau_variance,
        final_window_ar1,
        final_window_variance,
        changepoint_step,
        pettitt_u_stat: u_stat,
        pettitt_p_value: p_val,
        pre_shift_mean: pre_m,
        post_shift_mean: post_m,
    }
}

/// Computes a [`CriticalityEwsAudit`] from a trajectory's `ItmeMetrics` history.
pub fn compute_criticality_ews_audit(
    history: &[ItmeMetrics],
    regime_code: &str,
) -> CriticalityEwsAudit {
    let n = history.len();
    let final_step = history.last().map(|m| m.step).unwrap_or(0);
    if n < 4 {
        return CriticalityEwsAudit {
            regime_code: regime_code.to_string(),
            history_steps: n,
            final_step,
            series: Vec::new(),
            o2_leads_order_r1: 0.0,
            order_leads_o2_r1: 0.0,
            co2_leads_order_r1: 0.0,
            order_leads_co2_r1: 0.0,
            dominant_coupling_direction: "Insufficient History".to_string(),
            composite_ews_score: 0.0,
            criticality_regime: "Insufficient History".to_string(),
        };
    }

    let steps: Vec<usize> = history.iter().map(|m| m.step).collect();
    let o_pop: Vec<f64> = history.iter().map(|m| m.ecosystem_order_pop).collect();
    let order_o: Vec<f64> = history.iter().map(|m| m.order_o).collect();
    let o2: Vec<f64> = history.iter().map(|m| m.planetary_o2_level).collect();
    let co2: Vec<f64> = history.iter().map(|m| m.planetary_co2_ppm).collect();
    let hmi: Vec<f64> = history.iter().map(|m| m.heritable_mutual_info_bits).collect();

    let series = vec![
        analyze_series("ecosystem_order_pop", &o_pop, &steps),
        analyze_series("order_o", &order_o, &steps),
        analyze_series("planetary_o2_level", &o2, &steps),
        analyze_series("planetary_co2_ppm", &co2, &steps),
        analyze_series("heritable_mutual_info_bits", &hmi, &steps),
    ];

    let o2_leads_order_r1 = pearson_corr(&o2[..(n - 1)], &o_pop[1..]);
    let order_leads_o2_r1 = pearson_corr(&o_pop[..(n - 1)], &o2[1..]);
    let co2_leads_order_r1 = pearson_corr(&co2[..(n - 1)], &o_pop[1..]);
    let order_leads_co2_r1 = pearson_corr(&o_pop[..(n - 1)], &co2[1..]);

    let dominant_coupling_direction = if (order_leads_o2_r1.abs() - o2_leads_order_r1.abs()) > 0.05 {
        "Biotic Engineering (O_pop -> O2)"
    } else if (o2_leads_order_r1.abs() - order_leads_o2_r1.abs()) > 0.05 {
        "Planetary Forcing (O2 -> O_pop)"
    } else {
        "Coupled Co-Regulation"
    }
    .to_string();

    // Composite EWS score combining positive Kendall tau(AR1), tau(Var), and significant Pettitt shift
    let primary = &series[0];
    let ar1_component = ((primary.kendall_tau_ar1 + 1.0) * 0.5).clamp(0.0, 1.0);
    let var_component = ((primary.kendall_tau_variance + 1.0) * 0.5).clamp(0.0, 1.0);
    let shift_component = (1.0 - primary.pettitt_p_value).clamp(0.0, 1.0);
    let composite_ews_score =
        (0.40 * ar1_component + 0.35 * var_component + 0.25 * shift_component).clamp(0.0, 1.0);

    let criticality_regime = if primary.pettitt_p_value < 0.05 && composite_ews_score >= 0.60 {
        "Active Regime Shift"
    } else if composite_ews_score >= 0.65 {
        "Approaching Critical Transition"
    } else {
        "Metastable Equilibrium"
    }
    .to_string();

    CriticalityEwsAudit {
        regime_code: regime_code.to_string(),
        history_steps: n,
        final_step,
        series,
        o2_leads_order_r1,
        order_leads_o2_r1,
        co2_leads_order_r1,
        order_leads_co2_r1,
        dominant_coupling_direction,
        composite_ews_score,
        criticality_regime,
    }
}

/// Formats a [`CriticalityEwsAudit`] as deterministic JSON.
pub fn format_criticality_audit_json(audit: &CriticalityEwsAudit) -> String {
    let mut out = String::with_capacity(2048);
    out.push_str("{\n");
    let _ = writeln!(
        out,
        "  \"regime_code\": \"{}\",",
        json_escape(&audit.regime_code)
    );
    let _ = writeln!(out, "  \"history_steps\": {},", audit.history_steps);
    let _ = writeln!(out, "  \"final_step\": {},", audit.final_step);
    let _ = writeln!(
        out,
        "  \"o2_leads_order_r1\": {:.6},",
        audit.o2_leads_order_r1
    );
    let _ = writeln!(
        out,
        "  \"order_leads_o2_r1\": {:.6},",
        audit.order_leads_o2_r1
    );
    let _ = writeln!(
        out,
        "  \"co2_leads_order_r1\": {:.6},",
        audit.co2_leads_order_r1
    );
    let _ = writeln!(
        out,
        "  \"order_leads_co2_r1\": {:.6},",
        audit.order_leads_co2_r1
    );
    let _ = writeln!(
        out,
        "  \"dominant_coupling_direction\": \"{}\",",
        json_escape(&audit.dominant_coupling_direction)
    );
    let _ = writeln!(
        out,
        "  \"composite_ews_score\": {:.6},",
        audit.composite_ews_score
    );
    let _ = writeln!(
        out,
        "  \"criticality_regime\": \"{}\",",
        json_escape(&audit.criticality_regime)
    );
    out.push_str("  \"series\": [\n");
    for (idx, s) in audit.series.iter().enumerate() {
        let comma = if idx + 1 < audit.series.len() { "," } else { "" };
        let _ = writeln!(
            out,
            "    {{\"observable\": \"{}\", \"sample_count\": {}, \"global_mean\": {:.6}, \"global_std_dev\": {:.6}, \"cv\": {:.6}, \"lag1_autocorr\": {:.6}, \"skewness\": {:.6}, \"rolling_window\": {}, \"kendall_tau_ar1\": {:.6}, \"kendall_tau_variance\": {:.6}, \"final_window_ar1\": {:.6}, \"final_window_variance\": {:.6}, \"changepoint_step\": {}, \"pettitt_u_stat\": {:.2}, \"pettitt_p_value\": {:.6}, \"pre_shift_mean\": {:.6}, \"post_shift_mean\": {:.6}}}{}",
            json_escape(&s.observable),
            s.sample_count,
            s.global_mean,
            s.global_std_dev,
            s.coefficient_of_variation,
            s.lag1_autocorr,
            s.skewness,
            s.rolling_window,
            s.kendall_tau_ar1,
            s.kendall_tau_variance,
            s.final_window_ar1,
            s.final_window_variance,
            s.changepoint_step,
            s.pettitt_u_stat,
            s.pettitt_p_value,
            s.pre_shift_mean,
            s.post_shift_mean,
            comma
        );
    }
    out.push_str("  ]\n");
    out.push_str("}\n");
    out
}

/// Formats a [`CriticalityEwsAudit`] as a CSV table (one row per observable).
pub fn format_criticality_audit_csv(audit: &CriticalityEwsAudit) -> String {
    let mut out = String::from(
        "observable,sample_count,global_mean,global_std_dev,cv,lag1_autocorr,skewness,rolling_window,kendall_tau_ar1,kendall_tau_variance,changepoint_step,pettitt_u_stat,pettitt_p_value,pre_shift_mean,post_shift_mean\n",
    );
    for s in &audit.series {
        let _ = writeln!(
            out,
            "{},{},{:.6},{:.6},{:.6},{:.6},{:.6},{},{:.6},{:.6},{},{:.2},{:.6},{:.6},{:.6}",
            s.observable,
            s.sample_count,
            s.global_mean,
            s.global_std_dev,
            s.coefficient_of_variation,
            s.lag1_autocorr,
            s.skewness,
            s.rolling_window,
            s.kendall_tau_ar1,
            s.kendall_tau_variance,
            s.changepoint_step,
            s.pettitt_u_stat,
            s.pettitt_p_value,
            s.pre_shift_mean,
            s.post_shift_mean
        );
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::engine::SimulationWorld;

    #[test]
    fn pettitt_and_kendall_detect_regime_shift_and_monotone_trend() {
        let mut step_series = vec![1.0; 15];
        step_series.extend(vec![10.0; 15]);
        let (cp_idx, u_stat, p_val, pre_m, post_m) = pettitt_changepoint(&step_series);
        assert_eq!(cp_idx, 14);
        assert!(u_stat >= 200.0);
        assert!(p_val < 0.001);
        assert!((pre_m - 1.0).abs() < 1e-9);
        assert!((post_m - 10.0).abs() < 1e-9);

        let inc: Vec<f64> = (0..12).map(|i| i as f64).collect();
        assert!((kendall_tau_trend(&inc) - 1.0).abs() < 1e-9);
    }

    #[test]
    fn grand_trajectory_produces_valid_criticality_ews_audit() {
        use crate::engine::SimulationMode;
        use crate::organisms::OrganismKind;
        use crate::regimes::RegimeId;

        let mut world = SimulationWorld::new(
            OrganismKind::ALL[0],
            RegimeId::ALL[0],
            SimulationMode::GuidedCurriculum,
            6,
            20250813,
        );
        let _epochs = world.run_continuous_grand_trajectory(6);
        let audit = world.compute_criticality_ews_audit();
        assert_eq!(audit.series.len(), 5);
        assert!(audit.history_steps >= 40);
        assert!((0.0..=1.0).contains(&audit.composite_ews_score));
        assert!(audit.series[0].pettitt_p_value < 0.05);
        let json = SimulationWorld::export_criticality_ews_audit_json(&audit);
        let csv = SimulationWorld::export_criticality_ews_audit_csv(&audit);
        assert!(json.contains("\"composite_ews_score\""));
        assert!(json.contains("\"ecosystem_order_pop\""));
        assert!(csv.starts_with("observable,sample_count,global_mean"));
    }
}
