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

//! ITME v7.0 Multi-Trophic & Holobiont Spatial Ecology Engine:
//! - 2D Reaction-Diffusion Primary Exergy Grid `E(x, y, t)`
//! - Diffusible Secondary Metabolite / Cross-Feeding Public-Good Field `B(x, y, t)`
//! - Persistent Ecological-Inheritance / Niche-Construction Field `N(x, y, t)`
//! - Trophic-Aware Chemotactic Foraging (`Producer`, `Syntroph`, `Holobiont`, `PredatorParasite`)
//! - Assortative Genotypic Compatibility, Wright's `F_ST` & Within-Species Adami Conservation

use crate::model::TrophicGuild;
use std::fmt::Write as _;

/// Default lattice width & height (`16 x 16 = 256` spatial patches).
pub const DEFAULT_GRID_DIM: usize = 16;

/// Ecological biome zone on the spatial grid, defining divergent selective targets.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
#[repr(u8)]
pub enum BiomeZone {
    /// North-West hotspot (Acidic Hydrothermal Vent / Highland Chert Quarry / Dense Tensor Cluster)
    Alpha = 0,
    /// South-East hotspot (Alkaline Cold Seep / Riverine Woodland / Edge Sensor Mesh)
    Beta = 1,
}

/// 2D reaction-diffusion lattice coupling primary exergy `E(x, y)`, secondary cross-feeding
/// byproducts `B(x, y)`, and constructed niche capital `N(x, y)`.
#[derive(Clone, Debug)]
pub struct SpatialGrid {
    pub width: usize,
    pub height: usize,
    pub exergy: Vec<f64>,
    pub byproduct: Vec<f64>,
    pub niche: Vec<f64>,
    pub source_profile: Vec<f64>,
    pub biomes: Vec<BiomeZone>,
    scratch: Vec<f64>,
}

impl SpatialGrid {
    pub fn new(width: usize, height: usize, base_flux: f64) -> Self {
        let w = width.max(6);
        let h = height.max(6);
        let len = w * h;
        let mut source_profile = vec![0.0; len];
        let mut biomes = vec![BiomeZone::Alpha; len];

        let ax = (w as f64) * 0.26;
        let ay = (h as f64) * 0.28;
        let bx = (w as f64) * 0.74;
        let by = (h as f64) * 0.72;
        let sigma2 = ((w.min(h) as f64) * 0.24).powi(2).max(1.5);

        for y in 0..h {
            for x in 0..w {
                let idx = y * w + x;
                let d_alpha = ((x as f64 - ax).powi(2) + (y as f64 - ay).powi(2)) / sigma2;
                let d_beta = ((x as f64 - bx).powi(2) + (y as f64 - by).powi(2)) / sigma2;

                let g_alpha = (-0.5 * d_alpha).exp();
                let g_beta = (-0.5 * d_beta).exp();
                source_profile[idx] = (0.32 + 1.18 * (g_alpha + g_beta)).clamp(0.25, 1.55);
                biomes[idx] = if x + y < (w + h) / 2 {
                    BiomeZone::Alpha
                } else {
                    BiomeZone::Beta
                };
            }
        }

        let safe_flux = if base_flux.is_finite() { base_flux } else { 0.0 };
        let init_e = if safe_flux.abs() <= 0.03 {
            0.0
        } else {
            safe_flux
        };
        let exergy = source_profile
            .iter()
            .map(|&s| if init_e <= 0.0 { init_e } else { init_e * s })
            .collect();

        Self {
            width: w,
            height: h,
            exergy,
            byproduct: vec![0.0; len],
            niche: vec![0.0; len],
            source_profile,
            biomes,
            scratch: vec![0.0; len],
        }
    }

    #[inline]
    pub fn idx(&self, x: usize, y: usize) -> usize {
        (y % self.height) * self.width + (x % self.width)
    }

    #[inline]
    fn toroidal_stencil(&self, x: usize, y: usize) -> (usize, usize, usize, usize, usize) {
        let w = self.width;
        let h = self.height;
        let c = self.idx(x, y);
        let left = self.idx((x + w - 1) % w, y);
        let right = self.idx((x + 1) % w, y);
        let up = self.idx(x, (y + h - 1) % h);
        let down = self.idx(x, (y + 1) % h);
        (c, left, right, up, down)
    }

    #[inline]
    pub fn local_exergy(&self, x: usize, y: usize) -> f64 {
        self.exergy[self.idx(x, y)]
    }

    #[inline]
    pub fn local_byproduct(&self, x: usize, y: usize) -> f64 {
        self.byproduct[self.idx(x, y)]
    }

    #[inline]
    pub fn local_niche(&self, x: usize, y: usize) -> f64 {
        self.niche[self.idx(x, y)]
    }

    #[inline]
    pub fn biome_at(&self, x: usize, y: usize) -> BiomeZone {
        self.biomes[self.idx(x, y)]
    }

    pub fn apply_trophic_flux(
        &mut self,
        x: usize,
        y: usize,
        consumed_e: f64,
        produced_b: f64,
        consumed_b: f64,
        deposited_n: f64,
    ) {
        let i = self.idx(x, y);
        if self.exergy[i] > 0.0 && consumed_e > 0.0 {
            self.exergy[i] = (self.exergy[i] - consumed_e * 0.22).max(0.04);
        }
        self.byproduct[i] =
            (self.byproduct[i] + produced_b - consumed_b * 0.65).clamp(0.0, 2.2);
        self.niche[i] = (self.niche[i] + deposited_n).clamp(0.0, 2.5);
    }

    pub fn step_reaction_diffusion(
        &mut self,
        bath_exergy_flux: f64,
        exergy_diffusion: f64,
        niche_decay: f64,
        niche_diffusion: f64,
    ) {
        if !bath_exergy_flux.is_finite()
            || !exergy_diffusion.is_finite()
            || !niche_decay.is_finite()
            || !niche_diffusion.is_finite()
        {
            return;
        }
        if bath_exergy_flux.abs() <= 0.03 {
            self.exergy.fill(0.0);
            for b in &mut self.byproduct {
                *b *= 0.90;
            }
            for n in &mut self.niche {
                *n *= 0.95;
            }
            return;
        }

        if bath_exergy_flux < -0.03 {
            self.exergy.fill(bath_exergy_flux);
            for b in &mut self.byproduct {
                *b *= 0.78;
            }
            for n in &mut self.niche {
                *n *= (1.0 - niche_decay * 2.0).clamp(0.5, 0.96);
            }
            return;
        }

        let d_e = exergy_diffusion.clamp(0.0, 0.24);
        let replenish = 0.26;
        let w = self.width;
        let h = self.height;

        for y in 0..h {
            for x in 0..w {
                let (c, left, right, up, down) = self.toroidal_stencil(x, y);

                let lap_e = self.exergy[left] + self.exergy[right] + self.exergy[up]
                    + self.exergy[down]
                    - 4.0 * self.exergy[c];
                let target_e = bath_exergy_flux * self.source_profile[c];
                self.scratch[c] = (self.exergy[c]
                    + replenish * (target_e - self.exergy[c])
                    + d_e * lap_e)
                    .clamp(0.03, 3.0);
            }
        }
        self.exergy.copy_from_slice(&self.scratch);

        let d_b = (d_e * 0.85).clamp(0.015, 0.20);
        let decay_b = 0.085;
        for y in 0..h {
            for x in 0..w {
                let (c, left, right, up, down) = self.toroidal_stencil(x, y);

                let lap_b = self.byproduct[left] + self.byproduct[right] + self.byproduct[up]
                    + self.byproduct[down]
                    - 4.0 * self.byproduct[c];
                self.scratch[c] =
                    (self.byproduct[c] * (1.0 - decay_b) + d_b * lap_b).clamp(0.0, 2.2);
            }
        }
        self.byproduct.copy_from_slice(&self.scratch);

        let d_n = niche_diffusion.clamp(0.0, 0.15);
        let decay = niche_decay.clamp(0.005, 0.35);
        for y in 0..h {
            for x in 0..w {
                let (c, left, right, up, down) = self.toroidal_stencil(x, y);

                let lap_n = self.niche[left] + self.niche[right] + self.niche[up]
                    + self.niche[down]
                    - 4.0 * self.niche[c];
                self.scratch[c] =
                    (self.niche[c] * (1.0 - decay) + d_n * lap_n).clamp(0.0, 2.5);
            }
        }
        self.niche.copy_from_slice(&self.scratch);
    }

    pub fn mean_exergy(&self) -> f64 {
        if self.exergy.is_empty() {
            0.0
        } else {
            self.exergy.iter().sum::<f64>() / (self.exergy.len() as f64)
        }
    }

    pub fn mean_byproduct(&self) -> f64 {
        if self.byproduct.is_empty() {
            0.0
        } else {
            self.byproduct.iter().sum::<f64>() / (self.byproduct.len() as f64)
        }
    }

    pub fn mean_niche(&self) -> f64 {
        if self.niche.is_empty() {
            0.0
        } else {
            self.niche.iter().sum::<f64>() / (self.niche.len() as f64)
        }
    }

    /// Trophic-guild-specific chemotactic/cognitive foraging across the `3 x 3` Moore neighborhood:
    /// - `Producer`: climbs `E(x, y) + 0.65 N(x, y) - 0.28 predator_density`
    /// - `Syntroph`: climbs `1.45 B(x, y) + 0.55 N(x, y) + 0.25 host_density`
    /// - `Holobiont`: climbs `1.15 E(x, y) + 0.85 B(x, y) + 0.80 N(x, y) - 0.22 predator_density`
    /// - `PredatorParasite`: climbs `0.85 host_density + 0.28 E(x, y) - 0.22 predator_density`
    pub fn best_guild_neighbor(
        &self,
        x: usize,
        y: usize,
        guild: TrophicGuild,
        host_counts: &[u16],
        predator_counts: &[u16],
    ) -> (usize, usize) {
        let mut best = (x, y);
        let eval_cell = |cx: usize, cy: usize| -> f64 {
            let i = self.idx(cx, cy);
            let h_c = host_counts.get(i).copied().unwrap_or(0) as f64;
            let p_c = predator_counts.get(i).copied().unwrap_or(0) as f64;
            match guild {
                TrophicGuild::Producer => self.exergy[i] + 0.65 * self.niche[i] - 0.28 * p_c,
                TrophicGuild::Syntroph => {
                    1.45 * self.byproduct[i] + 0.55 * self.niche[i] + 0.25 * h_c - 0.20 * p_c
                }
                TrophicGuild::Holobiont => {
                    1.15 * self.exergy[i]
                        + 0.85 * self.byproduct[i]
                        + 0.80 * self.niche[i]
                        - 0.22 * p_c
                }
                TrophicGuild::PredatorParasite => {
                    0.85 * h_c + 0.28 * self.exergy[i] + 0.25 * self.byproduct[i] - 0.22 * p_c
                }
            }
        };

        let mut best_val = eval_cell(x, y);
        let w = self.width;
        let h = self.height;
        for dy in [h - 1, 0, 1] {
            for dx in [w - 1, 0, 1] {
                let nx = (x + dx) % w;
                let ny = (y + dy) % h;
                let score = eval_cell(nx, ny);
                if score > best_val + 0.015 {
                    best_val = score;
                    best = (nx, ny);
                }
            }
        }
        best
    }
}

pub fn normalized_sequence_divergence(a: &[u16], b: &[u16]) -> f64 {
    let max_l = a.len().max(b.len());
    if max_l == 0 {
        return 0.0;
    }
    let min_l = a.len().min(b.len());
    let mut diffs = max_l - min_l;
    for i in 0..min_l {
        if a[i] != b[i] {
            diffs += 1;
        }
    }
    (diffs as f64) / (max_l as f64)
}

#[derive(Clone, Debug)]
pub struct SpeciationSummary {
    pub species_count: usize,
    pub unit_species: Vec<usize>,
    pub fst_index: f64,
    pub within_species_adami_rho: f64,
}

pub fn analyze_spatial_speciation(
    sequences: &[&[u16]],
    biomes: &[BiomeZone],
    alphabet_size: usize,
    theta_spec: f64,
) -> SpeciationSummary {
    let n = sequences.len();
    if n == 0 {
        return SpeciationSummary {
            species_count: 0,
            unit_species: Vec::new(),
            fst_index: 0.0,
            within_species_adami_rho: 1.0,
        };
    }
    if n == 1 {
        return SpeciationSummary {
            species_count: 1,
            unit_species: vec![0],
            fst_index: 0.0,
            within_species_adami_rho: 1.0,
        };
    }

    let mut labels = vec![usize::MAX; n];
    let mut species_count = 0usize;
    let mut queue = Vec::with_capacity(n);

    for start in 0..n {
        if labels[start] != usize::MAX {
            continue;
        }
        let sp_id = species_count;
        species_count += 1;
        labels[start] = sp_id;
        queue.clear();
        queue.push(start);
        let mut head = 0usize;
        while head < queue.len() {
            let u = queue[head];
            head += 1;
            for v in 0..n {
                if labels[v] == usize::MAX
                    && normalized_sequence_divergence(sequences[u], sequences[v]) <= theta_spec
                {
                    labels[v] = sp_id;
                    queue.push(v);
                }
            }
        }
    }

    let mut alpha_seqs = Vec::new();
    let mut beta_seqs = Vec::new();
    for (idx, &seq) in sequences.iter().enumerate() {
        match biomes.get(idx).copied().unwrap_or(BiomeZone::Alpha) {
            BiomeZone::Alpha => alpha_seqs.push(seq),
            BiomeZone::Beta => beta_seqs.push(seq),
        }
    }

    let h_total = mean_site_entropy(sequences, alphabet_size);
    let fst_index = if !alpha_seqs.is_empty() && !beta_seqs.is_empty() && h_total > 1e-5 {
        let w_a = (alpha_seqs.len() as f64) / (n as f64);
        let w_b = (beta_seqs.len() as f64) / (n as f64);
        let h_sub = w_a * mean_site_entropy(&alpha_seqs, alphabet_size)
            + w_b * mean_site_entropy(&beta_seqs, alphabet_size);
        ((h_total - h_sub) / h_total).clamp(0.0, 1.0)
    } else {
        0.0
    };

    let mut weighted_rho_sum = 0.0;
    let mut weight_total = 0.0;
    for sp in 0..species_count {
        let cluster: Vec<&[u16]> = sequences
            .iter()
            .enumerate()
            .filter_map(|(i, &s)| (labels[i] == sp).then_some(s))
            .collect();
        if cluster.len() >= 2 {
            let h_norm = normalized_ensemble_entropy(&cluster, alphabet_size);
            let rho_sp = (1.0 - h_norm).clamp(0.08, 1.0);
            let w = cluster.len() as f64;
            weighted_rho_sum += w * rho_sp;
            weight_total += w;
        }
    }

    let within_species_adami_rho = if weight_total > 0.0 {
        (weighted_rho_sum / weight_total).clamp(0.08, 1.0)
    } else {
        (1.0 - normalized_ensemble_entropy(sequences, alphabet_size)).clamp(0.08, 1.0)
    };

    SpeciationSummary {
        species_count,
        unit_species: labels,
        fst_index,
        within_species_adami_rho,
    }
}

fn mean_site_entropy(sequences: &[&[u16]], alphabet_size: usize) -> f64 {
    if sequences.len() < 2 || alphabet_size < 2 {
        return 0.0;
    }
    let max_len = sequences.iter().map(|s| s.len()).max().unwrap_or(0);
    if max_len == 0 {
        return 0.0;
    }
    let mut counts = vec![0usize; alphabet_size];
    let mut h_sum = 0.0;
    let mut loci = 0usize;
    for pos in 0..max_len {
        counts.fill(0);
        let mut pres = 0usize;
        for s in sequences {
            if let Some(&sym) = s.get(pos) {
                counts[(sym as usize) % alphabet_size] += 1;
                pres += 1;
            }
        }
        if pres >= 2 {
            loci += 1;
            let nf = pres as f64;
            for &c in &counts {
                if c > 0 {
                    let p = (c as f64) / nf;
                    h_sum -= p * p.log2();
                }
            }
        }
    }
    if loci == 0 {
        0.0
    } else {
        h_sum / (loci as f64)
    }
}

fn normalized_ensemble_entropy(sequences: &[&[u16]], alphabet_size: usize) -> f64 {
    if sequences.len() < 2 || alphabet_size < 2 {
        return 0.0;
    }
    let max_len = sequences.iter().map(|s| s.len()).max().unwrap_or(0);
    if max_len == 0 {
        return 0.0;
    }
    let h_max = (alphabet_size as f64).log2();
    let mut counts = vec![0usize; alphabet_size];
    let mut norm_sum = 0.0;
    let mut loci = 0usize;

    for pos in 0..max_len {
        counts.fill(0);
        let mut pres = 0usize;
        for s in sequences {
            if let Some(&sym) = s.get(pos) {
                counts[(sym as usize) % alphabet_size] += 1;
                pres += 1;
            }
        }
        if pres >= 2 {
            loci += 1;
            let nf = pres as f64;
            let mut h_pos = 0.0;
            for &c in &counts {
                if c > 0 {
                    let p = (c as f64) / nf;
                    h_pos -= p * p.log2();
                }
            }
            let cap = h_max.min(nf.log2());
            if cap > 1e-9 {
                norm_sum += (h_pos / cap).clamp(0.0, 1.0);
            }
        }
    }
    if loci == 0 {
        0.0
    } else {
        norm_sum / (loci as f64)
    }
}

/// Renders an ASCII multi-trophic spatial map showing Composite Holobionts (`@`), Producers (`P`),
/// Syntrophs (`s`), Predators/Parasites (`X`), Byproduct pools (`~`), and Niche halos (`#`).
pub fn render_ascii_spatial_grid(
    grid: &SpatialGrid,
    unit_coords_species_guild: &[(usize, usize, usize, TrophicGuild)],
) -> String {
    let mut occ = vec![None::<(usize, TrophicGuild)>; grid.width * grid.height];
    for &(x, y, sp, guild) in unit_coords_species_guild {
        if x < grid.width && y < grid.height {
            let idx = y * grid.width + x;
            let replace = match (occ[idx], guild) {
                (None, _) => true,
                (Some((_, prev_g)), g) => (g as u8) > (prev_g as u8),
            };
            if replace {
                occ[idx] = Some((sp, guild));
            }
        }
    }

    let mut out = String::new();
    let border = "-".repeat(grid.width * 2);
    let _ = writeln!(
        out,
        "   +{}+  (Legend: @=Holobiont | P=Producer | s=Syntroph | X=Predator | #=Niche | ~=Byproduct)",
        border
    );
    for y in 0..grid.height {
        let _ = write!(out, "   |");
        for x in 0..grid.width {
            let idx = y * grid.width + x;
            if let Some((_sp, guild)) = occ[idx] {
                let ch = match guild {
                    TrophicGuild::Producer => 'P',
                    TrophicGuild::Syntroph => 's',
                    TrophicGuild::PredatorParasite => 'X',
                    TrophicGuild::Holobiont => '@',
                };
                let _ = write!(out, "{ch} ");
            } else if grid.niche[idx] >= 0.35 {
                let _ = write!(out, "# ");
            } else if grid.byproduct[idx] >= 0.25 {
                let _ = write!(out, "~ ");
            } else if grid.exergy[idx] >= 0.85 {
                let _ = write!(out, ": ");
            } else if grid.exergy[idx] >= 0.35 {
                let _ = write!(out, ". ");
            } else {
                let _ = write!(out, "  ");
            }
        }
        let _ = writeln!(out, "|");
    }
    let _ = writeln!(out, "   +{}+", border);
    out
}

/// Spatial lattice biodiversity, Whittaker beta turnover, toroidal Rook Moran's `I`
/// autocorrelation, and biome divergence audit for a `SpatialGrid` snapshot.
#[derive(Clone, Debug)]
pub struct SpatialEcologyAudit {
    pub width: usize,
    pub height: usize,
    pub total_patches: usize,
    pub occupied_patches: usize,
    pub occupancy_fraction: f64,
    pub total_individuals: usize,
    /// Landscape species richness (`gamma` diversity).
    pub gamma_richness: usize,
    /// Mean local species richness across occupied patches (`alpha_bar` diversity).
    pub mean_alpha_richness: f64,
    /// Multiplicative Whittaker beta turnover (`gamma / alpha_bar`, `>= 1.0`).
    pub whittaker_beta_turnover: f64,
    /// Normalized Shannon entropy (`[0.0, 1.0]`) of spatial patch occupancy counts.
    pub spatial_occupancy_evenness: f64,
    /// Toroidal 4-neighbor Rook Moran's `I` autocorrelation for primary exergy `E(x, y)`.
    pub morans_i_exergy: f64,
    /// Toroidal 4-neighbor Rook Moran's `I` autocorrelation for secondary byproduct `B(x, y)`.
    pub morans_i_byproduct: f64,
    /// Toroidal 4-neighbor Rook Moran's `I` autocorrelation for niche capital `N(x, y)`.
    pub morans_i_niche: f64,
    /// Toroidal 4-neighbor Rook Moran's `I` autocorrelation for population density `rho(x, y)`.
    pub morans_i_density: f64,
    /// Fraction of extant individuals residing in the top 10% highest-exergy patches.
    pub top10_exergy_hotspot_share: f64,
    pub alpha_biome_individuals: usize,
    pub beta_biome_individuals: usize,
    pub alpha_biome_mean_exergy: f64,
    pub beta_biome_mean_exergy: f64,
    pub alpha_biome_mean_niche: f64,
    pub beta_biome_mean_niche: f64,
    pub producers_count: usize,
    pub syntrophs_count: usize,
    pub predators_count: usize,
    pub holobionts_count: usize,
}

/// Computes exact 4-neighbor toroidal Rook Moran's `I` spatial autocorrelation (`[-1.0, +1.0]`)
/// on a `width x height` scalar field. Returns `0.0` for constant or empty fields.
pub fn toroidal_rook_morans_i(field: &[f64], width: usize, height: usize) -> f64 {
    let n = width * height;
    if n < 4 || field.len() < n {
        return 0.0;
    }
    let nf = n as f64;
    let mean = field.iter().take(n).sum::<f64>() / nf;
    let mut denom = 0.0;
    for &v in field.iter().take(n) {
        let d = v - mean;
        denom += d * d;
    }
    if denom <= 1.0e-12 {
        return 0.0;
    }
    let mut num = 0.0;
    for y in 0..height {
        let ym = (y + height - 1) % height;
        let yp = (y + 1) % height;
        for x in 0..width {
            let xm = (x + width - 1) % width;
            let xp = (x + 1) % width;
            let di = field[y * width + x] - mean;
            let nbr_sum = (field[y * width + xm] - mean)
                + (field[y * width + xp] - mean)
                + (field[ym * width + x] - mean)
                + (field[yp * width + x] - mean);
            num += di * nbr_sum;
        }
    }
    // Total Rook weight W = 4 * N
    let w_total = 4.0 * nf;
    ((nf / w_total) * (num / denom)).clamp(-1.0, 1.0)
}

/// Computes a full spatial biodiversity, Moran's `I`, hotspot, and biome-divergence audit.
pub fn compute_spatial_ecology_audit(
    grid: &SpatialGrid,
    unit_coords_species_guild: &[(usize, usize, usize, TrophicGuild)],
) -> SpatialEcologyAudit {
    let n = grid.width * grid.height;
    let mut patch_counts = vec![0usize; n];
    let mut patch_species: Vec<Vec<usize>> = vec![Vec::new(); n];
    let mut all_species: Vec<usize> = Vec::new();

    let mut alpha_ind = 0usize;
    let mut beta_ind = 0usize;
    let mut producers = 0usize;
    let mut syntrophs = 0usize;
    let mut predators = 0usize;
    let mut holobionts = 0usize;

    for &(x, y, sp, guild) in unit_coords_species_guild {
        if x < grid.width && y < grid.height {
            let idx = y * grid.width + x;
            patch_counts[idx] += 1;
            if !patch_species[idx].contains(&sp) {
                patch_species[idx].push(sp);
            }
            if !all_species.contains(&sp) {
                all_species.push(sp);
            }
            match grid.biomes[idx] {
                BiomeZone::Alpha => alpha_ind += 1,
                BiomeZone::Beta => beta_ind += 1,
            }
            match guild {
                TrophicGuild::Producer => producers += 1,
                TrophicGuild::Syntroph => syntrophs += 1,
                TrophicGuild::PredatorParasite => predators += 1,
                TrophicGuild::Holobiont => holobionts += 1,
            }
        }
    }

    let total_individuals = unit_coords_species_guild.len();
    let occupied_patches = patch_counts.iter().filter(|&&c| c > 0).count();
    let occupancy_fraction = if n > 0 {
        (occupied_patches as f64) / (n as f64)
    } else {
        0.0
    };
    let gamma_richness = all_species.len();
    let mean_alpha_richness = if occupied_patches > 0 {
        patch_species
            .iter()
            .filter(|v| !v.is_empty())
            .map(|v| v.len() as f64)
            .sum::<f64>()
            / (occupied_patches as f64)
    } else {
        0.0
    };
    let whittaker_beta_turnover = if mean_alpha_richness > 1.0e-9 {
        ((gamma_richness as f64) / mean_alpha_richness).max(1.0)
    } else if gamma_richness > 0 {
        1.0
    } else {
        0.0
    };

    // Spatial occupancy evenness H / ln(occupied_patches)
    let spatial_occupancy_evenness = if occupied_patches > 1 && total_individuals > 0 {
        let tot = total_individuals as f64;
        let mut h = 0.0;
        for &c in &patch_counts {
            if c > 0 {
                let p = (c as f64) / tot;
                h -= p * p.ln();
            }
        }
        (h / (occupied_patches as f64).ln()).clamp(0.0, 1.0)
    } else if occupied_patches == 1 {
        1.0
    } else {
        0.0
    };

    let density_field: Vec<f64> = patch_counts.iter().map(|&c| c as f64).collect();
    let morans_i_exergy = toroidal_rook_morans_i(&grid.exergy, grid.width, grid.height);
    let morans_i_byproduct = toroidal_rook_morans_i(&grid.byproduct, grid.width, grid.height);
    let morans_i_niche = toroidal_rook_morans_i(&grid.niche, grid.width, grid.height);
    let morans_i_density = toroidal_rook_morans_i(&density_field, grid.width, grid.height);

    // Top 10% exergy hotspot share of total individuals
    let mut idx_by_exergy: Vec<usize> = (0..n).collect();
    idx_by_exergy.sort_by(|&a, &b| {
        grid.exergy[b]
            .partial_cmp(&grid.exergy[a])
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    let top_k = ((n as f64) * 0.10).ceil() as usize;
    let hotspot_ind: usize = idx_by_exergy
        .iter()
        .take(top_k.max(1).min(n))
        .map(|&idx| patch_counts[idx])
        .sum();
    let top10_exergy_hotspot_share = if total_individuals > 0 {
        (hotspot_ind as f64) / (total_individuals as f64)
    } else {
        0.0
    };

    let mut a_cells = 0usize;
    let mut b_cells = 0usize;
    let mut a_ex = 0.0;
    let mut b_ex = 0.0;
    let mut a_ni = 0.0;
    let mut b_ni = 0.0;
    for i in 0..n {
        match grid.biomes[i] {
            BiomeZone::Alpha => {
                a_cells += 1;
                a_ex += grid.exergy[i];
                a_ni += grid.niche[i];
            }
            BiomeZone::Beta => {
                b_cells += 1;
                b_ex += grid.exergy[i];
                b_ni += grid.niche[i];
            }
        }
    }

    SpatialEcologyAudit {
        width: grid.width,
        height: grid.height,
        total_patches: n,
        occupied_patches,
        occupancy_fraction,
        total_individuals,
        gamma_richness,
        mean_alpha_richness,
        whittaker_beta_turnover,
        spatial_occupancy_evenness,
        morans_i_exergy,
        morans_i_byproduct,
        morans_i_niche,
        morans_i_density,
        top10_exergy_hotspot_share,
        alpha_biome_individuals: alpha_ind,
        beta_biome_individuals: beta_ind,
        alpha_biome_mean_exergy: if a_cells > 0 { a_ex / (a_cells as f64) } else { 0.0 },
        beta_biome_mean_exergy: if b_cells > 0 { b_ex / (b_cells as f64) } else { 0.0 },
        alpha_biome_mean_niche: if a_cells > 0 { a_ni / (a_cells as f64) } else { 0.0 },
        beta_biome_mean_niche: if b_cells > 0 { b_ni / (b_cells as f64) } else { 0.0 },
        producers_count: producers,
        syntrophs_count: syntrophs,
        predators_count: predators,
        holobionts_count: holobionts,
    }
}

/// Formats a [`SpatialEcologyAudit`] as deterministic RFC 8259 JSON.
pub fn format_spatial_ecology_audit_json(audit: &SpatialEcologyAudit) -> String {
    let mut out = String::with_capacity(1024);
    let _ = writeln!(out, "{{");
    let _ = writeln!(out, "  \"width\": {},", audit.width);
    let _ = writeln!(out, "  \"height\": {},", audit.height);
    let _ = writeln!(out, "  \"total_patches\": {},", audit.total_patches);
    let _ = writeln!(out, "  \"occupied_patches\": {},", audit.occupied_patches);
    let _ = writeln!(out, "  \"occupancy_fraction\": {:.6},", audit.occupancy_fraction);
    let _ = writeln!(out, "  \"total_individuals\": {},", audit.total_individuals);
    let _ = writeln!(out, "  \"gamma_richness\": {},", audit.gamma_richness);
    let _ = writeln!(out, "  \"mean_alpha_richness\": {:.6},", audit.mean_alpha_richness);
    let _ = writeln!(out, "  \"whittaker_beta_turnover\": {:.6},", audit.whittaker_beta_turnover);
    let _ = writeln!(
        out,
        "  \"spatial_occupancy_evenness\": {:.6},",
        audit.spatial_occupancy_evenness
    );
    let _ = writeln!(out, "  \"morans_i_exergy\": {:.6},", audit.morans_i_exergy);
    let _ = writeln!(out, "  \"morans_i_byproduct\": {:.6},", audit.morans_i_byproduct);
    let _ = writeln!(out, "  \"morans_i_niche\": {:.6},", audit.morans_i_niche);
    let _ = writeln!(out, "  \"morans_i_density\": {:.6},", audit.morans_i_density);
    let _ = writeln!(
        out,
        "  \"top10_exergy_hotspot_share\": {:.6},",
        audit.top10_exergy_hotspot_share
    );
    let _ = writeln!(out, "  \"alpha_biome_individuals\": {},", audit.alpha_biome_individuals);
    let _ = writeln!(out, "  \"beta_biome_individuals\": {},", audit.beta_biome_individuals);
    let _ = writeln!(out, "  \"alpha_biome_mean_exergy\": {:.6},", audit.alpha_biome_mean_exergy);
    let _ = writeln!(out, "  \"beta_biome_mean_exergy\": {:.6},", audit.beta_biome_mean_exergy);
    let _ = writeln!(out, "  \"alpha_biome_mean_niche\": {:.6},", audit.alpha_biome_mean_niche);
    let _ = writeln!(out, "  \"beta_biome_mean_niche\": {:.6},", audit.beta_biome_mean_niche);
    let _ = writeln!(out, "  \"producers_count\": {},", audit.producers_count);
    let _ = writeln!(out, "  \"syntrophs_count\": {},", audit.syntrophs_count);
    let _ = writeln!(out, "  \"predators_count\": {},", audit.predators_count);
    let _ = writeln!(out, "  \"holobionts_count\": {}", audit.holobionts_count);
    out.push_str("}\n");
    out
}

/// Formats a [`SpatialEcologyAudit`] as a tidy single-row RFC 4180 CSV ledger.
pub fn format_spatial_ecology_audit_csv(audit: &SpatialEcologyAudit) -> String {
    let mut out = String::from(
        "width,height,total_patches,occupied_patches,occupancy_fraction,total_individuals,gamma_richness,mean_alpha_richness,whittaker_beta_turnover,spatial_occupancy_evenness,morans_i_exergy,morans_i_byproduct,morans_i_niche,morans_i_density,top10_exergy_hotspot_share,alpha_biome_individuals,beta_biome_individuals,alpha_biome_mean_exergy,beta_biome_mean_exergy,alpha_biome_mean_niche,beta_biome_mean_niche,producers_count,syntrophs_count,predators_count,holobionts_count\n",
    );
    let _ = writeln!(
        out,
        "{},{},{},{},{:.6},{},{},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{},{},{:.6},{:.6},{:.6},{:.6},{},{},{},{}",
        audit.width,
        audit.height,
        audit.total_patches,
        audit.occupied_patches,
        audit.occupancy_fraction,
        audit.total_individuals,
        audit.gamma_richness,
        audit.mean_alpha_richness,
        audit.whittaker_beta_turnover,
        audit.spatial_occupancy_evenness,
        audit.morans_i_exergy,
        audit.morans_i_byproduct,
        audit.morans_i_niche,
        audit.morans_i_density,
        audit.top10_exergy_hotspot_share,
        audit.alpha_biome_individuals,
        audit.beta_biome_individuals,
        audit.alpha_biome_mean_exergy,
        audit.beta_biome_mean_exergy,
        audit.alpha_biome_mean_niche,
        audit.beta_biome_mean_niche,
        audit.producers_count,
        audit.syntrophs_count,
        audit.predators_count,
        audit.holobionts_count,
    );
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn toroidal_morans_i_distinguishes_clustered_uniform_and_checkerboard() {
        let uniform = vec![1.5; 64];
        assert_eq!(toroidal_rook_morans_i(&uniform, 8, 8), 0.0);

        let mut checker = vec![0.0; 64];
        for y in 0..8 {
            for x in 0..8 {
                checker[y * 8 + x] = if (x + y) % 2 == 0 { 1.0 } else { -1.0 };
            }
        }
        let i_chk = toroidal_rook_morans_i(&checker, 8, 8);
        assert!(i_chk < -0.95, "checkerboard should have Moran's I ~ -1, got {i_chk}");

        let grid = SpatialGrid::new(16, 16, 1.0);
        let i_ex = toroidal_rook_morans_i(&grid.exergy, grid.width, grid.height);
        assert!(i_ex > 0.70, "smooth bimodal exergy profile should be positively autocorrelated: {i_ex}");
    }

    #[test]
    fn spatial_ecology_audit_whittaker_beta_and_biome_conservation() {
        let grid = SpatialGrid::new(16, 16, 1.1);
        let units = vec![
            (2, 2, 1, TrophicGuild::Producer),
            (2, 2, 2, TrophicGuild::Syntroph),
            (12, 12, 3, TrophicGuild::Holobiont),
            (13, 13, 4, TrophicGuild::PredatorParasite),
        ];
        let audit = compute_spatial_ecology_audit(&grid, &units);
        assert_eq!(audit.total_individuals, 4);
        assert_eq!(audit.alpha_biome_individuals + audit.beta_biome_individuals, 4);
        assert_eq!(audit.gamma_richness, 4);
        assert_eq!(audit.occupied_patches, 3);
        assert!(audit.whittaker_beta_turnover >= 1.0);
        let json = format_spatial_ecology_audit_json(&audit);
        assert!(json.contains("\"whittaker_beta_turnover\""));
        assert!(json.contains("\"morans_i_exergy\""));
        let csv = format_spatial_ecology_audit_csv(&audit);
        assert_eq!(csv.lines().count(), 2);
    }
}
