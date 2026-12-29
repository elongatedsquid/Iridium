//! Radiation physics and spectroscopy helpers: mean emitted energies / decay heat,
//! air kerma rate constant ($\Gamma_\delta$), inventory emission aggregation, and
//! Gaussian-broadened detector spectrum synthesis.
//!
//! # Theoretical Basis
//! - **Decay heat / mean emitted energy**: $\bar{E} = \sum_i E_i (I_i / 100)$ in keV/decay;
//!   converted to W/Bq using exact SI/CODATA 2022 $1\text{ keV} = 1.602\,176\,634 \times 10^{-16}\text{ J}$.
//! - **Air kerma rate constant $\Gamma_\delta$** (ICRU Report 85a; Smith & Stabin,
//!   *Health Phys.* 102(3), 271–291 (2012)):
//!   $$\Gamma_\delta = \frac{10^{12} \cdot 3600 \cdot e_{\text{keV}} \cdot 0.1}{4\pi}
//!   \sum_{E_i \ge \delta} \frac{I_i}{100} \, E_i \, \left(\frac{\mu_{\text{en}}}{\rho}\right)_{\text{air}}(E_i)$$
//!   in $\mu\text{Gy}\cdot\text{m}^2 / (\text{h}\cdot\text{MBq})$, using dry-air mass energy-absorption
//!   coefficients $(\mu_{\text{en}}/\rho)_{\text{air}}$ (10 keV – 10 MeV) computed from the ENDF/B-VIII.0
//!   Photo-Atomic Sublibrary (LLNL EPDL97) and PNNL-15870 dry air.
//! - **Gaussian detector broadening**: $\sigma = \text{FWHM} / (2\sqrt{2\ln 2})$, integrated analytically
//!   over each bin $[E_{\text{lo}}, E_{\text{hi}}]$ via $\operatorname{erf}$ (Abramowitz & Stegun 1964,
//!   Eq. 7.1.26, $|\epsilon| \le 1.5 \times 10^{-7}$) so total peak area is conserved.

use crate::decay_db::{DecayDb, EmissionFilter, EmissionKind, NuclideRecordRef};
use crate::kinetics::Inventory;
use crate::nuclide_id::NuclideId;

/// Exact SI / CODATA 2022 conversion: $1\text{ keV} = 1.602\,176\,634 \times 10^{-16}\text{ J}$.
pub const JOULES_PER_KEV: f64 = 1.602_176_634e-16;

/// $2\sqrt{2\ln 2}$ relating Gaussian FWHM to standard deviation $\sigma = \text{FWHM} / 2.354820045\dots$.
const FWHM_TO_SIGMA: f64 = 2.354_820_045_030_949_3;

/// Dry-air mass energy-absorption coefficients `(energy_kev, mu_en_over_rho_cm2_per_g)`
/// from 10 keV to 10 MeV.
///
/// Computed from the ENDF/B-VIII.0 Photo-Atomic & Atomic Relaxation Sublibraries
/// (LLNL EPDL97 / EADL, IAEA-NDS-224/225), exact Klein–Nishina Compton energy-transfer
/// fractions, and PNNL-15870 dry-air composition near sea level.
const AIR_MU_EN_RHO: [(f64, f64); 25] = [
    (10.0, 4.7403),
    (15.0, 1.3332),
    (20.0, 0.53823),
    (30.0, 0.15315),
    (40.0, 0.067817),
    (50.0, 0.040524),
    (60.0, 0.029988),
    (80.0, 0.023737),
    (100.0, 0.022987),
    (150.0, 0.024768),
    (200.0, 0.02661),
    (300.0, 0.028647),
    (400.0, 0.02936),
    (500.0, 0.029518),
    (600.0, 0.029346),
    (800.0, 0.028594),
    (1_000.0, 0.027597),
    (1_250.0, 0.026281),
    (1_500.0, 0.02502),
    (2_000.0, 0.022882),
    (3_000.0, 0.019788),
    (4_000.0, 0.017757),
    (5_000.0, 0.016324),
    (6_000.0, 0.015266),
    (10_000.0, 0.012887),
];

/// Log-log interpolated dry-air mass energy-absorption coefficient $(\mu_{\text{en}}/\rho)_{\text{air}}$
/// in $\text{cm}^2/\text{g}$ for photon energy `energy_kev` (clamped to `[10 keV, 10 MeV]`).
pub fn air_mu_en_over_rho(energy_kev: f64) -> f64 {
    if energy_kev <= AIR_MU_EN_RHO[0].0 {
        return AIR_MU_EN_RHO[0].1;
    }
    let last = AIR_MU_EN_RHO[AIR_MU_EN_RHO.len() - 1];
    if energy_kev >= last.0 {
        return last.1;
    }
    let hi = AIR_MU_EN_RHO.partition_point(|&(e, _)| e < energy_kev);
    let (e0, m0) = AIR_MU_EN_RHO[hi - 1];
    let (e1, m1) = AIR_MU_EN_RHO[hi];
    let frac = (energy_kev.ln() - e0.ln()) / (e1.ln() - e0.ln());
    (m0.ln() + frac * (m1.ln() - m0.ln())).exp()
}

/// Mean emitted energy per nuclear disintegration broken down by radiation type (keV/decay).
#[derive(Copy, Clone, Debug, Default, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct MeanEnergies {
    /// Mean gamma-ray energy per disintegration (keV/decay).
    pub gamma_kev: f64,
    /// Mean X-ray energy per disintegration (keV/decay).
    pub xray_kev: f64,
    /// Mean alpha-particle energy per disintegration (keV/decay).
    pub alpha_kev: f64,
    /// Mean beta-minus energy per disintegration (keV/decay).
    pub beta_minus_kev: f64,
    /// Mean beta-plus energy per disintegration (keV/decay).
    pub beta_plus_kev: f64,
    /// Mean 511 keV annihilation photon energy per disintegration (keV/decay).
    pub annihilation_kev: f64,
    /// Mean internal-conversion electron energy per disintegration (keV/decay).
    pub conversion_electron_kev: f64,
    /// Mean Auger electron energy per disintegration (keV/decay).
    pub auger_kev: f64,
    /// Mean energy of other/unclassified radiations per disintegration (keV/decay).
    pub other_kev: f64,
    /// Total mean emitted energy across all radiation types (keV/decay).
    pub total_kev: f64,
}

impl MeanEnergies {
    /// Total electromagnetic (gamma + X-ray + annihilation) mean energy per decay in keV.
    pub const fn photon_kev(&self) -> f64 {
        self.gamma_kev + self.xray_kev + self.annihilation_kev
    }

    /// Total charged-particle (alpha + beta- + beta+ + CE + Auger) mean energy per decay in keV.
    pub const fn charged_particle_kev(&self) -> f64 {
        self.alpha_kev
            + self.beta_minus_kev
            + self.beta_plus_kev
            + self.conversion_electron_kev
            + self.auger_kev
    }

    /// Total decay heat power per Becquerel in W/Bq ($= \bar{E}_{\text{total}} \cdot 1.602176634 \times 10^{-16}$).
    pub fn decay_heat_w_per_bq(&self) -> f64 {
        self.total_kev * JOULES_PER_KEV
    }
}

impl<'a> NuclideRecordRef<'a> {
    /// Compute mean emitted energies per disintegration (keV/decay) across all recorded emissions.
    pub fn mean_energies_kev(&self) -> MeanEnergies {
        let mut m = MeanEnergies::default();
        for em in self.emissions() {
            let e = em.energy_kev.value;
            let y = em.intensity_pct.value * 0.01;
            if !e.is_finite() || !y.is_finite() || e <= 0.0 || y <= 0.0 {
                continue;
            }
            let contrib = e * y;
            match em.kind {
                EmissionKind::Gamma => m.gamma_kev += contrib,
                EmissionKind::XRay => m.xray_kev += contrib,
                EmissionKind::Alpha => m.alpha_kev += contrib,
                EmissionKind::BetaMinus => m.beta_minus_kev += contrib,
                EmissionKind::BetaPlus => m.beta_plus_kev += contrib,
                EmissionKind::Annihilation => m.annihilation_kev += contrib,
                EmissionKind::ConversionElectron => m.conversion_electron_kev += contrib,
                EmissionKind::Auger => m.auger_kev += contrib,
                _ => m.other_kev += contrib,
            }
            m.total_kev += contrib;
        }
        m
    }

    /// Air kerma rate constant $\Gamma_\delta$ in $\mu\text{Gy}\cdot\text{m}^2 / (\text{h}\cdot\text{MBq})$
    /// for all photon emissions (gamma, X-ray, annihilation) with energy $\ge$ `min_energy_kev`.
    ///
    /// Uses NIST Hubbell & Seltzer (2004) dry-air $(\mu_{\text{en}}/\rho)_{\text{air}}$ and exact SI constants.
    pub fn gamma_constant_cutoff(&self, min_energy_kev: f64) -> f64 {
        // Prefactor: (10^6 Bq/MBq * 3600 s/h * 10^6 uGy/Gy * JOULES_PER_KEV * 0.1 m^2/kg per cm^2/g) / (4 * pi)
        const PREFACTOR: f64 =
            (1e12 * 3600.0 * JOULES_PER_KEV * 0.1) / (4.0 * std::f64::consts::PI);

        let mut sum = 0.0_f64;
        for em in self.emissions() {
            if !matches!(
                em.kind,
                EmissionKind::Gamma | EmissionKind::XRay | EmissionKind::Annihilation
            ) {
                continue;
            }
            let e = em.energy_kev.value;
            let y = em.intensity_pct.value * 0.01;
            if !e.is_finite() || !y.is_finite() || e < min_energy_kev || y <= 0.0 {
                continue;
            }
            sum += y * e * air_mu_en_over_rho(e);
        }
        PREFACTOR * sum
    }

    /// Standard air kerma rate constant $\Gamma_{20}$ in $\mu\text{Gy}\cdot\text{m}^2 / (\text{h}\cdot\text{MBq})$
    /// with the conventional 20 keV low-energy photon cutoff (Smith & Stabin 2012).
    pub fn gamma_constant(&self) -> f64 {
        self.gamma_constant_cutoff(20.0)
    }
}

/// Aggregated discrete emission line from a nuclide [`Inventory`].
#[derive(Copy, Clone, Debug, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct InventoryEmission {
    /// Emitting nuclide identifier.
    pub nuclide: NuclideId,
    /// Discrete emission energy in keV.
    pub energy_kev: f64,
    /// Instantaneous emission rate in photons/particles per second ($\text{s}^{-1}$).
    pub rate_per_sec: f64,
    /// Radiation particle/photon category.
    pub kind: EmissionKind,
}

impl DecayDb {
    /// Compute all instantaneous discrete emission lines from `inventory` matching `filter`,
    /// sorted by ascending `energy_kev`.
    pub fn inventory_emissions(
        &self,
        inventory: &Inventory,
        filter: EmissionFilter<'_>,
    ) -> Vec<InventoryEmission> {
        let mut out = Vec::new();
        for (id, _) in inventory.iter() {
            let act_bq = inventory.activity_bq(self, id);
            if act_bq <= 0.0 {
                continue;
            }
            let Some(rec) = self.get(id) else {
                continue;
            };
            for em in rec.emissions() {
                if let Some(min_i) = filter.min_intensity_pct
                    && em.intensity_pct.value < min_i
                {
                    continue;
                }
                if let Some(kinds) = filter.kinds
                    && !kinds.contains(&em.kind)
                {
                    continue;
                }
                let e = em.energy_kev.value;
                let y = em.intensity_pct.value * 0.01;
                if e.is_finite() && y.is_finite() && e > 0.0 && y > 0.0 {
                    out.push(InventoryEmission {
                        nuclide: id,
                        energy_kev: e,
                        rate_per_sec: act_bq * y,
                        kind: em.kind,
                    });
                }
            }
        }
        out.sort_unstable_by(|a, b| a.energy_kev.total_cmp(&b.energy_kev));
        out
    }
}

/// Uniformly binned detector spectrum synthesized by Gaussian broadening of discrete emission lines.
#[derive(Clone, Debug, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct BinnedSpectrum {
    /// Lower edge of the first energy bin in keV.
    pub e_min_kev: f64,
    /// Upper edge of the last energy bin in keV.
    pub e_max_kev: f64,
    /// Uniform width of each energy bin in keV.
    pub bin_width_kev: f64,
    /// Emission rate (or counts) in each bin `[e_min + i * bin_width, e_min + (i + 1) * bin_width)`.
    pub counts: Vec<f64>,
}

impl BinnedSpectrum {
    /// Synthesize a Gaussian-broadened spectrum over `[e_min_kev, e_max_kev]` with `num_bins` bins,
    /// where `fwhm_kev(energy_kev)` gives the detector FWHM in keV at `energy_kev`.
    ///
    /// Integrates each Gaussian analytically over every bin via `erf` so total peak area is conserved.
    pub fn from_emissions(
        lines: &[InventoryEmission],
        e_min_kev: f64,
        e_max_kev: f64,
        num_bins: usize,
        fwhm_kev: impl Fn(f64) -> f64,
    ) -> Self {
        if num_bins == 0
            || !e_min_kev.is_finite()
            || !e_max_kev.is_finite()
            || e_max_kev <= e_min_kev
        {
            return Self {
                e_min_kev,
                e_max_kev,
                bin_width_kev: 0.0,
                counts: Vec::new(),
            };
        }

        let bin_width = (e_max_kev - e_min_kev) / (num_bins as f64);
        let mut counts = vec![0.0_f64; num_bins];

        for line in lines {
            if !line.rate_per_sec.is_finite() || line.rate_per_sec <= 0.0 {
                continue;
            }
            let fwhm = fwhm_kev(line.energy_kev);
            if !fwhm.is_finite() || fwhm <= 0.0 {
                // Impulse into single bin
                if line.energy_kev >= e_min_kev && line.energy_kev < e_max_kev {
                    let b = ((line.energy_kev - e_min_kev) / bin_width) as usize;
                    if b < num_bins {
                        counts[b] += line.rate_per_sec;
                    }
                }
                continue;
            }

            let sigma = fwhm / FWHM_TO_SIGMA;
            let inv_sqrt2_sigma = 1.0 / (std::f64::consts::SQRT_2 * sigma);
            let lo_e = line.energy_kev - 6.0 * sigma;
            let hi_e = line.energy_kev + 6.0 * sigma;
            if hi_e <= e_min_kev || lo_e >= e_max_kev {
                continue;
            }
            let b_start = ((lo_e - e_min_kev) / bin_width).floor().max(0.0) as usize;
            let b_end = (((hi_e - e_min_kev) / bin_width).ceil().max(0.0) as usize).min(num_bins);

            for (b, slot) in counts.iter_mut().enumerate().take(b_end).skip(b_start) {
                let e0 = e_min_kev + (b as f64) * bin_width;
                let e1 = e0 + bin_width;
                let cdf0 = 0.5 * (1.0 + erf_approx((e0 - line.energy_kev) * inv_sqrt2_sigma));
                let cdf1 = 0.5 * (1.0 + erf_approx((e1 - line.energy_kev) * inv_sqrt2_sigma));
                *slot += line.rate_per_sec * (cdf1 - cdf0).max(0.0);
            }
        }

        Self {
            e_min_kev,
            e_max_kev,
            bin_width_kev: bin_width,
            counts,
        }
    }

    /// Center energy (keV) of bin `index`.
    pub fn bin_center_kev(&self, index: usize) -> f64 {
        self.e_min_kev + ((index as f64) + 0.5) * self.bin_width_kev
    }

    /// Sum of counts/rates across all bins.
    pub fn total(&self) -> f64 {
        self.counts.iter().sum()
    }
}

/// Rational approximation to $\operatorname{erf}(x)$ (Abramowitz & Stegun 1964, Eq. 7.1.26;
/// maximum absolute error $1.5 \times 10^{-7}$).
fn erf_approx(x: f64) -> f64 {
    let sign = if x < 0.0 { -1.0 } else { 1.0 };
    let ax = x.abs();
    let t = 1.0 / (1.0 + 0.327_591_1 * ax);
    let poly = t
        * (0.254_829_592
            + t * (-0.284_496_736
                + t * (1.421_413_741 + t * (-1.453_152_027 + t * 1.061_405_429))));
    sign * (1.0 - poly * (-ax * ax).exp())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn binned_spectrum_conserves_total_emission_area() {
        let cs137 = NuclideId::parse("Cs-137").unwrap();
        let lines = [InventoryEmission {
            nuclide: cs137,
            energy_kev: 661.66,
            rate_per_sec: 1_000.0,
            kind: EmissionKind::Gamma,
        }];
        let spec = BinnedSpectrum::from_emissions(&lines, 0.0, 1500.0, 1500, |_| 10.0);
        assert!(
            (spec.total() - 1_000.0).abs() < 1e-3,
            "expected conserved area 1000.0, got {}",
            spec.total()
        );
        // Peak bin should be at 661..662 keV
        let peak_bin = spec
            .counts
            .iter()
            .enumerate()
            .max_by(|a, b| a.1.total_cmp(b.1))
            .unwrap()
            .0;
        assert!((spec.bin_center_kev(peak_bin) - 661.66).abs() <= 1.0);
    }

    #[cfg(feature = "emissions")]
    #[test]
    fn co60_and_cs137_gamma_constants_and_decay_heat_match_published_values() {
        let db = DecayDb::all();

        // Co-60 published air kerma rate constant Γ_20 ≈ 0.305 uGy·m²/(h·MBq) (Smith & Stabin 2012)
        let co60 = db.get_by_name("Co-60").unwrap();
        let gamma_co60 = co60.gamma_constant();
        assert!(
            (gamma_co60 - 0.305).abs() < 0.008,
            "Co-60 gamma constant = {gamma_co60}, expected ≈ 0.305"
        );
        // Co-60 gamma mean energy ≈ 1173.23*0.9985 + 1332.49*0.9998 ≈ 2503.7 keV/decay
        let me_co60 = co60.mean_energies_kev();
        assert!(
            (me_co60.gamma_kev - 2503.7).abs() < 10.0,
            "Co-60 mean gamma energy = {} keV",
            me_co60.gamma_kev
        );
        assert!(me_co60.decay_heat_w_per_bq() > 4e-13);

        // Cs-137 in secular equilibrium with Ba-137m (94.7% branch): Γ_20 ≈ 0.078 uGy·m²/(h·MBq)
        let ba137m = db.get_by_name("Ba-137m").unwrap();
        let gamma_cs137_eq = 0.947 * ba137m.gamma_constant();
        assert!(
            (gamma_cs137_eq - 0.078).abs() < 0.005,
            "Cs-137/Ba-137m equilibrium gamma constant = {gamma_cs137_eq}, expected ≈ 0.078"
        );

        // Inventory emission aggregation: 1 MBq Cs-137 aged 1 h -> ~851,000 photons/s at 661.66 keV
        let cs_id = NuclideId::parse("Cs-137").unwrap();
        let inv0 = Inventory::new().with_activity_bq(db, cs_id, 1e6).unwrap();
        let aged = db.evolve(&inv0, 3_600.0, crate::kinetics::EvolveOptions::default());
        let lines = db.inventory_emissions(
            &aged.inventory,
            EmissionFilter {
                min_intensity_pct: Some(50.0),
                kinds: Some(&[EmissionKind::Gamma]),
            },
        );
        assert_eq!(lines.len(), 1);
        assert!((lines[0].rate_per_sec - 851_000.0).abs() < 2_500.0);
    }
}
