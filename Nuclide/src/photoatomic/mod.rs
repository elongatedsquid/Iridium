//! Elemental ENDF/B-VIII.0 photon mass-attenuation lookup and generic-`Z` interpolation.
//!
//! Embeds evaluated photo-atomic interaction cross sections (`Z = 1..=98`, `1..=20_000 keV`)
//! from the **ENDF/B-VIII.0 Photo-Atomic Sublibrary** (derived from LLNL EPDL97, Cullen et al.,
//! UCRL-50400 Vol. 6 Rev. 5 / IAEA-NDS-225), preserving exact duplicate energy knots at
//! K, L, M, and N photoelectric absorption edges.

mod data;

use std::fmt;

pub use data::{MAX_ENERGY_KEV, MAX_Z, MIN_ENERGY_KEV, MIN_Z};
use data::{ELEMENT_OFFSETS, PHOTOATOMIC_ROWS};

/// Errors returned by photon attenuation lookups and material construction.
#[derive(Debug, Clone, PartialEq)]
pub enum AttenuationError {
    /// Material has no elemental components or zero total mass fraction.
    EmptyMaterial,
    /// Photon energy is outside the tabulated ENDF/B-VIII.0 range (`1..=20_000` keV).
    EnergyOutOfRange(f64),
    /// Atomic number is outside the supported ENDF/B-VIII.0 range (`1..=98`).
    InvalidAtomicNumber(f64),
    /// Material mass density is non-positive or non-finite.
    InvalidDensity(f64),
    /// Chemical formula syntax or element symbol is invalid.
    InvalidFormula(String),
}

impl fmt::Display for AttenuationError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::EmptyMaterial => {
                f.write_str("material must contain at least one element with positive mass fraction")
            }
            Self::EnergyOutOfRange(e) => write!(
                f,
                "photon energy {e} keV is out of supported range [{MIN_ENERGY_KEV:.1}, {MAX_ENERGY_KEV:.1}]"
            ),
            Self::InvalidAtomicNumber(z) => write!(
                f,
                "atomic number {z} is out of supported range [{MIN_Z}, {MAX_Z}]"
            ),
            Self::InvalidDensity(rho) => write!(
                f,
                "material density must be positive and finite (got {rho} g/cm^3)"
            ),
            Self::InvalidFormula(msg) => write!(f, "invalid chemical formula: {msg}"),
        }
    }
}

impl std::error::Error for AttenuationError {}

/// Photon interaction channel returned by attenuation lookups.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub enum CrossSectionChannel {
    /// Coherent (Rayleigh) scattering.
    Coherent,
    /// Incoherent (Compton) scattering.
    Incoherent,
    /// Pair production in nuclear and electron fields combined.
    Pair,
    /// Photoelectric absorption.
    Photoelectric,
    /// Total attenuation including coherent (Rayleigh) scattering.
    Total,
    /// Total attenuation excluding coherent scattering (narrow-beam transmission).
    TotalWithoutCoherent,
}

impl CrossSectionChannel {
    /// Column index into each row of `PHOTOATOMIC_ROWS`.
    const fn column_index(self) -> usize {
        match self {
            Self::Total => 1,
            Self::TotalWithoutCoherent => 2,
            Self::Photoelectric => 3,
            Self::Incoherent => 4,
            Self::Coherent => 5,
            Self::Pair => 6,
        }
    }
}

/// Evaluates the photon mass-attenuation coefficient (`cm^2/g`) for element `z` (`1..=98`).
///
/// Uses piece-wise log–log interpolation on the embedded ENDF/B-VIII.0 photo-atomic
/// energy grid (`1.0..=20_000.0` keV) while preserving duplicate energy knots at K/L/M/N
/// absorption edges. At an exact edge energy, returns the post-edge (upper) cross section.
/// Across the pair-production threshold where the lower knot is zero, falls back to linear
/// interpolation so values remain finite and non-negative.
///
/// # Errors
///
/// Returns [`AttenuationError::InvalidAtomicNumber`] if `z` is outside `1..=98`,
/// or [`AttenuationError::EnergyOutOfRange`] if `energy_kev` is non-finite or
/// outside `1.0..=20_000.0` keV.
pub fn element_mass_attenuation(
    z: u8,
    energy_kev: f64,
    channel: CrossSectionChannel,
) -> Result<f64, AttenuationError> {
    if !(MIN_Z..=MAX_Z).contains(&z) {
        return Err(AttenuationError::InvalidAtomicNumber(f64::from(z)));
    }
    validate_energy(energy_kev)?;

    let rows = element_rows(z)?;
    let col = channel.column_index();
    let idx = rows.partition_point(|row| f64::from(row[0]) <= energy_kev);

    if idx == 0 {
        let first = rows
            .first()
            .ok_or_else(|| AttenuationError::InvalidAtomicNumber(f64::from(z)))?;
        let val = first
            .get(col)
            .copied()
            .ok_or_else(|| AttenuationError::InvalidAtomicNumber(f64::from(z)))?;
        return Ok(f64::from(val));
    }
    let prev = idx.saturating_sub(1);
    let r0 = rows
        .get(prev)
        .ok_or_else(|| AttenuationError::InvalidAtomicNumber(f64::from(z)))?;
    let e0 = f64::from(r0[0]);
    let y0 = f64::from(
        r0.get(col)
            .copied()
            .ok_or_else(|| AttenuationError::InvalidAtomicNumber(f64::from(z)))?,
    );

    let Some(r1) = rows.get(idx) else {
        return Ok(y0);
    };
    let e1 = f64::from(r1[0]);
    let y1 = f64::from(
        r1.get(col)
            .copied()
            .ok_or_else(|| AttenuationError::InvalidAtomicNumber(f64::from(z)))?,
    );

    Ok(log_log_interp(energy_kev, e0, e1, y0, y1))
}

/// Evaluates the photon mass-attenuation coefficient (`cm^2/g`) for a continuous
/// effective atomic number `z_eff` in `[1.0, 98.0]`.
///
/// Interpolates log–log in atomic number between `floor(z_eff)` and `ceil(z_eff)`
/// at the queried photon energy.
///
/// # Errors
///
/// Returns [`AttenuationError::InvalidAtomicNumber`] if `z_eff` is non-finite or
/// outside `[1.0, 98.0]`, or [`AttenuationError::EnergyOutOfRange`] if
/// `energy_kev` is non-finite or outside `1.0..=20_000.0` keV.
pub fn generic_mass_attenuation(
    z_eff: f64,
    energy_kev: f64,
    channel: CrossSectionChannel,
) -> Result<f64, AttenuationError> {
    if !z_eff.is_finite() || !(f64::from(MIN_Z)..=f64::from(MAX_Z)).contains(&z_eff) {
        return Err(AttenuationError::InvalidAtomicNumber(z_eff));
    }
    validate_energy(energy_kev)?;

    let z_lo = (MIN_Z..=MAX_Z)
        .rfind(|&candidate| f64::from(candidate) <= z_eff)
        .unwrap_or(MIN_Z);
    let z_hi = if f64::from(z_lo) >= z_eff {
        z_lo
    } else {
        z_lo.saturating_add(1).min(MAX_Z)
    };

    let y_lo = element_mass_attenuation(z_lo, energy_kev, channel)?;
    if z_lo == z_hi {
        return Ok(y_lo);
    }
    let y_hi = element_mass_attenuation(z_hi, energy_kev, channel)?;
    Ok(log_log_interp(
        z_eff,
        f64::from(z_lo),
        f64::from(z_hi),
        y_lo,
        y_hi,
    ))
}

/// Returns the sorted photoelectric absorption-edge energies (`keV`) tabulated for element `z` (`1..=98`).
///
/// # Errors
///
/// Returns [`AttenuationError::InvalidAtomicNumber`] if `z` is outside `1..=98`.
pub fn element_absorption_edges(z: u8) -> Result<Vec<f64>, AttenuationError> {
    if !(MIN_Z..=MAX_Z).contains(&z) {
        return Err(AttenuationError::InvalidAtomicNumber(f64::from(z)));
    }
    let rows = element_rows(z)?;
    let mut edges = Vec::new();
    for pair in rows.windows(2) {
        let e0 = f64::from(pair[0][0]);
        let e1 = f64::from(pair[1][0]);
        if (e1 - e0).abs() <= 1e-5 && edges.last().is_none_or(|&last: &f64| (last - e1).abs() > 1e-4)
        {
            edges.push(e1);
        }
    }
    Ok(edges)
}

fn element_rows(z: u8) -> Result<&'static [[f32; 7]], AttenuationError> {
    let start_idx = usize::from(z.saturating_sub(1));
    let end_idx = usize::from(z);
    let (&start, &end) = (
        ELEMENT_OFFSETS
            .get(start_idx)
            .ok_or_else(|| AttenuationError::InvalidAtomicNumber(f64::from(z)))?,
        ELEMENT_OFFSETS
            .get(end_idx)
            .ok_or_else(|| AttenuationError::InvalidAtomicNumber(f64::from(z)))?,
    );
    PHOTOATOMIC_ROWS
        .get(start..end)
        .ok_or_else(|| AttenuationError::InvalidAtomicNumber(f64::from(z)))
}

fn log_log_interp(x: f64, x0: f64, x1: f64, y0: f64, y1: f64) -> f64 {
    if x <= x0 || x1 <= x0 {
        return y0;
    }
    if x >= x1 {
        return y1;
    }
    if y0 <= 0.0 || y1 <= 0.0 {
        if y0 <= 0.0 && y1 <= 0.0 {
            return 0.0;
        }
        let frac = (x - x0) / (x1 - x0);
        return frac.mul_add(y1 - y0, y0);
    }
    let frac = (x / x0).log(x1 / x0);
    frac.mul_add(y1.ln() - y0.ln(), y0.ln()).exp()
}

pub(crate) fn validate_energy(energy_kev: f64) -> Result<(), AttenuationError> {
    if !energy_kev.is_finite() || !(MIN_ENERGY_KEV..=MAX_ENERGY_KEV).contains(&energy_kev) {
        return Err(AttenuationError::EnergyOutOfRange(energy_kev));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pb_661_7_kev_and_k_edge_discontinuity() {
        let mu_rho =
            element_mass_attenuation(82, 661.7, CrossSectionChannel::TotalWithoutCoherent).unwrap();
        assert!((mu_rho - 0.104).abs() / 0.104 < 0.02, "got {mu_rho}");

        let below = element_mass_attenuation(82, 87.5, CrossSectionChannel::Total).unwrap();
        let above = element_mass_attenuation(82, 88.5, CrossSectionChannel::Total).unwrap();
        assert!(above > 3.0 * below);

        let edges = element_absorption_edges(82).unwrap();
        assert!(edges.iter().any(|&e| (e - 88.0).abs() < 0.2));
    }

    #[test]
    fn generic_z_and_bounds() {
        let z26 =
            element_mass_attenuation(26, 500.0, CrossSectionChannel::TotalWithoutCoherent).unwrap();
        let z27 =
            element_mass_attenuation(27, 500.0, CrossSectionChannel::TotalWithoutCoherent).unwrap();
        let mid = generic_mass_attenuation(26.5, 500.0, CrossSectionChannel::TotalWithoutCoherent)
            .unwrap();
        assert!(mid >= z26.min(z27) && mid <= z26.max(z27));

        assert!(matches!(
            element_mass_attenuation(0, 100.0, CrossSectionChannel::Total),
            Err(AttenuationError::InvalidAtomicNumber(_))
        ));
        assert!(matches!(
            element_mass_attenuation(99, 100.0, CrossSectionChannel::Total),
            Err(AttenuationError::InvalidAtomicNumber(_))
        ));
        assert!(matches!(
            element_mass_attenuation(82, 0.5, CrossSectionChannel::Total),
            Err(AttenuationError::EnergyOutOfRange(_))
        ));
    }
}
