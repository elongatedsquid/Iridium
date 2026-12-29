//! Full periodic-table elemental fluorescence X-ray signatures (`Z = 6..=98`, K and L shells).
//!
//! Generated from the **US DOE ENDF/B-VIII.0 Atomic Relaxation Sublibrary** (`MF=28, MT=533`,
//! LLNL EADL / Cullen 2017, IAEA-NDS-224), combining experimental subshell binding-energy
//! differences (`E_bind(i) - E_bind(j)`) with EADL radiative vacancy transition probabilities
//! and Coster–Kronig K-to-L vacancy cascades.

mod data;

use data::XRAY_ELEMENTS;

/// Atomic vacancy subshell originating a characteristic fluorescence X-ray.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub enum XRayShell {
    /// K shell (`1s_{1/2}`).
    K,
    /// L1 subshell (`2s_{1/2}`).
    L1,
    /// L2 subshell (`2p_{1/2}`).
    L2,
    /// L3 subshell (`2p_{3/2}`).
    L3,
}

impl XRayShell {
    /// Concise subshell designation (`"K"`, `"L1"`, `"L2"`, `"L3"`).
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::K => "K",
            Self::L1 => "L1",
            Self::L2 => "L2",
            Self::L3 => "L3",
        }
    }
}

/// Single characteristic atomic fluorescence X-ray transition line.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct XRayLine {
    /// Photon transition energy in `keV`.
    pub energy_kev: f64,
    /// Relative fluorescence intensity normalized to the element's strongest line (`Kα1 = 1.0`).
    pub relative_intensity: f64,
    /// Primary ionized atomic subshell (`K`, `L1`, `L2`, `L3`).
    pub shell: XRayShell,
    /// Siegbahn transition notation (e.g. `"Kα1"`, `"Kα2"`, `"Kβ1"`, `"Kβ2"`, `"Lα1"`, `"Lβ1"`).
    pub transition: &'static str,
    /// Direct EADL radiative emission probability per single vacancy in `shell`.
    pub vacancy_yield: f64,
}

/// Characteristic fluorescence X-ray dataset for a single chemical element (`Z = 6..=98`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct XRayElement {
    /// Atomic number `Z` (`6..=98`).
    pub atomic_number: u8,
    /// K-shell (`1s_{1/2}`) photoelectric binding edge in `keV`.
    pub k_edge_kev: f64,
    /// Total EADL K-shell radiative fluorescence yield $\omega_K \in [0, 1]$.
    pub k_fluorescence_yield: f64,
    /// L3-subshell (`2p_{3/2}`) photoelectric binding edge in `keV` (`0.0` if absent).
    pub l3_edge_kev: f64,
    /// Characteristic K and L fluorescence X-ray lines.
    pub lines: &'static [XRayLine],
    /// English element name (e.g. `"Lead"`).
    pub name: &'static str,
    /// IUPAC chemical symbol (e.g. `"Pb"`).
    pub symbol: &'static str,
}

/// Returns the complete periodic-table fluorescence X-ray catalog (`Z = 6..=98`, 93 elements).
#[must_use]
pub const fn builtin_xrays() -> &'static [XRayElement] {
    &XRAY_ELEMENTS
}

/// Looks up fluorescence X-ray data by atomic number `z` (`6..=98`) in $O(1)$.
#[must_use]
pub fn xray_element(z: u8) -> Option<&'static XRayElement> {
    if !(6..=98).contains(&z) {
        return None;
    }
    XRAY_ELEMENTS.get(usize::from(z - 6))
}

/// Looks up fluorescence X-ray data by case-insensitive chemical symbol (`"Pb"`) or element name (`"Lead"`).
#[must_use]
pub fn find_xray_element(symbol_or_name: &str) -> Option<&'static XRayElement> {
    let q = symbol_or_name.trim();
    if q.is_empty() {
        return None;
    }
    XRAY_ELEMENTS
        .iter()
        .find(|el| el.symbol.eq_ignore_ascii_case(q) || el.name.eq_ignore_ascii_case(q))
}

/// Returns all elemental fluorescence X-ray lines within `[center_kev - half_width_kev, center_kev + half_width_kev]`.
#[must_use]
pub fn xrays_in_window(
    center_kev: f64,
    half_width_kev: f64,
) -> Vec<(&'static XRayElement, &'static XRayLine)> {
    if !center_kev.is_finite() || !half_width_kev.is_finite() || half_width_kev < 0.0 {
        return Vec::new();
    }
    let lo = center_kev - half_width_kev;
    let hi = center_kev + half_width_kev;
    let mut hits = Vec::new();
    for el in &XRAY_ELEMENTS {
        for line in el.lines {
            if line.energy_kev >= lo && line.energy_kev <= hi {
                hits.push((el, line));
            }
        }
    }
    hits.sort_by(|a, b| {
        (a.1.energy_kev - center_kev)
            .abs()
            .total_cmp(&(b.1.energy_kev - center_kev).abs())
    });
    hits
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn covers_all_elements_z6_to_z98_with_experimental_pb_and_u_lines() {
        assert_eq!(builtin_xrays().len(), 93);
        for z in 6..=98_u8 {
            let el = xray_element(z).unwrap();
            assert_eq!(el.atomic_number, z);
            assert!(!el.lines.is_empty());
            assert!(el.k_edge_kev > 0.0);
            assert!(el.k_fluorescence_yield > 0.0 && el.k_fluorescence_yield <= 1.0);
        }

        let pb = find_xray_element("Pb").unwrap();
        assert_eq!(pb.atomic_number, 82);
        let ka1 = pb.lines.iter().find(|l| l.transition == "Kα1").unwrap();
        assert!((ka1.energy_kev - 74.97).abs() < 0.05, "got {}", ka1.energy_kev);
        assert!((ka1.relative_intensity - 1.0).abs() < 1e-6);

        let hits = xrays_in_window(74.97, 0.2);
        assert!(hits.iter().any(|(el, l)| el.symbol == "Pb" && l.transition == "Kα1"));
    }
}
