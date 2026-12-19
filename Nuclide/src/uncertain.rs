//! Scalar quantities with optional symmetric 1σ uncertainties.

use std::fmt;

use crate::constant::AVOGADRO;

/// A scalar quantity with an optional 1σ symmetric uncertainty.
#[derive(Copy, Clone, Debug, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct Uncertain<T = f64> {
    /// Central (nominal) value.
    pub value: T,
    /// Optional 1σ symmetric standard uncertainty, or `None` if exact/unreported.
    pub uncertainty: Option<T>,
}

impl<T> Uncertain<T> {
    /// Create a value with an explicit uncertainty.
    pub const fn new(value: T, uncertainty: T) -> Self {
        Self {
            value,
            uncertainty: Some(uncertainty),
        }
    }

    /// Create an exact value with no associated uncertainty.
    pub const fn exact(value: T) -> Self {
        Self {
            value,
            uncertainty: None,
        }
    }

    /// Return the central value.
    pub const fn value(&self) -> &T {
        &self.value
    }

    /// Return the optional uncertainty.
    pub const fn uncertainty(&self) -> Option<&T> {
        self.uncertainty.as_ref()
    }

    /// True if no uncertainty is attached.
    pub const fn is_exact(&self) -> bool {
        self.uncertainty.is_none()
    }
}

impl Uncertain<f64> {
    /// Construct from an optional uncertainty, normalizing negative or non-finite
    /// sentinel values (such as `-1.0`) to `None`.
    pub fn from_opt(value: f64, uncertainty: Option<f64>) -> Self {
        let clean_unc = uncertainty.filter(|u| u.is_finite() && *u >= 0.0);
        Self {
            value,
            uncertainty: clean_unc,
        }
    }

    /// Relative uncertainty `|σ / value|`, or `None` if exact or `value == 0`.
    pub fn relative_uncertainty(self) -> Option<f64> {
        let u = self.uncertainty?;
        if self.value == 0.0 || !self.value.is_finite() {
            return None;
        }
        Some((u / self.value).abs())
    }

    /// Compute specific activity in Bq/g from half-life (s) and atomic mass (u / g·mol⁻¹):
    /// `A_sp = ln(2) * N_A / (T_1/2 * M)`, propagating uncertainties in quadrature.
    pub fn specific_activity_bq_per_g(
        half_life_s: Uncertain<f64>,
        atomic_mass_u: Uncertain<f64>,
    ) -> Uncertain<f64> {
        if half_life_s.value.is_infinite() {
            return Uncertain::exact(0.0);
        }
        if half_life_s.value <= 0.0 || atomic_mass_u.value <= 0.0 {
            return Uncertain::exact(f64::NAN);
        }
        let sa = (std::f64::consts::LN_2 * AVOGADRO) / (half_life_s.value * atomic_mass_u.value);
        let rel_t = half_life_s.relative_uncertainty();
        let rel_m = atomic_mass_u.relative_uncertainty();
        let unc = match (rel_t, rel_m) {
            (None, None) => None,
            (Some(rt), None) => Some(sa * rt),
            (None, Some(rm)) => Some(sa * rm),
            (Some(rt), Some(rm)) => Some(sa * (rt * rt + rm * rm).sqrt()),
        };
        Uncertain::from_opt(sa, unc)
    }
}

impl<T: fmt::Display> fmt::Display for Uncertain<T> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match &self.uncertainty {
            Some(u) => write!(f, "{} ± {}", self.value, u),
            None => write!(f, "{}", self.value),
        }
    }
}

impl<T> From<T> for Uncertain<T> {
    fn from(value: T) -> Self {
        Self::exact(value)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn normalizes_negative_sentinel_uncertainty() {
        let x = Uncertain::from_opt(661.6553, Some(-1.0));
        assert!(x.is_exact());
        assert_eq!(x.to_string(), "661.6553");

        let y = Uncertain::from_opt(661.6553, Some(0.003));
        assert_eq!(y.uncertainty, Some(0.003));
        assert_eq!(y.to_string(), "661.6553 ± 0.003");
    }

    #[test]
    fn specific_activity_matches_cs137_lnhb() {
        // Cs-137: T1/2 = 9.473e8 ± 7e5 s, M ≈ 136.9070895 u -> ~3.2165e12 ± 2.4e9 Bq/g
        let hl = Uncertain::new(947_300_000.0, 700_000.0);
        let mass = Uncertain::exact(136.907_089_5);
        let sa = Uncertain::specific_activity_bq_per_g(hl, mass);
        assert!((sa.value - 3.2165e12).abs() / 3.2165e12 < 1e-3);
        let u = sa.uncertainty.unwrap();
        assert!((u - 2.38e9).abs() / 2.38e9 < 2e-2);

        // Stable nuclide -> 0 Bq/g exact
        let stable = Uncertain::specific_activity_bq_per_g(
            Uncertain::exact(f64::INFINITY),
            Uncertain::exact(12.0),
        );
        assert_eq!(stable, Uncertain::exact(0.0));
    }
}
