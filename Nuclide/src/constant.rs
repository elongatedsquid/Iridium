//! Fundamental physical and radiological constants (SI 2019 exact definitions & CODATA 2022).

/// Exact SI 2019 / CODATA 2022 Avogadro constant $N_A$ in $\text{mol}^{-1}$.
pub const AVOGADRO_PER_MOL: f64 = 6.022_140_76e23;

/// Exact traditional Curie activity definition in Becquerels (`3.7e10 Bq`).
pub const BQ_PER_CI: f64 = 3.7e10;

/// Atomic mass constant energy equivalent $u c^2$ in $\text{MeV}$ (CODATA 2022).
pub const DALTON_MEV: f64 = 931.494_103_72;

/// Electron rest mass $m_e$ in unified atomic mass units ($\text{Da}$, CODATA 2022).
pub const ELECTRON_MASS_DA: f64 = 5.485_799_090_441e-4;

/// Electron rest-mass energy $m_e c^2$ in $\text{keV}$ (CODATA 2022; positron annihilation line).
pub const ELECTRON_REST_MASS_KEV: f64 = 510.998_950_69;

/// Exact SI 2019 elementary charge $e$ in Coulombs.
pub const ELEMENTARY_CHARGE_C: f64 = 1.602_176_634e-19;

/// Proton rest mass $m_p$ in unified atomic mass units ($\text{Da}$, CODATA 2022).
pub const PROTON_MASS_DA: f64 = 1.007_276_466_578_9;

/// Neutron rest mass $m_n$ in unified atomic mass units ($\text{Da}$, CODATA 2022).
pub const NEUTRON_MASS_DA: f64 = 1.008_664_916_06;

/// Alpha particle ($^4\text{He}^{2+}$) rest mass in unified atomic mass units ($\text{Da}$, CODATA 2022).
pub const ALPHA_MASS_DA: f64 = 4.001_506_179_129;

/// Deuteron ($^2\text{H}^+$) rest mass in unified atomic mass units ($\text{Da}$, CODATA 2022).
pub const DEUTERON_MASS_DA: f64 = 2.013_553_212_544;

/// Triton ($^3\text{H}^+$) rest mass in unified atomic mass units ($\text{Da}$, CODATA 2022).
pub const TRITON_MASS_DA: f64 = 3.015_500_715_97;

/// Seconds in one IAU Julian year (`365.25` days of `86,400` seconds).
pub const SECONDS_PER_JULIAN_YEAR: f64 = 31_557_600.0;

// Internal crate aliases preserved for existing mass/decay modules.
pub(crate) const PROTONMASS: f64 = PROTON_MASS_DA;
pub(crate) const NEUTRONMASS: f64 = NEUTRON_MASS_DA;
pub(crate) const ELECTRONMASS: f64 = ELECTRON_MASS_DA;
pub(crate) const ALPHAMASS: f64 = ALPHA_MASS_DA;
pub(crate) const TRITONMASS: f64 = TRITON_MASS_DA;
pub(crate) const DEUTERONMASS: f64 = DEUTERON_MASS_DA;
pub(crate) const NEUTRINOMASS: f64 = 1.288_25e-10;
pub(crate) const NUCLIDE_COUNT: usize = 3585;
pub(crate) const MEV_DALTON: f64 = 1.0 / DALTON_MEV;
pub(crate) const AVOGADRO: f64 = AVOGADRO_PER_MOL;
pub(crate) const FLOAT_64: f64 = 18_446_744_073_709_552_000.0;

/// Computes specific activity $A_{\text{sp}} = \frac{\ln 2 \cdot N_A}{T_{1/2} \cdot M}$ in $\text{Bq/g}$.
///
/// Returns `Some(0.0)` when `half_life_s == f64::INFINITY` (stable nuclide) and `None`
/// if `half_life_s` or `molar_mass_g_mol` is non-positive or `NaN`.
#[must_use]
pub fn specific_activity_bq_per_g(half_life_s: f64, molar_mass_g_mol: f64) -> Option<f64> {
    if !molar_mass_g_mol.is_finite() || molar_mass_g_mol <= 0.0 {
        return None;
    }
    if half_life_s.is_infinite() && half_life_s.is_sign_positive() {
        return Some(0.0);
    }
    if !half_life_s.is_finite() || half_life_s <= 0.0 {
        return None;
    }
    let sa = (std::f64::consts::LN_2 * AVOGADRO_PER_MOL) / (half_life_s * molar_mass_g_mol);
    sa.is_finite().then_some(sa)
}
