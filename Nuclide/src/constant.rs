//! Fundamental physical constants (CODATA 2018/2022 & SI 2019 exact definitions).

/// Proton rest mass $m_p$ in unified atomic mass units (CODATA 2018/2022).
pub(crate) const PROTONMASS: f64 = 1.007_276_466_621;
/// Neutron rest mass $m_n$ in unified atomic mass units (CODATA 2018/2022).
pub(crate) const NEUTRONMASS: f64 = 1.008_664_915_95;
/// Electron rest mass $m_e$ in unified atomic mass units (CODATA 2018/2022).
pub(crate) const ELECTRONMASS: f64 = 5.485_799_090_65e-4;
/// Alpha particle ($^4\text{He}^{2+}$) rest mass in unified atomic mass units (CODATA 2018/2022).
pub(crate) const ALPHAMASS: f64 = 4.001_506_179_127;
/// Triton ($^3\text{H}^+$) rest mass in unified atomic mass units (CODATA 2018/2022).
pub(crate) const TRITONMASS: f64 = 3.015_500_716_21;
/// Deuteron ($^2\text{H}^+$) rest mass in unified atomic mass units (CODATA 2018/2022).
pub(crate) const DEUTERONMASS: f64 = 2.013_553_212_745;

/// Effective neutrino mass upper bound (~0.12 eV/c², Planck 2018 cosmological limit) in Da.
pub(crate) const NEUTRINOMASS: f64 = 1.288_25e-10;

/// Number of ground-state nuclides in the built-in static tables.
pub(crate) const NUCLIDE_COUNT: usize = 3585;

/// Atomic mass constant energy equivalent $u c^2$ in MeV (CODATA 2018/2022).
pub(crate) const DALTON_MEV: f64 = 931.494_102_42;

/// Inverse atomic mass constant $1 / (u c^2)$ in u/MeV (CODATA 2018/2022).
pub(crate) const MEV_DALTON: f64 = 1.0 / DALTON_MEV;

/// Exact SI 2019 / CODATA 2022 Avogadro constant $N_A$ in $\text{mol}^{-1}$.
pub(crate) const AVOGADRO: f64 = 6.022_140_76e23;

/// `u64::MAX` as `f64` for fixed-point branching ratio decoding.
pub(crate) const FLOAT_64: f64 = 18_446_744_073_709_552_000.0;
