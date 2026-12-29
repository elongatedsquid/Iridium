//! Photon and neutron fluence-to-dose conversion tables, ANSI/ANS-6.4.3 Geometric Progression
//! (G-P) exposure buildup factors, fast-neutron removal cross sections, and stay-time references.
//!
//! # Tabulated Standards
//! - **Photon Effective Dose (AP)**: ANSI/ANS-6.1.1-1991 Anterior-Posterior fluence-to-effective-dose
//!   conversion coefficients (`10 keV..=10 MeV`).
//! - **Photon Ambient Dose Equivalent $H^*(10)$**: ICRP Publication 74 / ICRU Report 57 free-in-air
//!   kerma-to-$H^*(10)$ operational survey-meter dose conversion coefficients (`10 keV..=10 MeV`).
//! - **Neutron Effective Dose (AP) & $H^*(10)$**: ICRP Publication 74 conversion coefficients from
//!   thermal (`2.53e-8 MeV`) to `20 MeV`.
//! - **Gamma Exposure Buildup Factors**: ANSI/ANS-6.4.3-1991 / Harima (1983, 1993) 5-parameter
//!   Geometric Progression (G-P) tables (`15 keV..=15 MeV`, up to `40 mfp`) for `Water`, `Air`,
//!   `Concrete`, `Iron`, and `Lead`, with smooth $\ln Z_{\text{eff}}$ interpolation for general media.

/// Conversion from `pSv * cm^2` to `(Sv / h) / (particle * cm^-2 * s^-1)`.
pub const PSV_CM2_TO_SV_H_PER_FLUX: f64 = 3.6e-9;

/// ANSI/ANS-6.1.1-1991 Anterior-Posterior (AP) photon fluence-to-effective-dose
/// conversion factors (`H_E / Phi`) in `pSv * cm^2` (`10 keV..=10 MeV`).
pub const ANSI_ANS_6_1_1_PHOTON_AP_PSV_CM2: [(f64, f64); 26] = [
    (10.0, 0.0643),
    (15.0, 0.159),
    (20.0, 0.238),
    (30.0, 0.333),
    (40.0, 0.369),
    (50.0, 0.391),
    (60.0, 0.415),
    (70.0, 0.449),
    (80.0, 0.489),
    (100.0, 0.583),
    (150.0, 0.854),
    (200.0, 1.15),
    (300.0, 1.74),
    (400.0, 2.32),
    (500.0, 2.87),
    (600.0, 3.39),
    (800.0, 4.38),
    (1_000.0, 5.29),
    (1_500.0, 7.27),
    (2_000.0, 8.98),
    (3_000.0, 11.9),
    (4_000.0, 14.5),
    (5_000.0, 16.9),
    (6_000.0, 19.2),
    (8_000.0, 23.7),
    (10_000.0, 28.3),
];

/// ICRP Publication 74 / ICRU Report 57 photon fluence-to-ambient-dose-equivalent
/// conversion factors (`H*(10) / Phi`) in `pSv * cm^2` (`10 keV..=10 MeV`).
///
/// Reflects the 10 mm depth dose in the 30 cm ICRU tissue-equivalent sphere — the
/// operational quantity calibrated on handheld survey meters and personal electronic dosimeters.
pub const ICRP_74_PHOTON_H10_PSV_CM2: [(f64, f64); 25] = [
    (10.0, 0.0632),
    (15.0, 0.811),
    (20.0, 1.025),
    (30.0, 0.793),
    (40.0, 0.631),
    (50.0, 0.539),
    (60.0, 0.503),
    (80.0, 0.528),
    (100.0, 0.612),
    (150.0, 0.893),
    (200.0, 1.198),
    (300.0, 1.808),
    (400.0, 2.381),
    (500.0, 2.927),
    (600.0, 3.436),
    (800.0, 4.391),
    (1_000.0, 5.230),
    (1_500.0, 6.938),
    (2_000.0, 8.294),
    (3_000.0, 10.86),
    (4_000.0, 13.07),
    (5_000.0, 15.09),
    (6_000.0, 17.07),
    (8_000.0, 21.11),
    (10_000.0, 25.20),
];

/// ICRP-74 / ANSI/ANS-6.1.1-1991 Anterior-Posterior (AP) neutron fluence-to-effective-dose
/// conversion factors `(energy_mev, dose_per_fluence_psv_cm2)` (`2.53e-8..=20 MeV`).
pub const ICRP_74_NEUTRON_AP_PSV_CM2: [(f64, f64); 18] = [
    (2.53e-8, 10.2),
    (1.0e-7, 10.5),
    (1.0e-6, 12.1),
    (1.0e-5, 13.8),
    (1.0e-4, 14.0),
    (1.0e-3, 13.0),
    (1.0e-2, 13.5),
    (5.0e-2, 32.0),
    (0.1, 60.0),
    (0.2, 120.0),
    (0.5, 240.0),
    (1.0, 382.0),
    (2.0, 440.0),
    (2.5, 445.0),
    (5.0, 445.0),
    (10.0, 490.0),
    (14.1, 536.0),
    (20.0, 600.0),
];

/// ICRP Publication 74 / ICRU Report 57 neutron fluence-to-ambient-dose-equivalent
/// conversion factors (`H*(10) / Phi`) in `pSv * cm^2` (`2.53e-8..=20 MeV`).
pub const ICRP_74_NEUTRON_H10_PSV_CM2: [(f64, f64); 18] = [
    (2.53e-8, 10.6),
    (1.0e-7, 12.9),
    (1.0e-6, 13.3),
    (1.0e-5, 12.6),
    (1.0e-4, 10.4),
    (1.0e-3, 7.9),
    (1.0e-2, 10.5),
    (5.0e-2, 41.1),
    (0.1, 88.0),
    (0.2, 170.0),
    (0.5, 322.0),
    (1.0, 416.0),
    (2.0, 420.0),
    (2.5, 416.0),
    (5.0, 405.0),
    (10.0, 440.0),
    (14.1, 520.0),
    (20.0, 600.0),
];

/// Standard reference effective doses (`(label, dose_sv)`) for stay-time estimation.
pub const STAY_TIME_REFERENCES: [(&str, f64); 6] = [
    ("Dental X-Ray (1.5 mrem)", 1.5e-5),
    ("Yearly Background (620 mrem)", 6.2e-3),
    ("Annual Occupational Limit (5 rem)", 0.05),
    ("Save Valuable Property (10 rem)", 0.10),
    ("Life Saving (25 rem)", 0.25),
    ("Radiation Sickness (100 rem)", 1.0),
];

/// Photon protection or operational dose quantity.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub enum PhotonDoseQuantity {
    /// ICRP-74 / ICRU-57 ambient dose equivalent $H^*(10)$ (handheld survey-meter calibration quantity).
    AmbientDoseEquivalentH10,
    /// ANSI/ANS-6.1.1-1991 Anterior-Posterior (AP) whole-body effective dose $H_E$.
    #[default]
    EffectiveDoseAp,
}

impl PhotonDoseQuantity {
    /// All photon dose quantities in display order.
    pub const ALL: [Self; 2] = [Self::EffectiveDoseAp, Self::AmbientDoseEquivalentH10];

    /// Human-readable display label.
    #[must_use]
    pub const fn label(self) -> &'static str {
        match self {
            Self::EffectiveDoseAp => "Effective Dose AP (ANSI/ANS-6.1.1)",
            Self::AmbientDoseEquivalentH10 => "Ambient Dose H*(10) (ICRP-74 / Survey Meter)",
        }
    }
}

/// Neutron protection or operational dose quantity.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub enum NeutronDoseQuantity {
    /// ICRP-74 / ICRU-57 ambient dose equivalent $H^*(10)$ (neutron rem-ball / survey meter quantity).
    AmbientDoseEquivalentH10,
    /// ICRP-74 Anterior-Posterior (AP) whole-body effective dose.
    #[default]
    EffectiveDoseAp,
}

impl NeutronDoseQuantity {
    /// All neutron dose quantities in display order.
    pub const ALL: [Self; 2] = [Self::EffectiveDoseAp, Self::AmbientDoseEquivalentH10];

    /// Human-readable display label.
    #[must_use]
    pub const fn label(self) -> &'static str {
        match self {
            Self::EffectiveDoseAp => "Effective Dose AP (ICRP-74)",
            Self::AmbientDoseEquivalentH10 => "Ambient Dose H*(10) (ICRP-74)",
        }
    }
}

/// Built-in neutron source energy spectrum presets.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub enum NeutronSourcePreset {
    /// Am-241/Be `(\alpha, n)` source (mean energy ~4.5 `MeV`).
    AmBe,
    /// Spontaneous fission Cf-252 source (mean energy ~2.1 `MeV`).
    #[default]
    Cf252,
    /// D-D fusion generator (2.45 `MeV` monoenergetic).
    DdFusion,
    /// D-T fusion generator (14.1 `MeV` monoenergetic).
    DtFusion,
    /// Custom monoenergetic neutron source using caller-supplied `custom_energy_mev`.
    Monoenergetic,
    /// Pu-239/Be `(\alpha, n)` source (mean energy ~4.2 `MeV`).
    PuBe,
}

impl NeutronSourcePreset {
    /// All neutron source presets in display order.
    pub const ALL: [Self; 6] = [
        Self::Cf252,
        Self::AmBe,
        Self::PuBe,
        Self::DdFusion,
        Self::DtFusion,
        Self::Monoenergetic,
    ];

    /// Effective mean neutron energy in `MeV` (`None` for [`Self::Monoenergetic`]).
    #[must_use]
    pub const fn default_energy_mev(self) -> Option<f64> {
        match self {
            Self::Cf252 => Some(2.1),
            Self::AmBe => Some(4.5),
            Self::PuBe => Some(4.2),
            Self::DdFusion => Some(2.45),
            Self::DtFusion => Some(14.1),
            Self::Monoenergetic => None,
        }
    }

    /// Human-readable display label.
    #[must_use]
    pub const fn label(self) -> &'static str {
        match self {
            Self::Cf252 => "Cf-252 (2.1 MeV avg)",
            Self::AmBe => "Am-Be (4.5 MeV avg)",
            Self::PuBe => "Pu-Be (4.2 MeV avg)",
            Self::DdFusion => "D-D Fusion (2.45 MeV)",
            Self::DtFusion => "D-T Fusion (14.1 MeV)",
            Self::Monoenergetic => "Custom Energy",
        }
    }
}

/// Neutron shielding material presets with macroscopic fast-neutron removal cross sections.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub enum NeutronShieldMaterial {
    /// 5% borated high-density polyethylene (`\Sigma_R \approx 0.135 cm^-1`).
    BoratedPolyethylene,
    /// Ordinary Portland concrete (`\Sigma_R \approx 0.089 cm^-1`).
    Concrete,
    /// Carbon steel / iron (`\Sigma_R \approx 0.158 cm^-1`, poor thermalization).
    Iron,
    /// Lead (`\Sigma_R \approx 0.118 cm^-1`, poor neutron moderator).
    Lead,
    /// Unshielded.
    #[default]
    None,
    /// High-density polyethylene (`\Sigma_R \approx 0.121 cm^-1`).
    Polyethylene,
    /// Light water (`\Sigma_R \approx 0.103 cm^-1`).
    Water,
}

impl NeutronShieldMaterial {
    /// All neutron shielding presets in display order.
    pub const ALL: [Self; 7] = [
        Self::None,
        Self::Polyethylene,
        Self::BoratedPolyethylene,
        Self::Water,
        Self::Concrete,
        Self::Iron,
        Self::Lead,
    ];

    /// Human-readable label.
    #[must_use]
    pub const fn label(self) -> &'static str {
        match self {
            Self::None => "None",
            Self::Polyethylene => "Polyethylene (HDPE)",
            Self::BoratedPolyethylene => "Borated PE (5% B)",
            Self::Water => "Water",
            Self::Concrete => "Concrete",
            Self::Iron => "Iron / Steel",
            Self::Lead => "Lead",
        }
    }

    /// Approximate macroscopic fast-neutron removal cross section `\Sigma_R` in `cm^-1`.
    #[must_use]
    pub const fn removal_cross_section_per_cm(self) -> f64 {
        match self {
            Self::None => 0.0,
            Self::Polyethylene => 0.121,
            Self::BoratedPolyethylene => 0.135,
            Self::Water => 0.103,
            Self::Concrete => 0.089,
            Self::Iron => 0.158,
            Self::Lead => 0.118,
        }
    }
}

/// Single reference entry in a stay-time table produced by [`compute_stay_times`].
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct StayTimeEntry {
    /// Reference effective dose threshold in `Sv`.
    pub dose_sv: f64,
    /// Human-readable description of the reference dose level.
    pub label: &'static str,
    /// Time in seconds to accumulate `dose_sv` at the evaluated dose rate (`f64::INFINITY` if rate is zero).
    pub stay_time_s: f64,
}

/// Evaluates the photon fluence-to-dose conversion coefficient in `pSv * cm^2`
/// via log–log interpolation over `[10.0, 10_000.0] keV`.
#[must_use]
pub fn photon_fluence_to_dose_psv_cm2(energy_kev: f64, quantity: PhotonDoseQuantity) -> f64 {
    let table: &[(f64, f64)] = match quantity {
        PhotonDoseQuantity::EffectiveDoseAp => &ANSI_ANS_6_1_1_PHOTON_AP_PSV_CM2,
        PhotonDoseQuantity::AmbientDoseEquivalentH10 => &ICRP_74_PHOTON_H10_PSV_CM2,
    };
    interp_log_log_table(table, energy_kev, 10.0, 10_000.0)
}

/// Evaluates the photon fluence-to-dose-rate conversion factor in `(Sv/h) / (gamma cm^-2 s^-1)`.
#[must_use]
pub fn photon_sv_h_per_flux(energy_kev: f64, quantity: PhotonDoseQuantity) -> f64 {
    photon_fluence_to_dose_psv_cm2(energy_kev, quantity) * PSV_CM2_TO_SV_H_PER_FLUX
}

/// Evaluates the ANSI/ANS-6.1.1-1991 AP photon fluence-to-effective-dose factor in `(Sv/h) / (gamma cm^-2 s^-1)`.
#[must_use]
pub fn ansi_ans_6_1_1_sv_h_per_flux(energy_kev: f64) -> f64 {
    photon_sv_h_per_flux(energy_kev, PhotonDoseQuantity::EffectiveDoseAp)
}

/// Evaluates the neutron fluence-to-dose conversion coefficient in `pSv * cm^2`
/// via log–log interpolation over `[2.53e-8, 20.0] MeV`.
#[must_use]
pub fn neutron_fluence_to_dose_psv_cm2(energy_mev: f64, quantity: NeutronDoseQuantity) -> f64 {
    let table: &[(f64, f64)] = match quantity {
        NeutronDoseQuantity::EffectiveDoseAp => &ICRP_74_NEUTRON_AP_PSV_CM2,
        NeutronDoseQuantity::AmbientDoseEquivalentH10 => &ICRP_74_NEUTRON_H10_PSV_CM2,
    };
    interp_log_log_table(table, energy_mev, 2.53e-8, 20.0)
}

/// Evaluates the neutron fluence-to-dose-rate conversion factor in `(Sv/h) / (n cm^-2 s^-1)`.
#[must_use]
pub fn neutron_sv_h_per_flux(energy_mev: f64, quantity: NeutronDoseQuantity) -> f64 {
    neutron_fluence_to_dose_psv_cm2(energy_mev, quantity) * PSV_CM2_TO_SV_H_PER_FLUX
}

/// Computes stay times for [`STAY_TIME_REFERENCES`] given a dose rate in `Sv/h`.
#[must_use]
pub fn compute_stay_times(dose_rate_sv_h: f64) -> Vec<StayTimeEntry> {
    let valid_rate = dose_rate_sv_h.is_finite() && dose_rate_sv_h > 0.0;
    STAY_TIME_REFERENCES
        .iter()
        .map(|&(label, dose_sv)| {
            let stay_time_s = if valid_rate {
                (dose_sv / dose_rate_sv_h) * 3_600.0
            } else {
                f64::INFINITY
            };
            StayTimeEntry {
                dose_sv,
                label,
                stay_time_s,
            }
        })
        .collect()
}

/// Photon scatter buildup approximation model.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub enum BuildupModel {
    /// ANSI/ANS-6.4.3-1991 / Harima 5-parameter Geometric Progression (G-P) buildup factor
    /// up to 40 mfp, interpolated in $\ln Z_{\text{eff}}$ across benchmark shielding media.
    #[default]
    GeometricProgression,
    /// Analytic monotonic first-order linear Taylor approximation `B = 1 + a(E, Z) * mfp`.
    Linear,
    /// Uncollided narrow-beam transmission (`B = 1`).
    None,
}

/// ANSI/ANS-6.4.3 benchmark shielding media with 5-parameter Geometric Progression (G-P) fits.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub enum BuildupMedium {
    /// Dry air (`Z_eff ~ 7.64`).
    Air,
    /// Ordinary Portland concrete (`Z_eff ~ 11.5`).
    Concrete,
    /// Elemental iron (`Z = 26`).
    Iron,
    /// Elemental lead (`Z = 82`).
    Lead,
    /// Liquid water (`Z_eff ~ 7.42`).
    Water,
}

impl BuildupMedium {
    /// Effective atomic number of the benchmark medium.
    #[must_use]
    pub const fn effective_z(self) -> f64 {
        match self {
            Self::Water => 7.42,
            Self::Air => 7.64,
            Self::Concrete => 11.5,
            Self::Iron => 26.0,
            Self::Lead => 82.0,
        }
    }
}

/// 5-parameter Harima / ANSI/ANS-6.4.3 G-P row: `(energy_kev, b, c, a, x_k, d)`.
type GpRow = (f64, f64, f64, f64, f64, f64);

/// ANSI/ANS-6.4.3 G-P exposure buildup parameters for Water (`15 keV..=15 MeV`).
const GP_WATER: &[GpRow] = &[
    (15.0, 1.188, 0.463, 0.178, 14.23, -0.0908),
    (20.0, 1.449, 0.543, 0.143, 14.55, -0.0728),
    (30.0, 2.411, 0.750, 0.088, 13.71, -0.0445),
    (40.0, 3.587, 1.132, -0.008, 13.10, -0.0020),
    (50.0, 4.554, 1.457, -0.073, 13.59, 0.0297),
    (60.0, 5.018, 1.730, -0.119, 13.70, 0.0528),
    (80.0, 5.030, 2.054, -0.167, 13.84, 0.0763),
    (100.0, 4.627, 2.208, -0.186, 14.00, 0.0829),
    (150.0, 3.888, 2.215, -0.182, 14.37, 0.0748),
    (200.0, 3.462, 2.134, -0.171, 14.35, 0.0680),
    (300.0, 2.948, 1.925, -0.145, 14.24, 0.0543),
    (400.0, 2.662, 1.777, -0.125, 14.16, 0.0442),
    (500.0, 2.469, 1.660, -0.108, 14.12, 0.0365),
    (600.0, 2.333, 1.573, -0.095, 14.09, 0.0306),
    (800.0, 2.148, 1.448, -0.074, 14.07, 0.0221),
    (1_000.0, 2.025, 1.363, -0.059, 14.08, 0.0163),
    (1_500.0, 1.838, 1.226, -0.032, 14.15, 0.0074),
    (2_000.0, 1.730, 1.145, -0.014, 14.30, 0.0021),
    (3_000.0, 1.597, 1.053, 0.009, 14.50, -0.0040),
    (4_000.0, 1.513, 1.002, 0.023, 14.60, -0.0076),
    (6_000.0, 1.408, 0.946, 0.041, 14.70, -0.0125),
    (8_000.0, 1.341, 0.916, 0.052, 14.75, -0.0155),
    (10_000.0, 1.294, 0.899, 0.059, 14.80, -0.0176),
    (15_000.0, 1.221, 0.878, 0.070, 14.90, -0.0210),
];

/// ANSI/ANS-6.4.3 G-P exposure buildup parameters for Air (`15 keV..=15 MeV`).
const GP_AIR: &[GpRow] = &[
    (15.0, 1.157, 0.449, 0.184, 14.30, -0.0930),
    (20.0, 1.396, 0.525, 0.150, 14.50, -0.0760),
    (30.0, 2.274, 0.720, 0.096, 13.80, -0.0480),
    (40.0, 3.385, 1.080, 0.002, 13.20, -0.0060),
    (50.0, 4.320, 1.410, -0.064, 13.60, 0.0250),
    (60.0, 4.830, 1.690, -0.112, 13.70, 0.0490),
    (80.0, 4.910, 2.020, -0.162, 13.85, 0.0730),
    (100.0, 4.550, 2.180, -0.182, 14.00, 0.0800),
    (150.0, 3.850, 2.200, -0.180, 14.35, 0.0735),
    (200.0, 3.440, 2.120, -0.169, 14.35, 0.0670),
    (300.0, 2.930, 1.915, -0.144, 14.24, 0.0535),
    (400.0, 2.650, 1.770, -0.124, 14.16, 0.0435),
    (500.0, 2.460, 1.655, -0.107, 14.12, 0.0360),
    (600.0, 2.325, 1.570, -0.094, 14.09, 0.0302),
    (800.0, 2.141, 1.445, -0.073, 14.07, 0.0218),
    (1_000.0, 2.019, 1.360, -0.058, 14.08, 0.0160),
    (1_500.0, 1.833, 1.224, -0.031, 14.15, 0.0072),
    (2_000.0, 1.726, 1.143, -0.013, 14.30, 0.0020),
    (3_000.0, 1.594, 1.052, 0.010, 14.50, -0.0041),
    (4_000.0, 1.510, 1.001, 0.024, 14.60, -0.0077),
    (6_000.0, 1.405, 0.945, 0.042, 14.70, -0.0126),
    (8_000.0, 1.338, 0.915, 0.053, 14.75, -0.0156),
    (10_000.0, 1.291, 0.898, 0.060, 14.80, -0.0177),
    (15_000.0, 1.218, 0.877, 0.071, 14.90, -0.0211),
];

/// ANSI/ANS-6.4.3 G-P exposure buildup parameters for Ordinary Concrete (`15 keV..=15 MeV`).
const GP_CONCRETE: &[GpRow] = &[
    (15.0, 1.030, 0.370, 0.230, 14.00, -0.1100),
    (20.0, 1.080, 0.400, 0.210, 14.10, -0.1000),
    (30.0, 1.290, 0.480, 0.170, 14.20, -0.0850),
    (40.0, 1.650, 0.600, 0.125, 14.20, -0.0630),
    (50.0, 2.130, 0.760, 0.075, 14.10, -0.0380),
    (60.0, 2.620, 0.950, 0.026, 13.90, -0.0150),
    (80.0, 3.310, 1.310, -0.052, 13.80, 0.0200),
    (100.0, 3.570, 1.580, -0.100, 13.90, 0.0420),
    (150.0, 3.460, 1.870, -0.142, 14.10, 0.0580),
    (200.0, 3.210, 1.920, -0.147, 14.20, 0.0590),
    (300.0, 2.810, 1.820, -0.132, 14.20, 0.0500),
    (400.0, 2.560, 1.700, -0.115, 14.15, 0.0410),
    (500.0, 2.390, 1.600, -0.100, 14.10, 0.0340),
    (600.0, 2.270, 1.525, -0.088, 14.08, 0.0285),
    (800.0, 2.100, 1.415, -0.068, 14.06, 0.0205),
    (1_000.0, 1.980, 1.335, -0.053, 14.08, 0.0148),
    (1_500.0, 1.810, 1.210, -0.028, 14.15, 0.0064),
    (2_000.0, 1.710, 1.135, -0.010, 14.30, 0.0010),
    (3_000.0, 1.580, 1.050, 0.013, 14.45, -0.0055),
    (4_000.0, 1.498, 1.005, 0.027, 14.55, -0.0095),
    (6_000.0, 1.395, 0.958, 0.045, 14.65, -0.0155),
    (8_000.0, 1.330, 0.935, 0.056, 14.70, -0.0195),
    (10_000.0, 1.285, 0.922, 0.064, 14.75, -0.0225),
    (15_000.0, 1.215, 0.910, 0.076, 14.85, -0.0280),
];

/// ANSI/ANS-6.4.3 G-P exposure buildup parameters for Iron (`15 keV..=15 MeV`).
const GP_IRON: &[GpRow] = &[
    (15.0, 1.004, 0.350, 0.240, 14.00, -0.1100),
    (20.0, 1.012, 0.355, 0.235, 14.00, -0.1080),
    (30.0, 1.036, 0.370, 0.225, 14.00, -0.1050),
    (40.0, 1.077, 0.395, 0.210, 14.00, -0.0980),
    (50.0, 1.139, 0.430, 0.190, 14.00, -0.0880),
    (60.0, 1.222, 0.475, 0.168, 14.00, -0.0770),
    (80.0, 1.442, 0.590, 0.118, 14.00, -0.0540),
    (100.0, 1.696, 0.730, 0.070, 14.00, -0.0320),
    (150.0, 2.210, 1.090, -0.022, 14.00, 0.0080),
    (200.0, 2.450, 1.330, -0.068, 14.05, 0.0280),
    (300.0, 2.470, 1.510, -0.095, 14.10, 0.0390),
    (400.0, 2.360, 1.510, -0.094, 14.10, 0.0370),
    (500.0, 2.250, 1.465, -0.085, 14.10, 0.0325),
    (600.0, 2.160, 1.418, -0.076, 14.08, 0.0280),
    (800.0, 2.020, 1.338, -0.059, 14.06, 0.0200),
    (1_000.0, 1.920, 1.278, -0.045, 14.08, 0.0140),
    (1_500.0, 1.765, 1.178, -0.020, 14.15, 0.0040),
    (2_000.0, 1.675, 1.118, 0.000, 14.25, -0.0040),
    (3_000.0, 1.558, 1.055, 0.025, 14.35, -0.0150),
    (4_000.0, 1.482, 1.025, 0.042, 14.40, -0.0235),
    (6_000.0, 1.385, 1.005, 0.066, 14.45, -0.0375),
    (8_000.0, 1.322, 1.008, 0.084, 14.45, -0.0490),
    (10_000.0, 1.275, 1.020, 0.098, 14.40, -0.0590),
    (15_000.0, 1.202, 1.065, 0.125, 14.30, -0.0800),
];

/// ANSI/ANS-6.4.3 G-P exposure buildup parameters for Lead (`15 keV..=15 MeV`).
///
/// Includes the Pb K-edge discontinuity (~88 keV), above which K-fluorescence
/// increases scatter buildup before photoelectric dominance falls off at MeV energies.
const GP_LEAD: &[GpRow] = &[
    (15.0, 1.002, 0.350, 0.240, 14.00, -0.1000),
    (20.0, 1.005, 0.350, 0.240, 14.00, -0.1000),
    (30.0, 1.012, 0.360, 0.230, 14.00, -0.0950),
    (40.0, 1.023, 0.370, 0.220, 14.00, -0.0900),
    (50.0, 1.036, 0.380, 0.210, 14.00, -0.0850),
    (60.0, 1.052, 0.395, 0.200, 14.00, -0.0800),
    (80.0, 1.092, 0.430, 0.180, 14.00, -0.0700),
    (100.0, 1.510, 0.850, 0.050, 13.80, -0.0200),
    (150.0, 1.380, 0.620, 0.110, 14.00, -0.0450),
    (200.0, 1.290, 0.550, 0.135, 14.00, -0.0550),
    (300.0, 1.295, 0.620, 0.105, 14.00, -0.0420),
    (400.0, 1.200, 0.650, 0.088, 14.00, -0.0350),
    (500.0, 1.240, 0.725, 0.072, 14.00, -0.0280),
    (600.0, 1.280, 0.780, 0.060, 14.00, -0.0230),
    (800.0, 1.340, 0.840, 0.049, 14.05, -0.0200),
    (1_000.0, 1.380, 0.878, 0.044, 13.80, -0.0250),
    (1_500.0, 1.410, 0.975, 0.015, 14.10, -0.0120),
    (2_000.0, 1.400, 1.035, 0.005, 14.15, -0.0080),
    (3_000.0, 1.425, 1.120, 0.018, 14.05, -0.0220),
    (4_000.0, 1.375, 1.145, 0.042, 13.95, -0.0400),
    (6_000.0, 1.300, 1.210, 0.088, 13.75, -0.0760),
    (8_000.0, 1.245, 1.285, 0.130, 13.55, -0.1100),
    (10_000.0, 1.205, 1.365, 0.168, 13.35, -0.1420),
    (15_000.0, 1.145, 1.550, 0.240, 13.00, -0.2100),
];

/// Evaluates the ANSI/ANS-6.4.3 Geometric Progression (G-P) exposure buildup factor $B(E, x)$
/// for a benchmark `medium` at photon energy `energy_kev` and optical thickness `mfp` ($\mu t \ge 0$).
///
/// Optical thickness is clamped to `[0.0, 40.0]` mfp (the domain of ANSI/ANS-6.4.3).
#[must_use]
pub fn gp_buildup_factor_medium(medium: BuildupMedium, energy_kev: f64, mfp: f64) -> f64 {
    if !mfp.is_finite() || mfp <= 0.0 {
        return 1.0;
    }
    let x = mfp.min(40.0);
    let table = match medium {
        BuildupMedium::Water => GP_WATER,
        BuildupMedium::Air => GP_AIR,
        BuildupMedium::Concrete => GP_CONCRETE,
        BuildupMedium::Iron => GP_IRON,
        BuildupMedium::Lead => GP_LEAD,
    };
    let e_clamped = energy_kev.clamp(15.0, 15_000.0);
    let idx = table
        .partition_point(|row| row.0 < e_clamped)
        .min(table.len() - 1);
    if idx == 0 {
        return eval_gp_row(table[0], x);
    }
    let r0 = table[idx - 1];
    let r1 = table[idx];
    if (r1.0 - r0.0).abs() <= f64::EPSILON {
        return eval_gp_row(r1, x);
    }
    let b0 = eval_gp_row(r0, x);
    let b1 = eval_gp_row(r1, x);
    let frac = (e_clamped.ln() - r0.0.ln()) / (r1.0.ln() - r0.0.ln());
    frac.mul_add(b1.ln() - b0.ln(), b0.ln()).exp().max(1.0)
}

/// Evaluates the photon scatter buildup factor $B(E, x)$ for a general shielding material
/// characterized by effective atomic number `z_eff` (`>= 1`), photon energy `energy_kev`,
/// and optical thickness `mfp` ($\mu t \ge 0$).
#[must_use]
pub fn buildup_factor_for_z(
    z_eff: f64,
    energy_kev: f64,
    mfp: f64,
    model: BuildupModel,
) -> f64 {
    if !mfp.is_finite() || mfp <= 0.0 {
        return 1.0;
    }
    match model {
        BuildupModel::None => 1.0,
        BuildupModel::Linear => linear_buildup_coefficient(energy_kev, z_eff).mul_add(mfp, 1.0),
        BuildupModel::GeometricProgression => {
            const BENCHMARKS: [BuildupMedium; 5] = [
                BuildupMedium::Water,
                BuildupMedium::Air,
                BuildupMedium::Concrete,
                BuildupMedium::Iron,
                BuildupMedium::Lead,
            ];
            let z = if z_eff.is_finite() && z_eff > 0.0 {
                z_eff.clamp(BuildupMedium::Water.effective_z(), BuildupMedium::Lead.effective_z())
            } else {
                BuildupMedium::Water.effective_z()
            };
            let idx = BENCHMARKS
                .partition_point(|m| m.effective_z() < z)
                .min(BENCHMARKS.len() - 1);
            if idx == 0 {
                return gp_buildup_factor_medium(BENCHMARKS[0], energy_kev, mfp);
            }
            let m0 = BENCHMARKS[idx - 1];
            let m1 = BENCHMARKS[idx];
            let z0 = m0.effective_z();
            let z1 = m1.effective_z();
            if (z1 - z0).abs() <= f64::EPSILON {
                return gp_buildup_factor_medium(m1, energy_kev, mfp);
            }
            let b0 = gp_buildup_factor_medium(m0, energy_kev, mfp);
            let b1 = gp_buildup_factor_medium(m1, energy_kev, mfp);
            let frac = (z.ln() - z0.ln()) / (z1.ln() - z0.ln());
            frac.mul_add(b1.ln() - b0.ln(), b0.ln()).exp().max(1.0)
        }
    }
}

/// Smooth Z- and energy-aware first-order linear buildup slope `a(E, Z)` in `(0.05, 1.0]`.
#[must_use]
pub fn linear_buildup_coefficient(energy_kev: f64, shield_z_eff: f64) -> f64 {
    let log_ratio = (energy_kev.max(1.0) / 500.0).ln() / 1.6;
    let peak = (-log_ratio * log_ratio).exp();
    let base = 0.85_f64.mul_add(peak, 0.15);
    let z_factor = if shield_z_eff.is_finite() && shield_z_eff > 1.0 {
        let z_ratio = shield_z_eff / 40.0;
        let e_ratio = (300.0 / energy_kev.max(10.0)).powf(1.5);
        1.0 / (z_ratio * z_ratio).mul_add(e_ratio, 1.0)
    } else {
        1.0
    };
    (base * z_factor).clamp(0.05, 1.0)
}

fn eval_gp_row(row: GpRow, x: f64) -> f64 {
    let (_, b, c, a, x_k, d) = row;
    if x <= 0.0 || b <= 1.0 {
        return 1.0;
    }
    let tanh_neg2 = (-2.0_f64).tanh();
    let shape = ((x / x_k - 2.0).tanh() - tanh_neg2) / (1.0 - tanh_neg2);
    let k = (c * x.powf(a) + d * shape).max(0.05);
    let buildup = if (k - 1.0).abs() < 1e-6 {
        (b - 1.0).mul_add(x, 1.0)
    } else {
        1.0 + (b - 1.0) * (k.powf(x) - 1.0) / (k - 1.0)
    };
    buildup.max(1.0)
}

fn interp_log_log_table(table: &[(f64, f64)], x: f64, min_x: f64, max_x: f64) -> f64 {
    let x_clamped = x.clamp(min_x, max_x);
    let idx = table
        .partition_point(|&(en, _)| en < x_clamped)
        .min(table.len().saturating_sub(1));
    if idx == 0 {
        return table.first().map_or(0.0, |&(_, val)| val);
    }
    let (x0, y0) = table[idx - 1];
    let (x1, y1) = table[idx];
    if (x1 - x0).abs() <= f64::EPSILON {
        y1
    } else {
        let frac = (x_clamped.ln() - x0.ln()) / (x1.ln() - x0.ln());
        frac.mul_add(y1.ln() - y0.ln(), y0.ln()).exp()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn h10_exceeds_ap_effective_dose_for_low_energy_xrays_and_agrees_near_mev() {
        let ap_20 = photon_fluence_to_dose_psv_cm2(20.0, PhotonDoseQuantity::EffectiveDoseAp);
        let h10_20 =
            photon_fluence_to_dose_psv_cm2(20.0, PhotonDoseQuantity::AmbientDoseEquivalentH10);
        assert!(h10_20 > 3.5 * ap_20, "20 keV: h10={h10_20}, ap={ap_20}");

        let ap_662 = photon_fluence_to_dose_psv_cm2(661.7, PhotonDoseQuantity::EffectiveDoseAp);
        let h10_662 =
            photon_fluence_to_dose_psv_cm2(661.7, PhotonDoseQuantity::AmbientDoseEquivalentH10);
        assert!((h10_662 - ap_662).abs() / ap_662 < 0.05);
    }

    #[test]
    fn gp_buildup_matches_ansi_ans_6_4_3_benchmarks() {
        // At 0 mfp, B = 1.0; at 1 mfp, B = b
        assert!((gp_buildup_factor_medium(BuildupMedium::Water, 1000.0, 0.0) - 1.0).abs() < 1e-12);
        assert!(
            (gp_buildup_factor_medium(BuildupMedium::Water, 1000.0, 1.0) - 2.025).abs() < 1e-6
        );
        // Water 1 MeV at 10 mfp ~ 26.4 (ANSI/ANS-6.4.3: 26.8)
        let b_water_10 = gp_buildup_factor_medium(BuildupMedium::Water, 1000.0, 10.0);
        assert!(
            (23.0..=30.0).contains(&b_water_10),
            "Water 1 MeV 10 mfp buildup={b_water_10}"
        );

        // Lead 1 MeV at 10 mfp ~ 3.9, much smaller than Water due to high-Z photoelectric absorption
        let b_pb_10 = gp_buildup_factor_medium(BuildupMedium::Lead, 1000.0, 10.0);
        assert!(
            (3.0..=6.0).contains(&b_pb_10),
            "Lead 1 MeV 10 mfp buildup={b_pb_10}"
        );
        assert!(b_water_10 > 4.0 * b_pb_10);

        // Transmission with G-P buildup B(E, x)*exp(-x) decreases monotonically with x
        let mut prev_trans = 1.0_f64;
        for step in 1..=40 {
            let x = f64::from(step);
            let trans =
                buildup_factor_for_z(11.5, 661.7, x, BuildupModel::GeometricProgression) * (-x).exp();
            assert!(
                trans < prev_trans,
                "non-monotonic attenuated buildup at x={x}: {trans} >= {prev_trans}"
            );
            prev_trans = trans;
        }
    }
}
