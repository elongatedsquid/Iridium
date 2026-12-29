//! Prompt nuclear reaction gamma-ray library (`(n,γ)`, `(n,n')`, `(α,n)`, `(α,p)`, `(n,α)`)
//! and evaluated spontaneous-fission neutron multiplicity / Watt spectrum constants.
//!
//! # Data Sources
//! - **Prompt & Inelastic Reaction Gammas**: IAEA Prompt Gamma Activation Analysis database
//!   (*Database of Prompt Gamma Rays from Slow Neutron Capture for Elemental Analysis*,
//!   IAEA STI/PUB/1263, 2007) and ENDF/B-VIII.0 reaction/inelastic level evaluations.
//! - **Spontaneous Fission Neutron Constants**: ENDF/B-VIII.0 standards (Carlson et al.,
//!   *Nucl. Data Sheets* 148, 2018), Holden & Zucker (*Nucl. Sci. Eng.*), and Mannhart / Watt
//!   prompt fission neutron spectrum parameterizations.

use crate::constant::ELECTRON_REST_MASS_KEV;
use crate::nuclide_id::NuclideId;

/// Classification of a prompt nuclear reaction or annihilation gamma source.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub enum ReactionKind {
    /// Alpha-induced inelastic scattering `(α,α'γ)`.
    AlphaInelastic,
    /// Alpha-neutron reaction `(α,nγ)`.
    AlphaN,
    /// Alpha-proton reaction `(α,pγ)`.
    AlphaP,
    /// Electron-positron annihilation radiation (`510.999 keV`).
    Annihilation,
    /// Neutron-alpha reaction `(n,αγ)`.
    NAlpha,
    /// Thermal/epithermal neutron radiative capture `(n,γ)`.
    NGamma,
    /// Fast-neutron inelastic scattering `(n,n'γ)`.
    NInelastic,
}

impl ReactionKind {
    /// Concise human-readable reaction notation.
    #[must_use]
    pub const fn label(self) -> &'static str {
        match self {
            Self::AlphaN => "(α,n)",
            Self::NAlpha => "(n,α)",
            Self::AlphaP => "(α,p)",
            Self::NGamma => "(n,γ)",
            Self::NInelastic => "(n,n')",
            Self::AlphaInelastic => "(α,α')",
            Self::Annihilation => "Annihilation",
        }
    }
}

/// Single reaction gamma-ray line with energy (`keV`) and relative intensity.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct ReactionLine {
    /// Photon energy in `keV`.
    pub energy_kev: f64,
    /// Relative line intensity normalized to the strongest line (`<= 1.0`).
    pub relative_intensity: f64,
}

const fn line(energy_kev: f64, relative_intensity: f64) -> ReactionLine {
    ReactionLine {
        energy_kev,
        relative_intensity,
    }
}

/// Embedded nuclear reaction gamma-ray signature entry.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ReactionEntry {
    /// Short analyst-facing context description.
    pub description: &'static str,
    /// Stable unique identifier (e.g. `"rxn:be9_alpha_n"`).
    pub id: &'static str,
    /// Reaction mechanism classification.
    pub kind: ReactionKind,
    /// Characteristic photon lines ordered by importance or energy.
    pub lines: &'static [ReactionLine],
    /// Human-readable display label (e.g. `"Be-9(α,n)C-12"`).
    pub name: &'static str,
    /// Target nucleus or material symbol (e.g. `"Be-9"`).
    pub target: &'static str,
}

const BE9_ALPHA_N_LINES: &[ReactionLine] = &[line(4438.9, 1.0)];
const B10_N_ALPHA_LINES: &[ReactionLine] = &[line(477.6, 1.0)];
const H1_N_GAMMA_LINES: &[ReactionLine] = &[line(2223.25, 1.0)];
const FE56_N_GAMMA_LINES: &[ReactionLine] = &[
    line(7631.2, 1.0),
    line(7645.6, 0.87),
    line(5920.4, 0.31),
    line(6018.5, 0.30),
    line(1725.3, 0.29),
    line(352.4, 0.25),
    line(4218.2, 0.17),
    line(9297.8, 0.04),
];
const FE56_N_INELASTIC_LINES: &[ReactionLine] = &[
    line(846.8, 1.0),
    line(1238.3, 0.21),
    line(1810.7, 0.14),
    line(2113.1, 0.08),
];
const GE72_N_INELASTIC_LINES: &[ReactionLine] = &[line(691.4, 1.0), line(834.0, 0.65)];
const GE74_N_INELASTIC_LINES: &[ReactionLine] = &[line(595.9, 1.0), line(608.4, 0.22)];
const GE_N_GAMMA_LINES: &[ReactionLine] = &[
    line(595.9, 1.0),
    line(867.9, 0.48),
    line(174.9, 0.18),
    line(1204.2, 0.16),
    line(608.4, 0.15),
];
const CL_N_GAMMA_LINES: &[ReactionLine] = &[
    line(6111.0, 1.0),
    line(1951.1, 0.94),
    line(1164.9, 0.90),
    line(788.4, 0.80),
    line(517.1, 0.64),
    line(6619.6, 0.58),
    line(7414.0, 0.52),
    line(786.3, 0.50),
    line(8578.6, 0.14),
];
const N14_N_GAMMA_LINES: &[ReactionLine] = &[
    line(5269.2, 1.0),
    line(5297.8, 0.71),
    line(5533.4, 0.66),
    line(1884.8, 0.63),
    line(6322.4, 0.62),
    line(4508.7, 0.56),
    line(10_829.1, 0.49),
    line(3677.7, 0.49),
    line(5562.1, 0.36),
    line(7299.0, 0.32),
];
const CD113_N_GAMMA_LINES: &[ReactionLine] = &[
    line(558.5, 1.0),
    line(651.3, 0.19),
    line(1364.2, 0.08),
    line(5824.8, 0.04),
    line(576.0, 0.03),
];
const GD_N_GAMMA_LINES: &[ReactionLine] = &[
    line(181.9, 1.0),
    line(79.5, 0.55),
    line(944.2, 0.43),
    line(89.5, 0.42),
    line(1187.1, 0.38),
    line(199.2, 0.28),
    line(6750.0, 0.14),
];
const PB_N_INELASTIC_LINES: &[ReactionLine] = &[
    line(569.7, 1.0),
    line(803.1, 0.85),
    line(2614.5, 0.45),
    line(897.8, 0.32),
];
const PB_N_GAMMA_LINES: &[ReactionLine] = &[line(7367.8, 1.0), line(6737.9, 0.10)];
const C12_N_INELASTIC_LINES: &[ReactionLine] = &[line(4438.9, 1.0)];
const C12_N_GAMMA_LINES: &[ReactionLine] = &[
    line(4945.3, 1.0),
    line(1261.7, 0.48),
    line(3683.9, 0.46),
];
const O16_N_INELASTIC_LINES: &[ReactionLine] = &[
    line(6129.9, 1.0),
    line(7116.9, 0.25),
    line(6917.1, 0.20),
];
const F19_ALPHA_N_LINES: &[ReactionLine] = &[
    line(1274.5, 1.0),
    line(583.0, 0.45),
    line(891.0, 0.22),
    line(1528.1, 0.18),
    line(2081.0, 0.10),
];
const F19_ALPHA_INELASTIC_LINES: &[ReactionLine] = &[line(197.1, 1.0), line(110.0, 0.55)];
const O18_ALPHA_N_LINES: &[ReactionLine] = &[
    line(350.7, 1.0),
    line(1395.1, 0.30),
    line(1745.6, 0.15),
    line(2438.0, 0.08),
];
const LI7_ALPHA_N_LINES: &[ReactionLine] = &[
    line(718.3, 1.0),
    line(1021.7, 0.22),
    line(1435.8, 0.10),
];
const LI7_ALPHA_INELASTIC_LINES: &[ReactionLine] = &[line(477.6, 1.0)];
const AL27_ALPHA_P_LINES: &[ReactionLine] = &[
    line(2235.3, 1.0),
    line(1263.4, 0.45),
    line(3498.5, 0.20),
];
const AL27_ALPHA_N_LINES: &[ReactionLine] = &[
    line(708.7, 1.0),
    line(677.0, 0.78),
    line(1454.2, 0.42),
    line(2235.3, 0.30),
];
const AL27_ALPHA_INELASTIC_LINES: &[ReactionLine] = &[line(1014.4, 1.0), line(843.8, 0.65)];
const MG_ALPHA_N_LINES: &[ReactionLine] = &[
    line(1808.7, 1.0),
    line(1273.4, 0.62),
    line(1778.9, 0.48),
    line(585.1, 0.35),
];
const NA23_ALPHA_N_LINES: &[ReactionLine] = &[
    line(416.9, 1.0),
    line(1057.8, 0.52),
    line(1808.7, 0.35),
];
const B11_ALPHA_N_LINES: &[ReactionLine] = &[
    line(2312.6, 1.0),
    line(1635.2, 0.25),
    line(5106.0, 0.15),
];
const B10_ALPHA_P_LINES: &[ReactionLine] = &[
    line(3684.5, 1.0),
    line(3853.8, 0.75),
    line(3089.4, 0.30),
];
const NA23_N_GAMMA_LINES: &[ReactionLine] = &[
    line(472.2, 1.0),
    line(869.2, 0.30),
    line(6395.5, 0.28),
    line(2517.8, 0.20),
    line(3981.5, 0.18),
];
const NA23_N_INELASTIC_LINES: &[ReactionLine] = &[
    line(439.99, 1.0),
    line(2076.0, 0.14),
    line(1636.0, 0.11),
];
const I127_N_GAMMA_LINES: &[ReactionLine] = &[
    line(133.6, 1.0),
    line(27.4, 0.60),
    line(156.1, 0.42),
    line(442.9, 0.25),
    line(6759.3, 0.12),
];
const I127_N_INELASTIC_LINES: &[ReactionLine] = &[
    line(57.60, 1.0),
    line(202.86, 0.88),
    line(417.99, 0.48),
    line(374.99, 0.32),
    line(628.6, 0.26),
];
const CS133_N_GAMMA_LINES: &[ReactionLine] = &[
    line(176.4, 1.0),
    line(205.6, 0.68),
    line(307.0, 0.46),
    line(510.7, 0.38),
    line(6704.0, 0.15),
];
const BR_N_GAMMA_LINES: &[ReactionLine] = &[
    line(195.6, 1.0),
    line(271.4, 0.84),
    line(244.2, 0.72),
    line(314.9, 0.60),
    line(512.0, 0.45),
    line(7577.0, 0.18),
    line(6089.0, 0.15),
];
const BR_N_INELASTIC_LINES: &[ReactionLine] = &[
    line(217.1, 1.0),
    line(276.0, 0.86),
    line(261.3, 0.64),
    line(306.5, 0.55),
    line(538.6, 0.40),
];
const LA139_N_GAMMA_LINES: &[ReactionLine] = &[
    line(162.7, 1.0),
    line(272.3, 0.62),
    line(288.3, 0.55),
    line(487.0, 0.45),
    line(1596.2, 0.90),
    line(5098.0, 0.24),
];
const TE_N_GAMMA_LINES: &[ReactionLine] = &[
    line(602.7, 1.0),
    line(720.0, 0.22),
    line(645.8, 0.18),
    line(3338.0, 0.12),
];
const BI209_N_INELASTIC_LINES: &[ReactionLine] = &[
    line(896.3, 1.0),
    line(1608.6, 0.68),
    line(2741.0, 0.28),
];
const SI28_N_GAMMA_LINES: &[ReactionLine] = &[
    line(3539.0, 1.0),
    line(4934.0, 0.94),
    line(2092.9, 0.28),
    line(1273.4, 0.24),
    line(6379.8, 0.18),
];
const SI28_N_INELASTIC_LINES: &[ReactionLine] = &[line(1778.97, 1.0), line(2838.7, 0.08)];
const AL27_N_GAMMA_LINES: &[ReactionLine] = &[
    line(7724.0, 1.0),
    line(1778.9, 0.85),
    line(4133.4, 0.25),
    line(3033.9, 0.22),
    line(2960.0, 0.20),
];
const AL27_N_INELASTIC_LINES: &[ReactionLine] = &[
    line(1014.45, 1.0),
    line(843.76, 0.72),
    line(2211.1, 0.58),
    line(3004.0, 0.22),
];
const CU_N_GAMMA_LINES: &[ReactionLine] = &[
    line(7915.7, 1.0),
    line(278.2, 0.72),
    line(7637.5, 0.52),
    line(159.3, 0.48),
    line(7306.9, 0.28),
    line(606.8, 0.22),
];
const CU_N_INELASTIC_LINES: &[ReactionLine] = &[
    line(962.1, 1.0),
    line(669.6, 0.62),
    line(1115.5, 0.58),
    line(1327.0, 0.35),
    line(1481.8, 0.24),
];
const CA40_N_GAMMA_LINES: &[ReactionLine] = &[
    line(1942.7, 1.0),
    line(6419.9, 0.54),
    line(4418.9, 0.24),
    line(2001.4, 0.23),
];
const K39_N_GAMMA_LINES: &[ReactionLine] = &[
    line(770.3, 1.0),
    line(5380.6, 0.24),
    line(5696.4, 0.19),
    line(2073.5, 0.18),
    line(7769.6, 0.17),
];
const TI48_N_GAMMA_LINES: &[ReactionLine] = &[
    line(1381.7, 1.0),
    line(6760.1, 0.68),
    line(6418.4, 0.45),
    line(341.7, 0.38),
];
const CR_N_GAMMA_LINES: &[ReactionLine] = &[
    line(8884.8, 1.0),
    line(834.8, 0.85),
    line(7938.6, 0.64),
    line(8484.1, 0.34),
    line(749.1, 0.28),
];
const NI58_N_GAMMA_LINES: &[ReactionLine] = &[
    line(8998.4, 1.0),
    line(464.9, 0.54),
    line(8533.6, 0.46),
    line(8779.7, 0.16),
];
const S32_N_GAMMA_LINES: &[ReactionLine] = &[
    line(841.1, 1.0),
    line(5420.6, 0.90),
    line(2379.7, 0.61),
    line(3220.6, 0.41),
];
const HG199_N_GAMMA_LINES: &[ReactionLine] = &[
    line(368.1, 1.0),
    line(1693.3, 0.28),
    line(5967.0, 0.27),
    line(4739.4, 0.15),
    line(1570.3, 0.14),
];
const ANNIHILATION_LINES: &[ReactionLine] = &[line(ELECTRON_REST_MASS_KEV, 1.0)];

const BUILTIN_REACTIONS: &[ReactionEntry] = &[
    ReactionEntry {
        id: "rxn:be9_alpha_n",
        name: "Be-9(α,n)C-12",
        kind: ReactionKind::AlphaN,
        target: "Be-9",
        description: "Doppler-broadened 4439 keV gamma from AmBe/PuBe/RaBe neutron sources.",
        lines: BE9_ALPHA_N_LINES,
    },
    ReactionEntry {
        id: "rxn:b10_n_alpha",
        name: "B-10(n,α)Li-7",
        kind: ReactionKind::NAlpha,
        target: "B-10",
        description: "Doppler-broadened 477.6 keV line from thermal neutron capture in borated shielding.",
        lines: B10_N_ALPHA_LINES,
    },
    ReactionEntry {
        id: "rxn:h1_n_gamma",
        name: "H-1(n,γ)H-2",
        kind: ReactionKind::NGamma,
        target: "H-1",
        description: "Sharp 2223.25 keV deuteron binding gamma from thermal neutron capture in water/polyethylene.",
        lines: H1_N_GAMMA_LINES,
    },
    ReactionEntry {
        id: "rxn:fe56_n_gamma",
        name: "Fe-56(n,γ)Fe-57",
        kind: ReactionKind::NGamma,
        target: "Fe-56",
        description: "High-energy thermal capture doublet (7631/7646 keV) in steel structures and shields.",
        lines: FE56_N_GAMMA_LINES,
    },
    ReactionEntry {
        id: "rxn:fe56_n_inelastic",
        name: "Fe-56(n,n')Fe-56",
        kind: ReactionKind::NInelastic,
        target: "Fe-56",
        description: "Fast-neutron inelastic scattering in steel, dominated by the 846.8 keV line.",
        lines: FE56_N_INELASTIC_LINES,
    },
    ReactionEntry {
        id: "rxn:ge72_n_inelastic",
        name: "Ge-72(n,n')Ge-72",
        kind: ReactionKind::NInelastic,
        target: "Ge-72",
        description: "Sawtooth high-energy-tailed 691.4 keV peak inside HPGe crystals under fast neutrons.",
        lines: GE72_N_INELASTIC_LINES,
    },
    ReactionEntry {
        id: "rxn:ge74_n_inelastic",
        name: "Ge-74(n,n')Ge-74",
        kind: ReactionKind::NInelastic,
        target: "Ge-74",
        description: "Sawtooth 595.9 keV feature inside HPGe detectors exposed to fast neutrons.",
        lines: GE74_N_INELASTIC_LINES,
    },
    ReactionEntry {
        id: "rxn:ge_n_gamma",
        name: "Ge(n,γ)",
        kind: ReactionKind::NGamma,
        target: "Ge",
        description: "Thermal neutron capture prompt gammas within HPGe crystal material.",
        lines: GE_N_GAMMA_LINES,
    },
    ReactionEntry {
        id: "rxn:cl_n_gamma",
        name: "Cl(n,γ)",
        kind: ReactionKind::NGamma,
        target: "Cl",
        description: "Strong thermal capture lines from PVC, brine, CLYC, or chlorinated materials.",
        lines: CL_N_GAMMA_LINES,
    },
    ReactionEntry {
        id: "rxn:n14_n_gamma",
        name: "N(n,γ)",
        kind: ReactionKind::NGamma,
        target: "N-14",
        description: "High-energy capture gammas up to 10.83 MeV from nitrogen in air or explosives/organics.",
        lines: N14_N_GAMMA_LINES,
    },
    ReactionEntry {
        id: "rxn:cd_n_gamma",
        name: "Cd(n,γ)",
        kind: ReactionKind::NGamma,
        target: "Cd-113",
        description: "Very high thermal capture cross section producing a strong 558.5 keV gamma (Cd shields & CZT).",
        lines: CD113_N_GAMMA_LINES,
    },
    ReactionEntry {
        id: "rxn:gd_n_gamma",
        name: "Gd(n,γ)",
        kind: ReactionKind::NGamma,
        target: "Gd-155/157",
        description: "Thermal neutron capture gammas in gadolinium-bearing shields and detectors.",
        lines: GD_N_GAMMA_LINES,
    },
    ReactionEntry {
        id: "rxn:pb_n_inelastic",
        name: "Pb(n,n')",
        kind: ReactionKind::NInelastic,
        target: "Pb",
        description: "Fast-neutron inelastic lines from Pb-206/207/208 shielding.",
        lines: PB_N_INELASTIC_LINES,
    },
    ReactionEntry {
        id: "rxn:pb_n_gamma",
        name: "Pb(n,γ)",
        kind: ReactionKind::NGamma,
        target: "Pb-207",
        description: "High-energy 7368 keV thermal neutron capture line in lead shielding.",
        lines: PB_N_GAMMA_LINES,
    },
    ReactionEntry {
        id: "rxn:c12_n_inelastic",
        name: "C(n,n')",
        kind: ReactionKind::NInelastic,
        target: "C-12",
        description: "Doppler-broadened 4439 keV gamma from fast neutrons on carbon/organics.",
        lines: C12_N_INELASTIC_LINES,
    },
    ReactionEntry {
        id: "rxn:c12_n_gamma",
        name: "C(n,γ)",
        kind: ReactionKind::NGamma,
        target: "C-12",
        description: "Weak thermal neutron capture prompt lines in graphite or hydrocarbon matrices.",
        lines: C12_N_GAMMA_LINES,
    },
    ReactionEntry {
        id: "rxn:o16_n_inelastic",
        name: "O(n,n')",
        kind: ReactionKind::NInelastic,
        target: "O-16",
        description: "Prominent 6130 keV prompt line from fast-neutron scattering on oxygen.",
        lines: O16_N_INELASTIC_LINES,
    },
    ReactionEntry {
        id: "rxn:f19_alpha_n",
        name: "F-19(α,n)Na-22",
        kind: ReactionKind::AlphaN,
        target: "F-19",
        description: "Characteristic 1274.5 keV and 583 keV lines in UF6/PuF4 fluoride matrices.",
        lines: F19_ALPHA_N_LINES,
    },
    ReactionEntry {
        id: "rxn:f19_alpha_inelastic",
        name: "F-19(α,α')",
        kind: ReactionKind::AlphaInelastic,
        target: "F-19",
        description: "Low-energy 110 and 197 keV inelastic gammas from alpha particles on fluorine.",
        lines: F19_ALPHA_INELASTIC_LINES,
    },
    ReactionEntry {
        id: "rxn:o18_alpha_n",
        name: "O-18(α,n)Ne-21",
        kind: ReactionKind::AlphaN,
        target: "O-18",
        description: "350.7 and 1395.1 keV signature gammas from alpha-emitting actinide oxides (UO2/PuO2).",
        lines: O18_ALPHA_N_LINES,
    },
    ReactionEntry {
        id: "rxn:li7_alpha_n",
        name: "Li-7(α,n)B-10",
        kind: ReactionKind::AlphaN,
        target: "Li-7",
        description: "High-threshold (α,n) reaction lines above 4.38 MeV alpha energy.",
        lines: LI7_ALPHA_N_LINES,
    },
    ReactionEntry {
        id: "rxn:li7_alpha_inelastic",
        name: "Li-7(α,α')",
        kind: ReactionKind::AlphaInelastic,
        target: "Li-7",
        description: "Doppler-broadened 477.6 keV inelastic excitation of Li-7.",
        lines: LI7_ALPHA_INELASTIC_LINES,
    },
    ReactionEntry {
        id: "rxn:al27_alpha_n",
        name: "Al-27(α,n)P-30",
        kind: ReactionKind::AlphaN,
        target: "Al-27",
        description: "677.0 and 708.7 keV lines from alpha emitters enclosed in aluminum containers/cladding.",
        lines: AL27_ALPHA_N_LINES,
    },
    ReactionEntry {
        id: "rxn:al27_alpha_p",
        name: "Al(α,p)",
        kind: ReactionKind::AlphaP,
        target: "Al-27",
        description: "2235 keV line from alpha particles interacting with aluminum housings or alloys.",
        lines: AL27_ALPHA_P_LINES,
    },
    ReactionEntry {
        id: "rxn:al27_alpha_inelastic",
        name: "Al(α,α')",
        kind: ReactionKind::AlphaInelastic,
        target: "Al-27",
        description: "843.8 and 1014.4 keV inelastic gammas from alpha bombardment of aluminum.",
        lines: AL27_ALPHA_INELASTIC_LINES,
    },
    ReactionEntry {
        id: "rxn:mg_alpha_n",
        name: "Mg(α,n)Si",
        kind: ReactionKind::AlphaN,
        target: "Mg-25/26",
        description: "1808.7 and 1273.4 keV gammas from alpha reactions on magnesium alloys/ceramics.",
        lines: MG_ALPHA_N_LINES,
    },
    ReactionEntry {
        id: "rxn:na23_alpha_n",
        name: "Na-23(α,n)Al-26",
        kind: ReactionKind::AlphaN,
        target: "Na-23",
        description: "416.9 and 1057.8 keV lines from alpha interactions in sodium compounds/salts.",
        lines: NA23_ALPHA_N_LINES,
    },
    ReactionEntry {
        id: "rxn:b11_alpha_n",
        name: "B-11(α,n)N-14",
        kind: ReactionKind::AlphaN,
        target: "B-11",
        description: "2312.6 keV gamma from alpha emitters in borosilicate glass or boron matrices.",
        lines: B11_ALPHA_N_LINES,
    },
    ReactionEntry {
        id: "rxn:b10_alpha_p",
        name: "B-10(α,p)C-13",
        kind: ReactionKind::AlphaP,
        target: "B-10",
        description: "High-energy 3089/3685/3854 keV lines from alpha reactions on natural boron.",
        lines: B10_ALPHA_P_LINES,
    },
    ReactionEntry {
        id: "rxn:na_n_gamma",
        name: "Na(n,γ)",
        kind: ReactionKind::NGamma,
        target: "Na-23",
        description: "472.2 keV prompt line characteristic of thermal neutron capture in NaI(Tl) detectors.",
        lines: NA23_N_GAMMA_LINES,
    },
    ReactionEntry {
        id: "rxn:na_n_inelastic",
        name: "Na-23(n,n')Na-23",
        kind: ReactionKind::NInelastic,
        target: "Na-23",
        description: "440.0 keV fast-neutron inelastic scattering line intrinsic to NaI(Tl) scintillators.",
        lines: NA23_N_INELASTIC_LINES,
    },
    ReactionEntry {
        id: "rxn:i_n_gamma",
        name: "I(n,γ)",
        kind: ReactionKind::NGamma,
        target: "I-127",
        description: "Low-energy prompt capture lines produced inside NaI(Tl) and CsI(Tl) scintillators.",
        lines: I127_N_GAMMA_LINES,
    },
    ReactionEntry {
        id: "rxn:i_n_inelastic",
        name: "I-127(n,n')I-127",
        kind: ReactionKind::NInelastic,
        target: "I-127",
        description: "57.6, 202.9, and 418.0 keV fast-neutron inelastic lines intrinsic to NaI(Tl) and CsI(Tl).",
        lines: I127_N_INELASTIC_LINES,
    },
    ReactionEntry {
        id: "rxn:cs133_n_gamma",
        name: "Cs-133(n,γ)",
        kind: ReactionKind::NGamma,
        target: "Cs-133",
        description: "Prompt thermal capture lines inside CsI(Tl), CsI(Na), and CLYC scintillators.",
        lines: CS133_N_GAMMA_LINES,
    },
    ReactionEntry {
        id: "rxn:br_n_gamma",
        name: "Br(n,γ)",
        kind: ReactionKind::NGamma,
        target: "Br-79/81",
        description: "195.6, 244.2, and 271.4 keV thermal capture lines inside LaBr3(Ce) and CeBr3 crystals.",
        lines: BR_N_GAMMA_LINES,
    },
    ReactionEntry {
        id: "rxn:br_n_inelastic",
        name: "Br(n,n')",
        kind: ReactionKind::NInelastic,
        target: "Br-79/81",
        description: "217.1 and 276.0 keV fast-neutron inelastic lines inside LaBr3(Ce) and CeBr3 crystals.",
        lines: BR_N_INELASTIC_LINES,
    },
    ReactionEntry {
        id: "rxn:la139_n_gamma",
        name: "La-139(n,γ)",
        kind: ReactionKind::NGamma,
        target: "La-139",
        description: "Prompt capture plus La-140 1596 keV activation line in LaBr3(Ce) detectors.",
        lines: LA139_N_GAMMA_LINES,
    },
    ReactionEntry {
        id: "rxn:te_n_gamma",
        name: "Te(n,γ)",
        kind: ReactionKind::NGamma,
        target: "Te-123/125",
        description: "602.7 keV prompt thermal capture line inside CZT and CdTe semiconductor detectors.",
        lines: TE_N_GAMMA_LINES,
    },
    ReactionEntry {
        id: "rxn:bi209_n_inelastic",
        name: "Bi-209(n,n')",
        kind: ReactionKind::NInelastic,
        target: "Bi-209",
        description: "896.3 and 1608.6 keV fast-neutron inelastic lines in BGO scintillators and Bi shields.",
        lines: BI209_N_INELASTIC_LINES,
    },
    ReactionEntry {
        id: "rxn:si_n_gamma",
        name: "Si(n,γ)",
        kind: ReactionKind::NGamma,
        target: "Si-28",
        description: "3539 and 4934 keV thermal capture lines in concrete, soil, and glass.",
        lines: SI28_N_GAMMA_LINES,
    },
    ReactionEntry {
        id: "rxn:si28_n_inelastic",
        name: "Si-28(n,n')Si-28",
        kind: ReactionKind::NInelastic,
        target: "Si-28",
        description: "1779.0 keV fast-neutron inelastic line from silicon in soil, concrete, and Si diodes.",
        lines: SI28_N_INELASTIC_LINES,
    },
    ReactionEntry {
        id: "rxn:al_n_gamma",
        name: "Al(n,γ)",
        kind: ReactionKind::NGamma,
        target: "Al-27",
        description: "7724 keV prompt capture plus 1778.9 keV Al-28 activation line.",
        lines: AL27_N_GAMMA_LINES,
    },
    ReactionEntry {
        id: "rxn:al27_n_inelastic",
        name: "Al-27(n,n')Al-27",
        kind: ReactionKind::NInelastic,
        target: "Al-27",
        description: "843.8, 1014.5, and 2211.1 keV fast-neutron inelastic lines in aluminum detector housings.",
        lines: AL27_N_INELASTIC_LINES,
    },
    ReactionEntry {
        id: "rxn:cu_n_gamma",
        name: "Cu(n,γ)",
        kind: ReactionKind::NGamma,
        target: "Cu-63/65",
        description: "7915.7 and 7637.5 keV high-energy thermal capture lines in copper cryostats/collimators.",
        lines: CU_N_GAMMA_LINES,
    },
    ReactionEntry {
        id: "rxn:cu_n_inelastic",
        name: "Cu(n,n')",
        kind: ReactionKind::NInelastic,
        target: "Cu-63/65",
        description: "669.6, 962.1, and 1115.5 keV fast-neutron inelastic lines in copper components.",
        lines: CU_N_INELASTIC_LINES,
    },
    ReactionEntry {
        id: "rxn:ca40_n_gamma",
        name: "Ca(n,γ)",
        kind: ReactionKind::NGamma,
        target: "Ca-40",
        description: "1942.7 and 6419.9 keV thermal capture lines from calcium in concrete and limestone.",
        lines: CA40_N_GAMMA_LINES,
    },
    ReactionEntry {
        id: "rxn:k39_n_gamma",
        name: "K(n,γ)",
        kind: ReactionKind::NGamma,
        target: "K-39",
        description: "770.3 keV prompt thermal capture line from potassium in soil, concrete, and salts.",
        lines: K39_N_GAMMA_LINES,
    },
    ReactionEntry {
        id: "rxn:ti48_n_gamma",
        name: "Ti(n,γ)",
        kind: ReactionKind::NGamma,
        target: "Ti-48",
        description: "1381.7 and 6760.1 keV prompt thermal capture lines in titanium housings.",
        lines: TI48_N_GAMMA_LINES,
    },
    ReactionEntry {
        id: "rxn:cr_n_gamma",
        name: "Cr(n,γ)",
        kind: ReactionKind::NGamma,
        target: "Cr-52/53",
        description: "8884.8, 7938.6, and 834.8 keV thermal capture lines from chromium in stainless steel.",
        lines: CR_N_GAMMA_LINES,
    },
    ReactionEntry {
        id: "rxn:ni58_n_gamma",
        name: "Ni(n,γ)",
        kind: ReactionKind::NGamma,
        target: "Ni-58",
        description: "8998.4 and 8533.6 keV thermal capture lines from nickel in stainless steel and alloys.",
        lines: NI58_N_GAMMA_LINES,
    },
    ReactionEntry {
        id: "rxn:s32_n_gamma",
        name: "S(n,γ)",
        kind: ReactionKind::NGamma,
        target: "S-32",
        description: "841.1, 2379.7, and 5420.6 keV thermal capture lines in sulfur-bearing compounds.",
        lines: S32_N_GAMMA_LINES,
    },
    ReactionEntry {
        id: "rxn:hg199_n_gamma",
        name: "Hg(n,γ)",
        kind: ReactionKind::NGamma,
        target: "Hg-199",
        description: "Strong 368.1 and 5967.0 keV prompt thermal capture lines in mercury.",
        lines: HG199_N_GAMMA_LINES,
    },
    ReactionEntry {
        id: "rxn:annihilation",
        name: "511 keV Annihilation",
        kind: ReactionKind::Annihilation,
        target: "e+/e-",
        description: "Electron-positron annihilation radiation from β+ emitters or pair production.",
        lines: ANNIHILATION_LINES,
    },
];

/// Returns the built-in catalog of prompt nuclear reaction and annihilation gamma signatures (`53` entries).
#[must_use]
pub const fn builtin_reactions() -> &'static [ReactionEntry] {
    BUILTIN_REACTIONS
}

/// Looks up a built-in nuclear reaction entry by stable `id` (e.g. `"rxn:h1_n_gamma"`) or `name`.
#[must_use]
pub fn find_reaction(id_or_name: &str) -> Option<&'static ReactionEntry> {
    let q = id_or_name.trim();
    if q.is_empty() {
        return None;
    }
    BUILTIN_REACTIONS
        .iter()
        .find(|rxn| rxn.id.eq_ignore_ascii_case(q) || rxn.name.eq_ignore_ascii_case(q))
}

/// Evaluated spontaneous-fission neutron multiplicity, specific neutron emission rate,
/// and prompt Watt fission spectrum $\chi(E) \propto e^{-E/a} \sinh(\sqrt{b E})$ parameters.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct SpontaneousFissionNeutronData {
    /// Mean prompt neutron energy $\langle E \rangle$ in `MeV`.
    pub mean_energy_mev: f64,
    /// Canonical nuclide name (e.g. `"Cf-252"`).
    pub name: &'static str,
    /// Total prompt + delayed neutron multiplicity $\bar{\nu}_{\text{sp}}$ per spontaneous fission.
    pub nu_bar: f64,
    /// 1σ uncertainty on $\bar{\nu}_{\text{sp}}$ (`0.0` if unassessed).
    pub nu_bar_unc: f64,
    /// Spontaneous-fission branching fraction (`SF / total_decay`).
    pub sf_branch_fraction: f64,
    /// Specific spontaneous-fission neutron emission yield in `n / (s * g)`.
    pub specific_neutron_yield_n_s_g: f64,
    /// Watt spectrum scale parameter $a$ in `MeV` (`\chi(E) \propto \exp(-E/a) \sinh(\sqrt{b E})`).
    pub watt_a_mev: f64,
    /// Watt spectrum shape parameter $b$ in `MeV^-1`.
    pub watt_b_per_mev: f64,
}

impl SpontaneousFissionNeutronData {
    /// Evaluates the unnormalized Watt prompt fission neutron energy distribution
    /// $\exp(-E / a) \sinh(\sqrt{b E})$ at `energy_mev` (`>= 0`).
    #[must_use]
    pub fn watt_unnormalized(&self, energy_mev: f64) -> f64 {
        if !energy_mev.is_finite() || energy_mev <= 0.0 || self.watt_a_mev <= 0.0 {
            return 0.0;
        }
        (-energy_mev / self.watt_a_mev).exp() * (self.watt_b_per_mev * energy_mev).max(0.0).sqrt().sinh()
    }

    /// Parses [`Self::name`] into a [`NuclideId`].
    #[must_use]
    pub fn nuclide_id(&self) -> Option<NuclideId> {
        NuclideId::parse(self.name).ok()
    }
}

/// Evaluated spontaneous-fission neutron multiplicity and Watt spectrum table (ENDF/B-VIII.0 / Mannhart / Reilly PANDA).
pub const SPONTANEOUS_FISSION_NEUTRONS: &[SpontaneousFissionNeutronData] = &[
    SpontaneousFissionNeutronData {
        name: "Th-232",
        nu_bar: 2.14,
        nu_bar_unc: 0.20,
        sf_branch_fraction: 1.1e-11,
        specific_neutron_yield_n_s_g: 6.0e-8,
        watt_a_mev: 0.80,
        watt_b_per_mev: 4.00,
        mean_energy_mev: 1.90,
    },
    SpontaneousFissionNeutronData {
        name: "U-235",
        nu_bar: 1.86,
        nu_bar_unc: 0.05,
        sf_branch_fraction: 7.0e-11,
        specific_neutron_yield_n_s_g: 2.99e-4,
        watt_a_mev: 0.72,
        watt_b_per_mev: 5.10,
        mean_energy_mev: 1.88,
    },
    SpontaneousFissionNeutronData {
        name: "U-238",
        nu_bar: 2.01,
        nu_bar_unc: 0.03,
        sf_branch_fraction: 5.45e-7,
        specific_neutron_yield_n_s_g: 0.0136,
        watt_a_mev: 0.648_32,
        watt_b_per_mev: 6.810_57,
        mean_energy_mev: 1.69,
    },
    SpontaneousFissionNeutronData {
        name: "Pu-238",
        nu_bar: 2.21,
        nu_bar_unc: 0.07,
        sf_branch_fraction: 1.85e-9,
        specific_neutron_yield_n_s_g: 2.59e3,
        watt_a_mev: 0.847_83,
        watt_b_per_mev: 4.169_33,
        mean_energy_mev: 1.98,
    },
    SpontaneousFissionNeutronData {
        name: "Pu-239",
        nu_bar: 2.16,
        nu_bar_unc: 0.05,
        sf_branch_fraction: 3.1e-12,
        specific_neutron_yield_n_s_g: 0.0218,
        watt_a_mev: 0.885_25,
        watt_b_per_mev: 3.802_69,
        mean_energy_mev: 2.02,
    },
    SpontaneousFissionNeutronData {
        name: "Pu-240",
        nu_bar: 2.156,
        nu_bar_unc: 0.015,
        sf_branch_fraction: 5.75e-8,
        specific_neutron_yield_n_s_g: 1.02e3,
        watt_a_mev: 0.794_93,
        watt_b_per_mev: 4.689_27,
        mean_energy_mev: 1.93,
    },
    SpontaneousFissionNeutronData {
        name: "Pu-242",
        nu_bar: 2.145,
        nu_bar_unc: 0.014,
        sf_branch_fraction: 5.54e-6,
        specific_neutron_yield_n_s_g: 1.72e3,
        watt_a_mev: 0.810_72,
        watt_b_per_mev: 4.366_68,
        mean_energy_mev: 1.93,
    },
    SpontaneousFissionNeutronData {
        name: "Am-241",
        nu_bar: 3.22,
        nu_bar_unc: 0.32,
        sf_branch_fraction: 3.6e-12,
        specific_neutron_yield_n_s_g: 1.18,
        watt_a_mev: 0.93,
        watt_b_per_mev: 3.40,
        mean_energy_mev: 2.09,
    },
    SpontaneousFissionNeutronData {
        name: "Cm-242",
        nu_bar: 2.54,
        nu_bar_unc: 0.02,
        sf_branch_fraction: 6.37e-8,
        specific_neutron_yield_n_s_g: 2.10e7,
        watt_a_mev: 0.887_31,
        watt_b_per_mev: 3.891_76,
        mean_energy_mev: 2.04,
    },
    SpontaneousFissionNeutronData {
        name: "Cm-244",
        nu_bar: 2.72,
        nu_bar_unc: 0.02,
        sf_branch_fraction: 1.37e-6,
        specific_neutron_yield_n_s_g: 1.08e7,
        watt_a_mev: 0.906_32,
        watt_b_per_mev: 3.848_37,
        mean_energy_mev: 2.08,
    },
    SpontaneousFissionNeutronData {
        name: "Cf-252",
        nu_bar: 3.757,
        nu_bar_unc: 0.005,
        sf_branch_fraction: 0.030_92,
        specific_neutron_yield_n_s_g: 2.314e12,
        watt_a_mev: 1.180,
        watt_b_per_mev: 1.034_19,
        mean_energy_mev: 2.13,
    },
];

/// Looks up evaluated spontaneous-fission neutron multiplicity and Watt spectrum parameters by nuclide name or [`NuclideId`].
#[must_use]
pub fn spontaneous_fission_neutron_data(nuclide: NuclideId) -> Option<&'static SpontaneousFissionNeutronData> {
    SPONTANEOUS_FISSION_NEUTRONS
        .iter()
        .find(|entry| entry.nuclide_id() == Some(nuclide))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reactions_and_sf_neutrons_are_well_formed() {
        assert!(builtin_reactions().len() >= 50);
        for rxn in builtin_reactions() {
            assert!(!rxn.lines.is_empty(), "{} has no lines", rxn.id);
            for l in rxn.lines {
                assert!(l.energy_kev > 0.0 && l.relative_intensity > 0.0 && l.relative_intensity <= 1.0);
            }
        }
        assert!(find_reaction("rxn:na_n_inelastic").is_some());
        assert!(find_reaction("rxn:o18_alpha_n").is_some());

        let cf252 = spontaneous_fission_neutron_data(NuclideId::parse("Cf-252").unwrap()).unwrap();
        assert!((cf252.nu_bar - 3.757).abs() < 0.01);
        assert!(cf252.watt_unnormalized(1.5) > 0.0);
    }
}
