//! Standalone nuclear physics, radioactive decay, and atomic data library (`nuclide`, Rust 2024).
//!
//! Combines hardcoded ground-state atomic/nuclear tables (3,585 nuclides) with an optional
//! zlib-compressed embedded evaluation database (`all.nucdb`, enabled by the default `emissions`
//! feature) covering **1,749 nuclides** (including **539 metastable isomers**), **217,164 discrete
//! decay emissions**, **34 thermal neutron cross sections**, and **11,871 fission product yields**.
//!
//! # Capabilities
//!
//! - **Evaluated nuclear & decay database ([`decay_db`])**: Isomer-aware [`NuclideId`] parsing,
//!   1σ uncertainties via [`Uncertain`], discrete emissions (`γ`, X-ray, `α`, `β⁻`, `β⁺`, 511 keV
//!   annihilation, conversion & Auger electrons) with $O(\log M)$ energy-window queries, typed
//!   [`DecayModeKind`] branches, NIST NCNR thermal neutron cross sections, and IAEA fission yields.
//! - **Decay kinetics & Monte Carlo ([`kinetics`], [`DecayRng`])**: Coupled Bateman decay-chain
//!   solver (`DecayDb::evolve`) using Van Loan scaling-and-squaring, exact BIPM/ICRU/CODATA
//!   [`ActivityUnit`] and [`TimeUnit`] conversions, and deterministic SplitMix64 stochastic decay.
//! - **Radiation physics & spectroscopy ([`spectrum`])**: Mean emitted energies, decay heat,
//!   ICRU 85a air kerma rate constants ($\Gamma_\delta$) using ENDF/B-VIII.0 photo-atomic dry-air
//!   $(\mu_{\text{en}}/\rho)_{\text{air}}$, and Gaussian-broadened [`BinnedSpectrum`] synthesis.
//! - **Atomic & elemental properties ([`Element`], [`Nuclide`], [`ChemElement`], [`Isotope`])**:
//!   Multilingual element names ([`Lang`]), Oganov–Tantardini / Allen / Pauling / Mulliken
//!   electronegativities, LLNL EADL first-ionization energies ($Z = 1\text{–}100$), electron affinities,
//!   Pyykkö covalent radii, Rahm–Hoffmann–Ashcroft atomic/ionic radii, Batsanov van der Waals
//!   radii, and Duflo–Zuker (DZ-10) theoretical mass predictions.
//!
//! # Cargo Features
//!
//! - `emissions` *(default)*: Embeds `all.nucdb` via `miniz_oxide` and enables `DecayDb::all()`.
//! - `serde`: Derives `Serialize` and `Deserialize` on public data types.
//!
//! With `--no-default-features`, the crate has zero runtime dependencies.
//!
//! # Data Sources
//!
//! Primary evaluated datasets include **LNHB / DDEP** (CC BY 4.0 / open metrological evaluations),
//! **IAEA LiveChart / NNDC ENSDF**, **NUBASE2020 / AME 2020**, **ENDF/B-VIII.0 Photo-Atomic &
//! Atomic Relaxation (LLNL EPDL97 / EADL)**, and **Sears (1992)** thermal neutron cross sections.
//! See the repository `README.md` for full bibliographic references and attribution terms.

pub(crate) mod constant;
pub mod decay;
pub mod decay_db;
pub(crate) mod element;
pub mod kinetics;
mod mmodel;
pub(crate) mod nstruct;
pub mod nuclide_id;
pub(crate) mod nuclidedata;
pub mod particle;
mod rng;
pub mod spectrum;
mod traits;
pub mod uncertain;

pub use crate::decay_db::{
    DataSource, DecayBranchRef, DecayDb, DecayDbError, DecayModeKind, EmissionFilter, EmissionKind,
    EmissionMatch, EmissionRef, FissionYieldKind, FissionYieldRef, NeutronSpectrum,
    NuclideRecordRef, ParentLink,
};
pub use crate::element::{Element, NuclideFraction};
pub use crate::kinetics::{ActivityUnit, EvolveOptions, EvolveResult, Inventory, TimeUnit};
pub use crate::nstruct::Nuclide;
pub use crate::nuclide_id::{NuclideId, NuclideIdError};
pub use crate::nuclidedata::lang::Lang;
pub use crate::particle::{AntiBaryon, AntiLepton, Baryon, Lepton, Particle};
pub use crate::rng::DecayRng;
pub use crate::spectrum::{BinnedSpectrum, InventoryEmission, MeanEnergies};
pub use crate::traits::{ChemElement, Isotope};
pub use crate::uncertain::Uncertain;
