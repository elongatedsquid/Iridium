//! Standalone nuclear physics, radioactive decay, photon transport, and radiation spectroscopy library (`nuclide`, Rust 2024).
//!
//! Combines hardcoded ground-state atomic/nuclear tables (3,585 nuclides) with optional feature-gated
//! evaluated radiation-physics modules:
//!
//! - **Evaluated nuclear & decay database ([`decay_db`], `emissions` feature)**: Isomer-aware [`NuclideId`]
//!   parsing, 1σ uncertainties via [`Uncertain`], discrete emissions (`γ`, X-ray, `α`, `β⁻`, `β⁺`, 511 keV
//!   annihilation, conversion & Auger electrons) with $O(\log M)$ energy-window queries, typed
//!   [`DecayModeKind`] branches, Sears (1992) thermal neutron cross sections, and IAEA / ENDF/B-VIII.0
//!   neutron-induced and spontaneous fission product yields.
//! - **Photo-atomic cross sections ([`photoatomic`], `photoatomic` feature)**: ENDF/B-VIII.0 (`Z = 1..=98`,
//!   `1..=20,000 keV`, LLNL EPDL97) mass-attenuation coefficients preserving absorption-edge discontinuities.
//! - **Shielding, fuel & detector materials ([`materials`], `materials` feature)**: Stoichiometric chemical
//!   formula parser backed by [`Element`] atomic weights, Bragg-additivity mixture attenuation, PNNL-15870
//!   standard materials, and semiconductor/scintillator detector active media.
//! - **Periodic-table fluorescence X-rays ([`xrays`], `xrays` feature)**: ENDF/B-VIII.0 Atomic Relaxation
//!   (LLNL EADL / IAEA-NDS-224) K- and L-shell fluorescence lines, edge energies, and $\omega_K$ yields
//!   for all elements `Z = 6..=98`.
//! - **Nuclear reaction gammas & spontaneous fission neutrons ([`reactions`], `reactions` feature)**:
//!   IAEA PGAA `(n,γ)`, `(n,n')`, `(α,n)`, `(α,p)`, and `(n,α)` prompt gamma signatures plus ENDF/B-VIII.0
//!   spontaneous-fission neutron multiplicities ($\bar{\nu}$) and Watt fission spectra.
//! - **Radiation dosimetry & buildup ([`dosimetry`], `dosimetry` feature)**: ANSI/ANS-6.1.1-1991 AP effective
//!   dose, ICRP-74 / ICRU-57 ambient dose equivalent $H^*(10)$, neutron dose & removal cross sections,
//!   and ANSI/ANS-6.4.3 5-parameter Geometric Progression (G-P) gamma exposure buildup factors.
//! - **Decay kinetics & spectroscopy ([`kinetics`], [`spectrum`], [`constants`])**: Coupled Bateman solver
//!   (`DecayDb::evolve`), BIPM/SI/CODATA constants, ICRU 85a air-kerma rate constants ($\Gamma_\delta$),
//!   and Gaussian-broadened [`BinnedSpectrum`] synthesis.
//!
//! # Cargo Features
//!
//! - `spectroscopy` *(default)*: Enables `emissions`, `photoatomic`, `materials`, `xrays`, `reactions`, and `dosimetry`.
//! - `emissions`: Embeds `all.nucdb` via `miniz_oxide` and enables `DecayDb::all()`.
//! - `photoatomic`, `materials`, `xrays`, `reactions`, `dosimetry`: Fine-grained physics module gates.
//! - `serde`: Derives `Serialize` and `Deserialize` on public data types.
//!
//! With `--no-default-features`, the crate has zero runtime dependencies.

#[path = "constant.rs"]
pub mod constants;
pub(crate) use constants as constant;

pub mod decay;
pub mod decay_db;
#[cfg(feature = "dosimetry")]
pub mod dosimetry;
pub(crate) mod element;
pub mod kinetics;
#[cfg(feature = "materials")]
pub mod materials;
mod mmodel;
pub(crate) mod nstruct;
pub mod nuclide_id;
pub(crate) mod nuclidedata;
pub mod particle;
#[cfg(feature = "photoatomic")]
pub mod photoatomic;
#[cfg(feature = "reactions")]
pub mod reactions;
mod rng;
pub mod spectrum;
mod traits;
pub mod uncertain;
#[cfg(feature = "xrays")]
pub mod xrays;

pub use crate::decay_db::{
    DataSource, DecayBranchRef, DecayDb, DecayDbError, DecayModeKind, EmissionFilter, EmissionKind,
    EmissionMatch, EmissionRef, FissionYieldKind, FissionYieldRef, NeutronSpectrum,
    NuclideRecordRef, ParentLink,
};
pub use crate::element::{Element, NuclideFraction};
pub use crate::kinetics::{
    ActivityUnit, EvolveOptions, EvolveResult, Inventory, NuclideOverride, TimeUnit,
};
pub use crate::nstruct::Nuclide;
pub use crate::nuclide_id::{NuclideId, NuclideIdError};
pub use crate::nuclidedata::lang::Lang;
pub use crate::particle::{AntiBaryon, AntiLepton, Baryon, Lepton, Particle};
pub use crate::rng::DecayRng;
pub use crate::spectrum::{BinnedSpectrum, InventoryEmission, MeanEnergies};
pub use crate::traits::{ChemElement, Isotope};
pub use crate::uncertain::Uncertain;
