/*!

  Nuclide is a simple modeling and data library for nuclear isotopes. It is meant to be a midpoint between
  basic periodic table libraries and advanced research software like GEANT4.

  Notable capabilities of this library are listed below.

  - Data on 3585 nuclides, including : Atomic mass, half-life (total and partial),  decay mode
  - Decay modeling for all unstable nuclides with total energies and particles emitted
  - Approximation of the mass and binding energy of theorectical nuclides
  - Elemental data including : ionization levels, various atomic radii and electronegativity measures
  - Hardcoded data. Unlike more advanced libraries, all data is hardcoded or computed resulting in a condensed standalone library. It is believed by the author to be the largest standalone nuclide library in any language
  - Some multi-lingual support. Elements can be identified/named by their name in English,Spanish,French,Russian,German,and Polish

  Some features that are absent by design

  - Data on macroscopic properties, like melting point or abundance, are beyond the scope of this library which intends to model individual atoms.
  - Error bounds. Introduce levels of complexity that are beyond the intention of the library. For accurate proper modeling look for more
    specialized libraries.
  - Data on discovery and other metainformation. Not considered useful in application.



*/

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
