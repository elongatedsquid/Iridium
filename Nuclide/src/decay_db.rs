//! Compact, indexed nuclear decay, emission, cross-section, and fission-yield database (`NUCDB002`).

use std::fmt;
use std::str::FromStr;
#[cfg(feature = "emissions")]
use std::sync::OnceLock;

use crate::nuclide_id::NuclideId;
use crate::uncertain::Uncertain;

const MAGIC: &[u8; 8] = b"NUCDB002";

/// Error returned when decoding a `.nucdb` binary database.
#[non_exhaustive]
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum DecayDbError {
    /// Zlib decompression of the `.nucdb` payload failed.
    DecompressFailed,
    /// Header magic bytes did not match `NUCDB002`.
    InvalidMagic,
    /// Input buffer ended before all declared records were read.
    Truncated,
    /// Embedded string table contained invalid UTF-8 bytes.
    InvalidUtf8,
    /// Packed `u32` nuclide identifier was invalid.
    InvalidNuclideId(u32),
    /// Table offset or slice length exceeded the backing buffer bounds.
    OutOfBounds,
}

impl fmt::Display for DecayDbError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::DecompressFailed => write!(f, "failed to zlib-decompress .nucdb stream"),
            Self::InvalidMagic => write!(f, "invalid .nucdb magic header (expected NUCDB002)"),
            Self::Truncated => write!(f, "unexpected end of .nucdb buffer"),
            Self::InvalidUtf8 => write!(f, "invalid UTF-8 in .nucdb string table"),
            Self::InvalidNuclideId(raw) => write!(f, "invalid packed NuclideId 0x{raw:08x}"),
            Self::OutOfBounds => write!(f, "table slice index out of bounds in .nucdb"),
        }
    }
}

impl std::error::Error for DecayDbError {}

/// Provenance of a nuclide evaluation.
#[non_exhaustive]
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub enum DataSource {
    /// LNHB / DDEP (Nucléide-Lara) metrological evaluation.
    Ddep,
    /// IAEA LiveChart / BNL NNDC ENSDF evaluation.
    Ensdf,
    /// IAEA LiveChart / NUBASE2020 ground-state or isomer evaluation.
    Nubase,
    /// Other/future evaluation source.
    Other(u8),
}

impl DataSource {
    const fn from_u8(v: u8) -> Self {
        match v {
            0 => Self::Ddep,
            1 => Self::Ensdf,
            2 => Self::Nubase,
            other => Self::Other(other),
        }
    }

    /// Short canonical label for display (`"DDEP"`, `"ENSDF"`, `"NUBASE"`, `"Other"`).
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Ddep => "DDEP",
            Self::Ensdf => "ENSDF",
            Self::Nubase => "NUBASE",
            Self::Other(_) => "Other",
        }
    }
}

impl fmt::Display for DataSource {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.as_str())
    }
}

/// Classification of a discrete nuclear/atomic decay emission.
#[non_exhaustive]
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub enum EmissionKind {
    /// Nuclear gamma ray (`γ`).
    Gamma,
    /// Atomic X-ray (`X`).
    XRay,
    /// Alpha particle (`α`).
    Alpha,
    /// Beta-minus electron (`β⁻`).
    BetaMinus,
    /// Beta-plus positron (`β⁺`).
    BetaPlus,
    /// 511 keV positron-annihilation photon.
    Annihilation,
    /// Internal-conversion electron (`CE`).
    ConversionElectron,
    /// Atomic Auger electron.
    Auger,
    /// Other or unclassified radiation type code.
    Other(u8),
}

impl EmissionKind {
    /// All electromagnetic (photon) emission kinds: gamma, X-ray, and annihilation.
    pub const PHOTONS: &'static [Self] = &[Self::Gamma, Self::XRay, Self::Annihilation];

    const fn from_u8(v: u8) -> Self {
        match v {
            0 => Self::Gamma,
            1 => Self::XRay,
            2 => Self::Alpha,
            3 => Self::BetaMinus,
            4 => Self::BetaPlus,
            5 => Self::Annihilation,
            6 => Self::ConversionElectron,
            7 => Self::Auger,
            other => Self::Other(other),
        }
    }

    /// True for electromagnetic (photon) emissions (`Gamma`, `XRay`, `Annihilation`).
    pub const fn is_photon(self) -> bool {
        matches!(self, Self::Gamma | Self::XRay | Self::Annihilation)
    }

    /// True for charged-particle emissions (`Alpha`, `BetaMinus`, `BetaPlus`, `ConversionElectron`, `Auger`).
    pub const fn is_charged_particle(self) -> bool {
        matches!(
            self,
            Self::Alpha
                | Self::BetaMinus
                | Self::BetaPlus
                | Self::ConversionElectron
                | Self::Auger
        )
    }

    /// Short physics symbol for UI/tables (e.g. `"γ"`, `"X"`, `"α"`, `"β⁻"`, `"β⁺"`, `"CE"`).
    pub const fn symbol(self) -> &'static str {
        match self {
            Self::Gamma => "γ",
            Self::XRay => "X",
            Self::Alpha => "α",
            Self::BetaMinus => "β⁻",
            Self::BetaPlus => "β⁺",
            Self::Annihilation => "Annihilation",
            Self::ConversionElectron => "CE",
            Self::Auger => "Auger",
            Self::Other(_) => "Other",
        }
    }

    /// Canonical ASCII label for serialization and text output (e.g. `"gamma"`, `"x-ray"`, `"annih."`).
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Gamma => "gamma",
            Self::XRay => "x-ray",
            Self::Alpha => "alpha",
            Self::BetaMinus => "beta-",
            Self::BetaPlus => "beta+",
            Self::Annihilation => "annih.",
            Self::ConversionElectron => "ce",
            Self::Auger => "auger",
            Self::Other(_) => "other",
        }
    }

    /// Parse common spectroscopy/ENSDF/N42 emission type strings case-insensitively.
    pub fn parse(s: &str) -> Option<Self> {
        match s.trim().to_ascii_lowercase().as_str() {
            "gamma" | "g" | "γ" => Some(Self::Gamma),
            "x-ray" | "xray" | "x" => Some(Self::XRay),
            "alpha" | "a" | "α" => Some(Self::Alpha),
            "beta-" | "beta minus" | "b-" | "β-" | "negatron" => Some(Self::BetaMinus),
            "beta+" | "beta plus" | "b+" | "β+" | "positron" => Some(Self::BetaPlus),
            "annih." | "annih" | "annihilation" => Some(Self::Annihilation),
            "ce" | "conversion electron" => Some(Self::ConversionElectron),
            "auger" | "auger electron" => Some(Self::Auger),
            _ => None,
        }
    }
}

impl fmt::Display for EmissionKind {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.as_str())
    }
}

impl FromStr for EmissionKind {
    type Err = String;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        Self::parse(s).ok_or_else(|| format!("unknown emission kind: {s:?}"))
    }
}

/// Structured classification of a nuclear decay branch mode.
#[non_exhaustive]
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub enum DecayModeKind {
    /// Alpha decay (`α`).
    Alpha,
    /// Beta-minus decay (`β⁻`).
    BetaMinus,
    /// Beta-plus / positron decay (`β⁺`).
    BetaPlus,
    /// Orbital electron capture (`EC`).
    ElectronCapture,
    /// Combined electron capture and beta-plus decay (`EC+β⁺`).
    BetaPlusOrEc,
    /// Isomeric transition (`IT`).
    IsomericTransition,
    /// Spontaneous fission (`SF`).
    SpontaneousFission,
    /// Proton emission (`p`, `2p`, `3p`).
    Proton,
    /// Neutron emission (`n`, `2n`, `3n`).
    Neutron,
    /// Beta-delayed neutron emission (`β⁻n`).
    BetaMinusNeutron,
    /// Beta-delayed alpha emission (`β⁻α`).
    BetaMinusAlpha,
    /// Beta-plus/EC-delayed proton emission (`β⁺p` / `ECp`).
    BetaPlusProton,
    /// Beta-plus/EC-delayed alpha emission (`β⁺α` / `ECα`).
    BetaPlusAlpha,
    /// Double beta-minus decay (`2β⁻`).
    DoubleBetaMinus,
    /// Double electron capture or double beta-plus decay (`2EC` / `2β⁺`).
    DoubleElectronCapture,
    /// Heavy cluster emission (e.g. `¹⁴C`).
    Cluster,
    /// Other or unrecognized decay mode string.
    Other,
}

impl DecayModeKind {
    /// Classify a raw DDEP/ENSDF/IAEA decay mode string (e.g. `"B-"`, `"EC+B+"`, `"IT"`, `"A"`, `"SF"`).
    pub fn parse(mode: &str) -> Self {
        let m = mode
            .trim()
            .trim_matches(|c| c == '(' || c == ')')
            .to_ascii_uppercase()
            .replace([' ', '.'], "");
        match m.as_str() {
            "A" | "ALPHA" | "Α" => Self::Alpha,
            "B-" | "BETA-" | "Β-" => Self::BetaMinus,
            "B+" | "BETA+" | "Β+" => Self::BetaPlus,
            "EC" | "E" => Self::ElectronCapture,
            "EC+B+" | "B++EC" | "B+EC" | "ECB+" => Self::BetaPlusOrEc,
            "IT" => Self::IsomericTransition,
            "SF" => Self::SpontaneousFission,
            "P" | "2P" | "3P" => Self::Proton,
            "N" | "2N" | "3N" => Self::Neutron,
            "2B-" => Self::DoubleBetaMinus,
            "2EC" | "2B+" => Self::DoubleElectronCapture,
            s if s.starts_with("B-") && s.ends_with('N') => Self::BetaMinusNeutron,
            s if s.starts_with("B-") && s.ends_with('A') => Self::BetaMinusAlpha,
            s if (s.starts_with("EC") || s.starts_with("B+")) && s.ends_with('P') => {
                Self::BetaPlusProton
            }
            s if (s.starts_with("EC") || s.starts_with("B+")) && s.ends_with('A') => {
                Self::BetaPlusAlpha
            }
            s if s.contains("SF") => Self::SpontaneousFission,
            s if s.chars().any(|c| c.is_ascii_digit())
                && s.chars().any(|c| c.is_ascii_alphabetic()) =>
            {
                Self::Cluster
            }
            _ => Self::Other,
        }
    }

    /// Short physics symbol for UI/tables (e.g. `"α"`, `"β⁻"`, `"EC"`, `"IT"`, `"SF"`).
    pub const fn symbol(self) -> &'static str {
        match self {
            Self::Alpha => "α",
            Self::BetaMinus => "β⁻",
            Self::BetaPlus => "β⁺",
            Self::ElectronCapture => "EC",
            Self::BetaPlusOrEc => "EC+β⁺",
            Self::IsomericTransition => "IT",
            Self::SpontaneousFission => "SF",
            Self::Proton => "p",
            Self::Neutron => "n",
            Self::BetaMinusNeutron => "β⁻n",
            Self::BetaMinusAlpha => "β⁻α",
            Self::BetaPlusProton => "β⁺p",
            Self::BetaPlusAlpha => "β⁺α",
            Self::DoubleBetaMinus => "2β⁻",
            Self::DoubleElectronCapture => "2EC",
            Self::Cluster => "Cluster",
            Self::Other => "Other",
        }
    }
}

impl fmt::Display for DecayModeKind {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.symbol())
    }
}

/// Fission product yield type (IAEA LiveChart / ENDF).
#[non_exhaustive]
#[derive(Copy, Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub enum FissionYieldKind {
    /// Total atoms produced per fission after precursor beta decays.
    Cumulative = 0,
    /// Direct atoms produced per fission prior to precursor beta decays.
    Independent = 1,
}

impl FissionYieldKind {
    const fn from_u8(v: u8) -> Option<Self> {
        match v {
            0 => Some(Self::Cumulative),
            1 => Some(Self::Independent),
            _ => None,
        }
    }
}

/// Incident neutron energy spectrum for fission product yields.
#[non_exhaustive]
#[derive(Copy, Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub enum NeutronSpectrum {
    /// Thermal neutrons (~0.0253 eV).
    Thermal = 0,
    /// Fast reactor spectrum (~0.5 MeV).
    Fast = 1,
    /// High-energy (~14 MeV) neutrons.
    HighEnergy = 2,
    /// Spontaneous fission.
    Spontaneous = 3,
}

impl NeutronSpectrum {
    const fn from_u8(v: u8) -> Option<Self> {
        match v {
            0 => Some(Self::Thermal),
            1 => Some(Self::Fast),
            2 => Some(Self::HighEnergy),
            3 => Some(Self::Spontaneous),
            _ => None,
        }
    }
}

/// Fission product yield record (fraction per fission, e.g. `0.0619` = 6.19%).
#[derive(Copy, Clone, Debug, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct FissionYieldRef {
    /// Fissioning parent actinide nuclide.
    pub parent: NuclideId,
    /// Produced fission-product nuclide.
    pub product: NuclideId,
    /// Cumulative vs. independent yield classification.
    pub kind: FissionYieldKind,
    /// Incident neutron energy spectrum (or spontaneous fission).
    pub spectrum: NeutronSpectrum,
    /// Yield as a fraction per fission (with optional 1σ uncertainty).
    pub yield_fraction: Uncertain<f64>,
}

#[derive(Copy, Clone, Debug)]
struct StrSpan {
    off: u32,
    len: u16,
}

#[derive(Copy, Clone, Debug)]
struct NuclideEntry {
    id: NuclideId,
    source: DataSource,
    citation: StrSpan,
    spin_parity: StrSpan,
    half_life_s: Uncertain<f64>,
    atomic_mass_u: Uncertain<f64>,
    specific_activity_bq_per_g: Uncertain<f64>,
    excitation_kev: Uncertain<f64>,
    mass_excess_kev: Uncertain<f64>,
    binding_energy_per_nucleon_kev: Uncertain<f64>,
    natural_abundance_pct: Uncertain<f64>,
    q_beta_minus_kev: Uncertain<f64>,
    q_alpha_kev: Uncertain<f64>,
    q_ec_kev: Uncertain<f64>,
    s_n_kev: Uncertain<f64>,
    s_p_kev: Uncertain<f64>,
    thermal_absorption_barns: Uncertain<f64>,
    thermal_scattering_barns: Uncertain<f64>,
    daughter_start: u32,
    daughter_len: u16,
    parent_start: u32,
    parent_len: u16,
    emission_start: u32,
    emission_len: u32,
}

#[derive(Copy, Clone, Debug)]
struct BranchEntry {
    daughter: Option<NuclideId>,
    branching_pct: f64,
    mode: StrSpan,
}

/// Reverse parent link `(parent, branching_pct)`.
#[derive(Copy, Clone, Debug, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct ParentLink {
    /// Parent nuclide that decays into the referenced daughter.
    pub parent: NuclideId,
    /// Branching intensity in percent (`0..=100`).
    pub branching_pct: f64,
}

#[derive(Copy, Clone, Debug)]
struct EmissionEntry {
    energy_kev: Uncertain<f64>,
    intensity_pct: Uncertain<f64>,
    kind: EmissionKind,
    origin: StrSpan,
}

/// Borrowed view of a decay branch.
#[derive(Copy, Clone, Debug, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize))]
pub struct DecayBranchRef<'a> {
    /// Daughter nuclide produced by this branch, or `None` for non-specific channels (e.g. spontaneous fission).
    pub daughter: Option<NuclideId>,
    /// Branching intensity in percent (`0..=100`).
    pub branching_pct: f64,
    /// Raw decay mode string from the underlying evaluation (e.g. `"B-"`, `"EC+B+"`, `"IT"`).
    pub mode: &'a str,
}

impl<'a> DecayBranchRef<'a> {
    /// Structured [`DecayModeKind`] parsed from [`Self::mode`].
    pub fn mode_kind(&self) -> DecayModeKind {
        DecayModeKind::parse(self.mode)
    }
}

/// Borrowed view of a single discrete emission line.
#[derive(Copy, Clone, Debug, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize))]
pub struct EmissionRef<'a> {
    /// Discrete emission energy in keV (with optional 1σ uncertainty).
    pub energy_kev: Uncertain<f64>,
    /// Emission probability per 100 parent decays in percent (with optional 1σ uncertainty).
    pub intensity_pct: Uncertain<f64>,
    /// Particle or photon radiation category.
    pub kind: EmissionKind,
    /// Evaluation origin/transition label (e.g. X-ray shell or daughter nuclide).
    pub origin: &'a str,
}

/// Result returned from an energy-window search across the database.
#[derive(Copy, Clone, Debug, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize))]
pub struct EmissionMatch<'a> {
    /// Emitting nuclide identifier.
    pub nuclide: NuclideId,
    /// Provenance of the nuclide's evaluation record.
    pub source: DataSource,
    /// Matched discrete emission line.
    pub emission: EmissionRef<'a>,
}

/// Filter options for energy-window emission queries.
#[derive(Copy, Clone, Debug, Default)]
pub struct EmissionFilter<'a> {
    /// Reject emissions with `intensity_pct < min_intensity_pct`.
    pub min_intensity_pct: Option<f64>,
    /// If `Some`, only include emissions whose `kind` is in this slice.
    pub kinds: Option<&'a [EmissionKind]>,
}

impl EmissionFilter<'static> {
    /// Filter accepting only photon emissions (`Gamma`, `XRay`, `Annihilation`).
    pub const fn photons() -> Self {
        Self {
            min_intensity_pct: None,
            kinds: Some(EmissionKind::PHOTONS),
        }
    }
}

/// Borrowed view of a full nuclide record in [`DecayDb`].
#[derive(Copy, Clone)]
pub struct NuclideRecordRef<'a> {
    db: &'a DecayDb,
    entry: &'a NuclideEntry,
}

impl fmt::Debug for NuclideRecordRef<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("NuclideRecordRef")
            .field("id", &self.entry.id)
            .field("source", &self.entry.source)
            .field("half_life_s", &self.entry.half_life_s)
            .finish()
    }
}

impl<'a> NuclideRecordRef<'a> {
    /// Returns the compact [`NuclideId`] of this record.
    pub const fn id(&self) -> NuclideId {
        self.entry.id
    }

    /// Look up the corresponding ground-state [`crate::Nuclide`] in the built-in table.
    pub fn ground_nuclide(&self) -> Option<crate::Nuclide> {
        self.entry.id.to_ground_nuclide()
    }

    /// Returns the evaluation provenance ([`DataSource`]) for this record.
    pub const fn source(&self) -> DataSource {
        self.entry.source
    }

    /// Returns the bibliographic or evaluation citation string embedded for this nuclide.
    pub fn citation(&self) -> &'a str {
        self.db.str_at(self.entry.citation)
    }

    /// Returns the half-life in seconds (`f64::INFINITY` for stable nuclides).
    pub const fn half_life_s(&self) -> Uncertain<f64> {
        self.entry.half_life_s
    }

    /// Returns the atomic mass in unified atomic mass units (`u` / Da).
    pub const fn atomic_mass_u(&self) -> Uncertain<f64> {
        self.entry.atomic_mass_u
    }

    /// Returns the specific activity in Bq/g (`0.0` for stable nuclides).
    pub const fn specific_activity_bq_per_g(&self) -> Uncertain<f64> {
        self.entry.specific_activity_bq_per_g
    }

    /// Nuclear excitation energy in keV (`0.0` for ground states; NUBASE2020 `E_x` for isomers).
    pub const fn excitation_kev(&self) -> Uncertain<f64> {
        self.entry.excitation_kev
    }

    /// Empirical atomic mass excess `Δ = (M - A) · u c²` in keV (AME2020 / NUBASE2020).
    pub fn mass_excess_kev(&self) -> Option<Uncertain<f64>> {
        self.entry
            .mass_excess_kev
            .value
            .is_finite()
            .then_some(self.entry.mass_excess_kev)
    }

    /// Empirical binding energy per nucleon `B / A` in keV (AME2020).
    pub fn binding_energy_per_nucleon_kev(&self) -> Option<Uncertain<f64>> {
        self.entry
            .binding_energy_per_nucleon_kev
            .value
            .is_finite()
            .then_some(self.entry.binding_energy_per_nucleon_kev)
    }

    /// Natural terrestrial isotopic abundance in percent (`0..=100`), or `None` if synthetic/trace.
    pub fn natural_abundance_pct(&self) -> Option<Uncertain<f64>> {
        let a = self.entry.natural_abundance_pct;
        (a.value.is_finite() && a.value > 0.0).then_some(a)
    }

    /// Evaluated spin and parity string `Jπ` (e.g. `"5+"`, `"11/2-"`), or `""` if unknown.
    pub fn spin_parity(&self) -> &'a str {
        self.db.str_at(self.entry.spin_parity)
    }

    /// Evaluated β⁻ decay Q-value in keV (AME2020), if available.
    pub fn q_beta_minus_kev(&self) -> Option<Uncertain<f64>> {
        self.entry
            .q_beta_minus_kev
            .value
            .is_finite()
            .then_some(self.entry.q_beta_minus_kev)
    }

    /// Evaluated α decay Q-value in keV (AME2020), if available.
    pub fn q_alpha_kev(&self) -> Option<Uncertain<f64>> {
        self.entry
            .q_alpha_kev
            .value
            .is_finite()
            .then_some(self.entry.q_alpha_kev)
    }

    /// Evaluated electron-capture Q-value in keV (AME2020), if available.
    pub fn q_ec_kev(&self) -> Option<Uncertain<f64>> {
        self.entry
            .q_ec_kev
            .value
            .is_finite()
            .then_some(self.entry.q_ec_kev)
    }

    /// Evaluated one-neutron separation energy `S_n` in keV (AME2020), if available.
    pub fn neutron_separation_kev(&self) -> Option<Uncertain<f64>> {
        self.entry
            .s_n_kev
            .value
            .is_finite()
            .then_some(self.entry.s_n_kev)
    }

    /// Evaluated one-proton separation energy `S_p` in keV (AME2020), if available.
    pub fn proton_separation_kev(&self) -> Option<Uncertain<f64>> {
        self.entry
            .s_p_kev
            .value
            .is_finite()
            .then_some(self.entry.s_p_kev)
    }

    /// 2200 m/s thermal neutron absorption cross section in barns (NIST NCNR / Sears 1992).
    pub fn thermal_absorption_barns(&self) -> Option<Uncertain<f64>> {
        self.entry
            .thermal_absorption_barns
            .value
            .is_finite()
            .then_some(self.entry.thermal_absorption_barns)
    }

    /// Bound total thermal neutron scattering cross section in barns (NIST NCNR / Sears 1992).
    pub fn thermal_scattering_barns(&self) -> Option<Uncertain<f64>> {
        self.entry
            .thermal_scattering_barns
            .value
            .is_finite()
            .then_some(self.entry.thermal_scattering_barns)
    }

    /// Returns an iterator over all outgoing decay branches of this nuclide.
    pub fn daughters(&self) -> impl ExactSizeIterator<Item = DecayBranchRef<'a>> + 'a {
        let start = self.entry.daughter_start as usize;
        let end = start + self.entry.daughter_len as usize;
        let db = self.db;
        db.branches[start..end].iter().map(move |b| DecayBranchRef {
            daughter: b.daughter,
            branching_pct: b.branching_pct,
            mode: db.str_at(b.mode),
        })
    }

    /// Returns all known parent nuclides that decay directly into this nuclide.
    pub fn parents(&self) -> &'a [ParentLink] {
        let start = self.entry.parent_start as usize;
        let end = start + self.entry.parent_len as usize;
        &self.db.parents[start..end]
    }

    /// Returns an iterator over all discrete decay emissions recorded for this nuclide.
    pub fn emissions(&self) -> impl ExactSizeIterator<Item = EmissionRef<'a>> + 'a {
        let start = self.entry.emission_start as usize;
        let end = start + self.entry.emission_len as usize;
        let db = self.db;
        db.emissions[start..end].iter().map(move |e| EmissionRef {
            energy_kev: e.energy_kev,
            intensity_pct: e.intensity_pct,
            kind: e.kind,
            origin: db.str_at(e.origin),
        })
    }

    /// True if this nuclide has at least one photon emission (`Gamma`, `XRay`, or `Annihilation`).
    pub fn has_photons(&self) -> bool {
        self.emissions().any(|e| e.kind.is_photon())
    }

    /// True if this nuclide or any reachable decay progeny (`branching_pct >= 0.01`) emits photons.
    ///
    /// Includes pure-beta parents whose short-lived daughters emit gamma or X-ray lines
    /// (such as `Cs-137 -> Ba-137m` and `Ru-106 -> Rh-106`) while excluding pure-beta emitters
    /// with stable daughters (`H-3`, `C-14`, `P-32`).
    pub fn has_chain_photons(&self) -> bool {
        if self.has_photons() {
            return true;
        }
        self.db
            .decay_chain(self.id(), 0.01)
            .into_iter()
            .skip(1)
            .any(|d_id| self.db.get(d_id).is_some_and(|rec| rec.has_photons()))
    }

    /// True if this nuclide has at least one emission of the given [`EmissionKind`].
    pub fn has_emission_kind(&self, kind: EmissionKind) -> bool {
        self.emissions().any(|e| e.kind == kind)
    }

    /// True if this nuclide or any reachable decay progeny (`branching_pct >= 0.01`) has an
    /// emission of the given [`EmissionKind`].
    pub fn has_chain_emission_kind(&self, kind: EmissionKind) -> bool {
        if self.has_emission_kind(kind) {
            return true;
        }
        self.db
            .decay_chain(self.id(), 0.01)
            .into_iter()
            .skip(1)
            .any(|d_id| {
                self.db
                    .get(d_id)
                    .is_some_and(|rec| rec.has_emission_kind(kind))
            })
    }

    /// Practical secular-equilibrium age (`10 * max_short_daughter_half_life_s`) when this
    /// nuclide feeds short-lived progeny ($T_{1/2,D} \le 30\text{ d}$ and
    /// $T_{1/2,\text{parent}} \ge 100 \cdot T_{1/2,D}$), stopping along any branch once an
    /// intermediate daughter is stable or longer-lived than `30 d`.
    ///
    /// Examples: `Cs-137 -> Ba-137m` (`~25.6 min`), `U-238 -> Th-234 -> Pa-234m` (`~241 d`),
    /// `Ra-226 -> Rn-222 -> Bi-214` (`~38.2 d`), `Ru-106 -> Rh-106` (`~5.0 min`), `Co-60` (`None`).
    pub fn prompt_equilibrium_age_s(&self) -> Option<f64> {
        const MAX_EQUILIBRIUM_DAUGHTER_HL_S: f64 = 30.0 * 86_400.0;
        let parent_hl = self.half_life_s().value;
        if !parent_hl.is_finite() || parent_hl <= 0.0 {
            return None;
        }

        let mut visited = std::collections::HashSet::new();
        let mut queue = std::collections::VecDeque::new();
        visited.insert(self.id());
        for br in self.daughters() {
            if br.branching_pct >= 0.01
                && let Some(d_id) = br.daughter
                && visited.insert(d_id)
            {
                queue.push_back(d_id);
            }
        }

        let mut max_short_hl = 0.0_f64;
        while let Some(cur) = queue.pop_front() {
            let Some(rec) = self.db.get(cur) else {
                continue;
            };
            let d_hl = rec.half_life_s().value;
            if !d_hl.is_finite()
                || d_hl <= 0.0
                || d_hl > MAX_EQUILIBRIUM_DAUGHTER_HL_S
                || parent_hl < 100.0 * d_hl
            {
                continue;
            }
            if d_hl > max_short_hl {
                max_short_hl = d_hl;
            }
            for br in rec.daughters() {
                if br.branching_pct >= 0.01
                    && let Some(next_id) = br.daughter
                    && visited.insert(next_id)
                {
                    queue.push_back(next_id);
                }
            }
        }

        (max_short_hl > 0.0).then_some(10.0 * max_short_hl)
    }
}

/// Compact, indexed in-memory nuclide decay, emission, cross-section, and fission-yield database.
pub struct DecayDb {
    strings: String,
    nuclides: Vec<NuclideEntry>,
    branches: Vec<BranchEntry>,
    parents: Vec<ParentLink>,
    emissions: Vec<EmissionEntry>,
    /// Sorted by `(parent, kind, spectrum, product)` for `O(log M)` fission-yield queries.
    fission_yields: Vec<FissionYieldRef>,
    /// Pre-sorted `(energy_kev, nuclide_idx, emission_idx)` for `O(log M)` energy queries.
    energy_index: Vec<(f64, u32, u32)>,
}

impl fmt::Debug for DecayDb {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("DecayDb")
            .field("nuclides", &self.nuclides.len())
            .field("emissions", &self.emissions.len())
            .field("fission_yields", &self.fission_yields.len())
            .finish()
    }
}

impl DecayDb {
    /// Load the embedded full-chart combined database (LNHB/DDEP + IAEA LiveChart ENSDF/NUBASE2020
    /// + NIST NCNR thermal neutron cross sections + IAEA fission product yields).
    #[cfg(feature = "emissions")]
    pub fn all() -> &'static Self {
        static DB: OnceLock<DecayDb> = OnceLock::new();
        DB.get_or_init(|| {
            const BYTES: &[u8] = include_bytes!("../data/all.nucdb");
            Self::from_compressed_bytes(BYTES).expect("embedded all.nucdb is valid")
        })
    }

    /// Decode a zlib-compressed `.nucdb` byte slice.
    #[cfg(feature = "emissions")]
    pub fn from_compressed_bytes(bytes: &[u8]) -> Result<Self, DecayDbError> {
        let raw = miniz_oxide::inflate::decompress_to_vec_zlib(bytes)
            .map_err(|_| DecayDbError::DecompressFailed)?;
        Self::from_raw_bytes(&raw)
    }

    /// Decode an uncompressed `NUCDB002` binary payload.
    pub fn from_raw_bytes(bytes: &[u8]) -> Result<Self, DecayDbError> {
        let mut r = Reader::new(bytes);
        let magic = r.take(8)?;
        if magic != MAGIC {
            return Err(DecayDbError::InvalidMagic);
        }

        let nuclide_count = r.u32()? as usize;
        let branch_count = r.u32()? as usize;
        let parent_count = r.u32()? as usize;
        let emission_count = r.u32()? as usize;
        let fission_yield_count = r.u32()? as usize;
        let string_table_bytes = r.u32()? as usize;

        let str_bytes = r.take(string_table_bytes)?;
        let strings = std::str::from_utf8(str_bytes)
            .map_err(|_| DecayDbError::InvalidUtf8)?
            .to_owned();

        let mut nuclides = Vec::with_capacity(nuclide_count);
        for _ in 0..nuclide_count {
            let raw_id = r.u32()?;
            let id = NuclideId::from_raw(raw_id).ok_or(DecayDbError::InvalidNuclideId(raw_id))?;
            let source = DataSource::from_u8(r.u8()?);
            let _flags = r.u8()?;
            let cit_len = r.u16()?;
            let cit_off = r.u32()?;
            let jp_len = r.u16()?;
            let jp_off = r.u32()?;
            let half_life_s = r.uncertain_f64()?;
            let atomic_mass_u = r.uncertain_f64()?;
            let specific_activity_bq_per_g = r.uncertain_f64()?;
            let excitation_kev = r.uncertain_f64()?;
            let mass_excess_kev = r.uncertain_f64()?;
            let binding_energy_per_nucleon_kev = r.uncertain_f64()?;
            let natural_abundance_pct = r.uncertain_f64()?;
            let q_beta_minus_kev = r.uncertain_f64()?;
            let q_alpha_kev = r.uncertain_f64()?;
            let q_ec_kev = r.uncertain_f64()?;
            let s_n_kev = r.uncertain_f64()?;
            let s_p_kev = r.uncertain_f64()?;
            let thermal_absorption_barns = r.uncertain_f64()?;
            let thermal_scattering_barns = r.uncertain_f64()?;
            let daughter_start = r.u32()?;
            let daughter_len = r.u16()?;
            let parent_start = r.u32()?;
            let parent_len = r.u16()?;
            let emission_start = r.u32()?;
            let emission_len = r.u32()?;

            let citation = StrSpan {
                off: cit_off,
                len: cit_len,
            };
            let spin_parity = StrSpan {
                off: jp_off,
                len: jp_len,
            };
            validate_span(&strings, citation)?;
            validate_span(&strings, spin_parity)?;
            if (daughter_start as usize) + (daughter_len as usize) > branch_count
                || (parent_start as usize) + (parent_len as usize) > parent_count
                || (emission_start as usize) + (emission_len as usize) > emission_count
            {
                return Err(DecayDbError::OutOfBounds);
            }

            nuclides.push(NuclideEntry {
                id,
                source,
                citation,
                spin_parity,
                half_life_s,
                atomic_mass_u,
                specific_activity_bq_per_g,
                excitation_kev,
                mass_excess_kev,
                binding_energy_per_nucleon_kev,
                natural_abundance_pct,
                q_beta_minus_kev,
                q_alpha_kev,
                q_ec_kev,
                s_n_kev,
                s_p_kev,
                thermal_absorption_barns,
                thermal_scattering_barns,
                daughter_start,
                daughter_len,
                parent_start,
                parent_len,
                emission_start,
                emission_len,
            });
        }

        let mut branches = Vec::with_capacity(branch_count);
        for _ in 0..branch_count {
            let raw_d = r.u32()?;
            let daughter = if raw_d == 0 {
                None
            } else {
                Some(NuclideId::from_raw(raw_d).ok_or(DecayDbError::InvalidNuclideId(raw_d))?)
            };
            let branching_pct = r.f64()?;
            let mode_off = r.u32()?;
            let mode_len = r.u16()?;
            let mode = StrSpan {
                off: mode_off,
                len: mode_len,
            };
            validate_span(&strings, mode)?;
            branches.push(BranchEntry {
                daughter,
                branching_pct,
                mode,
            });
        }

        let mut parents = Vec::with_capacity(parent_count);
        for _ in 0..parent_count {
            let raw_p = r.u32()?;
            let parent = NuclideId::from_raw(raw_p).ok_or(DecayDbError::InvalidNuclideId(raw_p))?;
            let branching_pct = r.f64()?;
            parents.push(ParentLink {
                parent,
                branching_pct,
            });
        }

        let mut emissions = Vec::with_capacity(emission_count);
        for _ in 0..emission_count {
            let e = r.f64()?;
            let e_err = r.f64()?;
            let i = r.f64()?;
            let i_err = r.f64()?;
            let kind = EmissionKind::from_u8(r.u8()?);
            let origin_len = r.u16()?;
            let origin_off = r.u32()?;
            let origin = StrSpan {
                off: origin_off,
                len: origin_len,
            };
            validate_span(&strings, origin)?;
            emissions.push(EmissionEntry {
                energy_kev: Uncertain::from_opt(e, Some(e_err)),
                intensity_pct: Uncertain::from_opt(i, Some(i_err)),
                kind,
                origin,
            });
        }

        let mut fission_yields = Vec::with_capacity(fission_yield_count);
        for _ in 0..fission_yield_count {
            let raw_p = r.u32()?;
            let parent = NuclideId::from_raw(raw_p).ok_or(DecayDbError::InvalidNuclideId(raw_p))?;
            let raw_d = r.u32()?;
            let product =
                NuclideId::from_raw(raw_d).ok_or(DecayDbError::InvalidNuclideId(raw_d))?;
            let kind = FissionYieldKind::from_u8(r.u8()?).ok_or(DecayDbError::OutOfBounds)?;
            let spectrum = NeutronSpectrum::from_u8(r.u8()?).ok_or(DecayDbError::OutOfBounds)?;
            let yield_fraction = r.uncertain_f64()?;
            fission_yields.push(FissionYieldRef {
                parent,
                product,
                kind,
                spectrum,
                yield_fraction,
            });
        }

        let mut energy_index = Vec::with_capacity(emission_count);
        for (nuc_idx, nuc) in nuclides.iter().enumerate() {
            let start = nuc.emission_start as usize;
            let end = start + nuc.emission_len as usize;
            for (rel, em) in emissions[start..end].iter().enumerate() {
                if em.energy_kev.value.is_finite() {
                    energy_index.push((em.energy_kev.value, nuc_idx as u32, (start + rel) as u32));
                }
            }
        }
        energy_index.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));

        Ok(Self {
            strings,
            nuclides,
            branches,
            parents,
            emissions,
            fission_yields,
            energy_index,
        })
    }

    /// Number of nuclides (ground states + isomers) in the database.
    pub fn len(&self) -> usize {
        self.nuclides.len()
    }

    /// Returns `true` if the database contains no nuclide records.
    pub fn is_empty(&self) -> bool {
        self.nuclides.is_empty()
    }

    /// Total number of discrete emission lines across all nuclides.
    pub fn emission_count(&self) -> usize {
        self.emissions.len()
    }

    /// Total number of fission product yield entries in the database.
    pub fn fission_yield_count(&self) -> usize {
        self.fission_yields.len()
    }

    /// Return all fission product yields for `(parent, kind, spectrum)` sorted by product [`NuclideId`].
    pub fn fission_yields(
        &self,
        parent: NuclideId,
        kind: FissionYieldKind,
        spectrum: NeutronSpectrum,
    ) -> &[FissionYieldRef] {
        let key = (parent, kind, spectrum);
        let start = self
            .fission_yields
            .partition_point(|fy| (fy.parent, fy.kind, fy.spectrum) < key);
        let end = start
            + self.fission_yields[start..]
                .partition_point(|fy| (fy.parent, fy.kind, fy.spectrum) == key);
        &self.fission_yields[start..end]
    }

    /// Look up the fission product yield (fraction per fission) for a specific
    /// `(parent, product, kind, spectrum)` in `O(log M)`.
    pub fn fission_yield(
        &self,
        parent: NuclideId,
        product: NuclideId,
        kind: FissionYieldKind,
        spectrum: NeutronSpectrum,
    ) -> Option<Uncertain<f64>> {
        let slice = self.fission_yields(parent, kind, spectrum);
        let idx = slice.binary_search_by_key(&product, |fy| fy.product).ok()?;
        Some(slice[idx].yield_fraction)
    }

    /// Look up a nuclide record by [`NuclideId`] in `O(log N)`.
    pub fn get(&self, id: NuclideId) -> Option<NuclideRecordRef<'_>> {
        let idx = self.nuclides.binary_search_by_key(&id, |n| n.id).ok()?;
        Some(NuclideRecordRef {
            db: self,
            entry: &self.nuclides[idx],
        })
    }

    /// Parse `name` (e.g. `"Cs-137"`, `"Ba-137m"`) and look up its record.
    pub fn get_by_name(&self, name: &str) -> Option<NuclideRecordRef<'_>> {
        let id = NuclideId::parse(name).ok()?;
        self.get(id)
    }

    /// Iterate over all nuclide records sorted by [`NuclideId`].
    pub fn iter(&self) -> impl ExactSizeIterator<Item = NuclideRecordRef<'_>> {
        self.nuclides
            .iter()
            .map(move |entry| NuclideRecordRef { db: self, entry })
    }

    /// Find all emissions with `min_kev <= energy_kev <= max_kev` matching `filter`.
    pub fn emissions_in_range<'a>(
        &'a self,
        min_kev: f64,
        max_kev: f64,
        filter: EmissionFilter<'_>,
    ) -> Vec<EmissionMatch<'a>> {
        if min_kev > max_kev {
            return Vec::new();
        }
        let start = self.energy_index.partition_point(|&(e, _, _)| e < min_kev);
        let mut out = Vec::new();
        for &(e, nuc_idx, em_idx) in &self.energy_index[start..] {
            if e > max_kev {
                break;
            }
            let em = &self.emissions[em_idx as usize];
            if let Some(min_i) = filter.min_intensity_pct
                && em.intensity_pct.value < min_i
            {
                continue;
            }
            if let Some(kinds) = filter.kinds
                && !kinds.contains(&em.kind)
            {
                continue;
            }
            let nuc = &self.nuclides[nuc_idx as usize];
            out.push(EmissionMatch {
                nuclide: nuc.id,
                source: nuc.source,
                emission: EmissionRef {
                    energy_kev: em.energy_kev,
                    intensity_pct: em.intensity_pct,
                    kind: em.kind,
                    origin: self.str_at(em.origin),
                },
            });
        }
        out
    }

    /// Find all emissions within `center_kev ± half_width_kev`.
    pub fn emissions_in_window<'a>(
        &'a self,
        center_kev: f64,
        half_width_kev: f64,
        filter: EmissionFilter<'_>,
    ) -> Vec<EmissionMatch<'a>> {
        let hw = half_width_kev.abs();
        self.emissions_in_range(center_kev - hw, center_kev + hw, filter)
    }

    /// Return all metastable isomers (`isomer >= 1`) of the same `(Z, A)` present in the database.
    pub fn isomers_of(&self, id: NuclideId) -> Vec<NuclideId> {
        let base = id.ground_state().to_raw();
        let start = self.nuclides.partition_point(|n| n.id.to_raw() <= base);
        let mut out = Vec::new();
        for nuc in &self.nuclides[start..] {
            if nuc.id.z() != id.z() || nuc.id.a() != id.a() {
                break;
            }
            if !nuc.id.is_ground_state() {
                out.push(nuc.id);
            }
        }
        out
    }

    /// Traverse the decay chain starting at `start` (BFS), following daughters with
    /// `branching_pct >= min_branching_pct`.
    pub fn decay_chain(&self, start: NuclideId, min_branching_pct: f64) -> Vec<NuclideId> {
        self.walk_decay_chain(start, min_branching_pct, false)
    }

    /// Thorough decay-chain traversal: like [`Self::decay_chain`], but whenever a non-isomeric
    /// decay reaches a ground-state daughter `(Z, A)`, also includes any metastable isomers
    /// `(Z, A, m)` present in the database (e.g. `Th-234 -> Pa-234m`, `Cs-137 -> Ba-137m`,
    /// `Mo-99 -> Tc-99m`).
    pub fn decay_chain_with_isomers(
        &self,
        start: NuclideId,
        min_branching_pct: f64,
    ) -> Vec<NuclideId> {
        self.walk_decay_chain(start, min_branching_pct, true)
    }

    fn walk_decay_chain(
        &self,
        start: NuclideId,
        min_branching_pct: f64,
        include_daughter_isomers: bool,
    ) -> Vec<NuclideId> {
        use std::collections::{HashSet, VecDeque};

        let mut visited = HashSet::new();
        let mut queue = VecDeque::new();
        let mut order = Vec::new();

        if visited.insert(start) {
            queue.push_back(start);
        }
        while let Some(cur) = queue.pop_front() {
            order.push(cur);
            if let Some(rec) = self.get(cur) {
                for br in rec.daughters() {
                    if br.branching_pct < min_branching_pct {
                        continue;
                    }
                    if let Some(d_id) = br.daughter {
                        let is_it = br.mode.eq_ignore_ascii_case("IT")
                            || br.mode.eq_ignore_ascii_case("I.T.");
                        if include_daughter_isomers && !is_it && d_id.is_ground_state() {
                            for iso in self.isomers_of(d_id) {
                                if visited.insert(iso) {
                                    queue.push_back(iso);
                                }
                            }
                        }
                        if visited.insert(d_id) {
                            queue.push_back(d_id);
                        }
                    }
                }
            }
        }
        order
    }

    fn str_at(&self, span: StrSpan) -> &str {
        let s = span.off as usize;
        let e = s + span.len as usize;
        &self.strings[s..e]
    }
}

fn validate_span(strings: &str, span: StrSpan) -> Result<(), DecayDbError> {
    let s = span.off as usize;
    let e = s + span.len as usize;
    if e > strings.len() || !strings.is_char_boundary(s) || !strings.is_char_boundary(e) {
        return Err(DecayDbError::OutOfBounds);
    }
    Ok(())
}

struct Reader<'a> {
    buf: &'a [u8],
    pos: usize,
}

impl<'a> Reader<'a> {
    const fn new(buf: &'a [u8]) -> Self {
        Self { buf, pos: 0 }
    }

    fn take(&mut self, n: usize) -> Result<&'a [u8], DecayDbError> {
        let end = self.pos.checked_add(n).ok_or(DecayDbError::Truncated)?;
        if end > self.buf.len() {
            return Err(DecayDbError::Truncated);
        }
        let slice = &self.buf[self.pos..end];
        self.pos = end;
        Ok(slice)
    }

    fn u8(&mut self) -> Result<u8, DecayDbError> {
        Ok(self.take(1)?[0])
    }

    fn u16(&mut self) -> Result<u16, DecayDbError> {
        let b = self.take(2)?;
        Ok(u16::from_le_bytes([b[0], b[1]]))
    }

    fn u32(&mut self) -> Result<u32, DecayDbError> {
        let b = self.take(4)?;
        Ok(u32::from_le_bytes([b[0], b[1], b[2], b[3]]))
    }

    fn f64(&mut self) -> Result<f64, DecayDbError> {
        let b = self.take(8)?;
        Ok(f64::from_le_bytes([
            b[0], b[1], b[2], b[3], b[4], b[5], b[6], b[7],
        ]))
    }

    fn uncertain_f64(&mut self) -> Result<Uncertain<f64>, DecayDbError> {
        let val = self.f64()?;
        let err = self.f64()?;
        Ok(Uncertain::from_opt(val, Some(err)))
    }
}

#[cfg(all(test, feature = "emissions"))]
mod tests {
    use super::*;

    #[test]
    fn all_db_loads_full_chart_metadata_cross_sections_and_fission_yields() {
        let db = DecayDb::all();
        assert_eq!(
            db.len(),
            1_749,
            "expected 1749 ndata nuclides, got {}",
            db.len()
        );
        assert!(db.emission_count() > 200_000);
        assert!(db.fission_yield_count() > 10_000);

        // DDEP priority preserved for Cs-137 + enriched metadata
        let cs137 = db.get_by_name("Cs-137").expect("Cs-137 present");
        assert_eq!(cs137.source(), DataSource::Ddep);
        assert!(cs137.citation().contains("LNHB"));
        assert!((cs137.half_life_s().value - 9.473e8).abs() < 1e6);
        assert!(cs137.emissions().any(|e| {
            e.kind == EmissionKind::BetaMinus
                && (e.energy_kev.value - 514.03).abs() < 1.0
                && (e.intensity_pct.value - 94.7).abs() < 0.2
        }));
        // Cs-137 Q(beta-) ≈ 1175.63 keV (AME2020)
        let qbm = cs137.q_beta_minus_kev().expect("Cs-137 Q_beta-");
        assert!((qbm.value - 1175.63).abs() < 2.0, "got Q_beta- = {qbm}");
        assert_eq!(cs137.spin_parity(), "7/2+");

        // Metastable isomer metadata: Ba-137m excitation energy ≈ 661.66 keV, Jπ = 11/2-, I_γ = 89.9%
        let ba137m = db.get_by_name("Ba-137m").expect("Ba-137m present");
        assert!((ba137m.excitation_kev().value - 661.66).abs() < 0.5);
        assert_eq!(ba137m.spin_parity(), "11/2-");
        assert!(ba137m.emissions().any(|e| {
            e.kind == EmissionKind::Gamma
                && (e.energy_kev.value - 661.657).abs() < 0.02
                && (e.intensity_pct.value - 89.9).abs() < 0.2
        }));

        // ENSDF isomer evaluation present (Ag-109m 88.034 keV IT gamma)
        let ag109m = db.get_by_name("Ag-109m").expect("Ag-109m present");
        assert_eq!(ag109m.source(), DataSource::Ensdf);
        assert!(ag109m
            .emissions()
            .any(|e| e.kind == EmissionKind::Gamma && (e.energy_kev.value - 88.0336).abs() < 0.05));

        // Co-60 spin-parity and U-235 natural abundance (~0.7204%)
        let co60 = db.get_by_name("Co-60").expect("Co-60 present");
        assert_eq!(co60.spin_parity(), "5+");
        let u235_rec = db.get_by_name("U-235").expect("U-235 present");
        let ab = u235_rec.natural_abundance_pct().expect("U-235 abundance");
        assert!((ab.value - 0.7204).abs() < 0.02, "got U-235 abundance {ab}");

        // NIST NCNR 2200 m/s thermal neutron absorption cross sections (Sears 1992)
        let cd113 = db.get_by_name("Cd-113").unwrap();
        assert!((cd113.thermal_absorption_barns().unwrap().value - 20600.0).abs() < 500.0);
        let eu151 = db.get_by_name("Eu-151").unwrap();
        assert!((eu151.thermal_absorption_barns().unwrap().value - 9100.0).abs() < 200.0);
        let in115 = db.get_by_name("In-115").unwrap();
        assert!((in115.thermal_absorption_barns().unwrap().value - 202.0).abs() < 10.0);
        let te123 = db.get_by_name("Te-123").unwrap();
        assert!((te123.thermal_absorption_barns().unwrap().value - 418.0).abs() < 20.0);

        // IAEA LiveChart fission yields for U-235(n_th, f): Cs-137 ≈ 6.19%, Xe-135 ≈ 6.54%
        let u235_id = NuclideId::parse("U-235").unwrap();
        let cs137_id = NuclideId::parse("Cs-137").unwrap();
        let xe135_id = NuclideId::parse("Xe-135").unwrap();
        let fy_cs = db
            .fission_yield(
                u235_id,
                cs137_id,
                FissionYieldKind::Cumulative,
                NeutronSpectrum::Thermal,
            )
            .expect("U-235 -> Cs-137 thermal cumulative FY");
        assert!(
            (fy_cs.value - 0.0619).abs() < 0.003,
            "got FY(Cs-137)={fy_cs}"
        );
        let fy_xe = db
            .fission_yield(
                u235_id,
                xe135_id,
                FissionYieldKind::Cumulative,
                NeutronSpectrum::Thermal,
            )
            .expect("U-235 -> Xe-135 thermal cumulative FY");
        assert!(
            (fy_xe.value - 0.0654).abs() < 0.005,
            "got FY(Xe-135)={fy_xe}"
        );

        // Energy-window lookup finds Ba-137m 661.7 keV gamma, and Cs-137 feeds Ba-137m (94.7%)
        let ba137m_id = NuclideId::parse("Ba-137m").unwrap();
        let hits = db.emissions_in_window(
            661.66,
            0.5,
            EmissionFilter {
                min_intensity_pct: Some(50.0),
                kinds: Some(&[EmissionKind::Gamma]),
            },
        );
        assert!(hits.iter().any(|h| h.nuclide == ba137m_id));
        assert!(
            cs137
                .daughters()
                .any(|b| b.daughter == Some(ba137m_id) && (b.branching_pct - 94.7).abs() < 0.1)
        );
        assert!(!cs137.has_photons());
        assert!(cs137.has_chain_photons());
        assert!(cs137.prompt_equilibrium_age_s().is_some());

        // Dynamic decay chain traversal for Th-232 and U-238 (including Pa-234m via Th-234)
        let th232 = NuclideId::parse("Th-232").unwrap();
        let chain = db.decay_chain(th232, 0.1);
        assert!(chain.contains(&NuclideId::parse("Ac-228").unwrap()));
        assert!(chain.contains(&NuclideId::parse("Tl-208").unwrap()));
        assert!(chain.contains(&NuclideId::parse("Pb-208").unwrap()));
        let u238_chain = db.decay_chain(NuclideId::parse("U-238").unwrap(), 0.1);
        assert!(u238_chain.contains(&NuclideId::parse("Pa-234m").unwrap()));

        // Cs-137 has beta- lines; Ba-137m has IT gamma, X-rays, conversion electrons, and Auger electrons
        assert!(cs137.emissions().any(|e| e.kind == EmissionKind::BetaMinus));
        assert!(ba137m
            .emissions()
            .any(|e| e.kind == EmissionKind::ConversionElectron));
        assert!(ba137m.emissions().any(|e| e.kind == EmissionKind::Auger));

        let na22_rec = db.get_by_name("Na-22").unwrap();
        assert!(na22_rec
            .emissions()
            .any(|e| e.kind == EmissionKind::BetaPlus));
        assert!(na22_rec
            .emissions()
            .any(|e| e.kind == EmissionKind::Annihilation));

        // Typed DecayModeKind classification
        assert!(cs137
            .daughters()
            .any(|b| b.mode_kind() == DecayModeKind::BetaMinus));
        assert!(ba137m
            .daughters()
            .any(|b| b.mode_kind() == DecayModeKind::IsomericTransition));

        // Unified Nuclide <-> DecayDb values
        use crate::decay::TotalDecay;
        use crate::{ChemElement, Isotope, Nuclide};
        let cs137_nuc = Nuclide::new("Cs-137").unwrap();
        assert_eq!(cs137_nuc.decay_record(db).unwrap().id(), cs137.id());
        assert!((cs137_nuc.half_life::<TotalDecay>() - cs137.half_life_s().value).abs() < 1.0);
        assert!((cs137_nuc.am() - cs137.atomic_mass_u().value).abs() < 1e-6);
    }

    fn assert_db_integrity(db: &DecayDb, allow_fission_none: bool) {
        use std::collections::{HashMap, HashSet};

        let mut adj: HashMap<NuclideId, Vec<NuclideId>> = HashMap::with_capacity(db.len());
        let mut all_ids: HashSet<NuclideId> = HashSet::with_capacity(db.len());

        for rec in db.iter() {
            let id = rec.id();
            assert!(all_ids.insert(id), "duplicate NuclideId {id}");
            assert!(!rec.citation().trim().is_empty(), "{id} has empty citation");

            let hl = rec.half_life_s().value;
            assert!(
                !hl.is_finite() || hl > 0.0,
                "{id} has non-positive half-life {hl}"
            );
            let am = rec.atomic_mass_u().value;
            assert!(
                !am.is_finite() || am > 0.0,
                "{id} has non-positive atomic mass {am}"
            );
            let sa = rec.specific_activity_bq_per_g().value;
            assert!(
                !sa.is_finite() || sa >= 0.0,
                "{id} has negative specific activity {sa}"
            );

            let mut prev_e = 0.0_f64;
            let mut seen_ems: HashSet<(i64, i64, EmissionKind, &str)> = HashSet::new();
            for em in rec.emissions() {
                let e = em.energy_kev.value;
                let i = em.intensity_pct.value;
                assert!(
                    e.is_finite() && e > 0.0,
                    "{id} has invalid emission energy {e}"
                );
                assert!(
                    i.is_finite() && i > 0.0,
                    "{id} has invalid emission intensity {i}"
                );
                assert!(e >= prev_e, "{id} has unsorted emissions ({e} < {prev_e})");
                prev_e = e;
                assert!(
                    !em.origin.trim().is_empty(),
                    "{id} has empty emission origin"
                );

                let key = (
                    (e * 1e4).round() as i64,
                    (i * 1e6).round() as i64,
                    em.kind,
                    em.origin,
                );
                assert!(seen_ems.insert(key), "{id} has duplicate emission {key:?}");
            }

            let mut nexts = Vec::new();
            for br in rec.daughters() {
                assert!(
                    br.branching_pct.is_finite() && br.branching_pct >= 0.0,
                    "{id} has invalid branching_pct {}",
                    br.branching_pct
                );
                match br.daughter {
                    None => {
                        let is_sf = br.mode.to_ascii_uppercase().contains("SF");
                        assert!(
                            allow_fission_none && is_sf,
                            "{id} has unexpected None daughter for mode {:?}",
                            br.mode
                        );
                    }
                    Some(d_id) => {
                        assert_ne!(
                            d_id, id,
                            "{id} has self-loop decay branch (mode={:?})",
                            br.mode
                        );
                        nexts.push(d_id);
                    }
                }
            }
            adj.insert(id, nexts);
        }

        // 3-color DFS cycle detection (0 = unvisited, 1 = visiting, 2 = done)
        let mut color: HashMap<NuclideId, u8> = HashMap::with_capacity(all_ids.len());
        fn dfs(
            u: NuclideId,
            adj: &HashMap<NuclideId, Vec<NuclideId>>,
            all_ids: &HashSet<NuclideId>,
            color: &mut HashMap<NuclideId, u8>,
        ) {
            color.insert(u, 1);
            if let Some(nbrs) = adj.get(&u) {
                for &v in nbrs {
                    match color.get(&v).copied().unwrap_or(0) {
                        1 => panic!("decay-chain cycle detected: {u} -> {v}"),
                        0 if all_ids.contains(&v) => dfs(v, adj, all_ids, color),
                        _ => {}
                    }
                }
            }
            color.insert(u, 2);
        }

        for &id in &all_ids {
            if color.get(&id).copied().unwrap_or(0) == 0 {
                dfs(id, &adj, &all_ids, &mut color);
            }
        }
    }

    #[test]
    fn all_db_integrity_and_acyclic() {
        let db = DecayDb::all();
        assert_db_integrity(db, true);

        // Verify metastable IT isomers decay to their ground states without self-looping
        for (iso_name, gs_name) in [
            ("Ba-137m", "Ba-137"),
            ("Ag-109m", "Ag-109"),
            ("Tm-162m", "Tm-162"),
        ] {
            let iso = db
                .get_by_name(iso_name)
                .unwrap_or_else(|| panic!("{iso_name} missing"));
            let gs_id = NuclideId::parse(gs_name).unwrap();
            assert!(
                iso.daughters()
                    .any(|b| b.daughter == Some(gs_id) && b.mode.eq_ignore_ascii_case("IT")),
                "{iso_name} should have IT branch to {gs_name}"
            );
        }
    }

    #[test]
    fn emission_kind_helpers_and_display() {
        assert!(EmissionKind::Gamma.is_photon());
        assert!(EmissionKind::XRay.is_photon());
        assert!(EmissionKind::Annihilation.is_photon());
        assert!(!EmissionKind::Alpha.is_photon());
        assert!(EmissionKind::Alpha.is_charged_particle());
        assert!(EmissionKind::Auger.is_charged_particle());
        assert!(!EmissionKind::Gamma.is_charged_particle());

        for kind in [
            EmissionKind::Gamma,
            EmissionKind::XRay,
            EmissionKind::Alpha,
            EmissionKind::BetaMinus,
            EmissionKind::BetaPlus,
            EmissionKind::Annihilation,
            EmissionKind::ConversionElectron,
            EmissionKind::Auger,
        ] {
            let s = kind.to_string();
            assert_eq!(s.parse::<EmissionKind>().unwrap(), kind);
            assert!(!kind.symbol().is_empty());
        }
        assert_eq!(EmissionKind::parse("β-"), Some(EmissionKind::BetaMinus));
        assert_eq!(EmissionKind::parse("annihilation"), Some(EmissionKind::Annihilation));
        assert_eq!(EmissionKind::parse("xray"), Some(EmissionKind::XRay));
        assert_eq!(EmissionKind::parse("unknown"), None);

        assert_eq!(DataSource::Ddep.to_string(), "DDEP");
        assert_eq!(DataSource::Ensdf.to_string(), "ENSDF");
        assert_eq!(DataSource::Nubase.to_string(), "NUBASE");
        assert_eq!(DataSource::Other(9).to_string(), "Other");
        assert_eq!(DecayModeKind::BetaMinus.to_string(), "β⁻");

        let db = DecayDb::all();
        let cs137 = db.get_by_name("Cs-137").unwrap();
        let ba137m = db.get_by_name("Ba-137m").unwrap();
        assert!(!cs137.has_photons());
        assert!(cs137.has_chain_photons());
        assert!(ba137m.has_photons());
        assert!(ba137m.has_emission_kind(EmissionKind::Gamma));

        let hits = db.emissions_in_window(661.66, 1.0, EmissionFilter::photons());
        assert!(hits.iter().all(|h| h.emission.kind.is_photon()));
        assert!(hits.iter().any(|h| h.nuclide == ba137m.id()));

        let cf252_id = NuclideId::parse("Cf-252").unwrap();
        let sf_yields = db.fission_yields(
            cf252_id,
            FissionYieldKind::Cumulative,
            NeutronSpectrum::Spontaneous,
        );
        assert!(
            sf_yields.len() > 200,
            "expected Cf-252 spontaneous fission yields, got {}",
            sf_yields.len()
        );
        let cs137_sf = db
            .fission_yield(
                cf252_id,
                cs137.id(),
                FissionYieldKind::Cumulative,
                NeutronSpectrum::Spontaneous,
            )
            .unwrap();
        assert!((0.05..=0.07).contains(&cs137_sf.value), "Cf-252 -> Cs-137 SF yield={}", cs137_sf.value);
    }
}
