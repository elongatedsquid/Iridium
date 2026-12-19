//! Compact, isomer-aware nuclide identifiers (`(Z, A, isomer)`) and string parsing.

use std::fmt;
use std::str::FromStr;

use crate::element::Element;
use crate::nstruct::Nuclide;
use crate::nuclidedata::index::SYMBOL;
use crate::nuclidedata::lang::{Lang, NAME_DE, NAME_EN, NAME_ES, NAME_FR, NAME_PL, NAME_RU};

/// Error returned when parsing a [`NuclideId`] from a string.
#[non_exhaustive]
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum NuclideIdError {
    /// Input string was empty or whitespace-only.
    Empty,
    /// Element symbol or name could not be matched to any known element (`Z = 1..=118`).
    UnknownElement(String),
    /// Mass number `A` could not be parsed as a valid integer.
    InvalidMassNumber(String),
    /// Metastable isomer suffix (e.g. `m`, `m1`, `m2`) was malformed or out of range.
    InvalidIsomer(String),
    /// Nucleon count `(z, a)` is physically invalid (e.g. `z == 0`, `z > 118`, or `a < z`).
    InvalidNucleonCount {
        /// Atomic number `Z` (proton count).
        z: u8,
        /// Mass number `A` (total nucleon count).
        a: u16,
    },
    /// Input string did not match any supported nuclide notation.
    InvalidFormat(String),
}

impl fmt::Display for NuclideIdError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Empty => write!(f, "empty nuclide identifier"),
            Self::UnknownElement(s) => write!(f, "unknown element symbol {s:?}"),
            Self::InvalidMassNumber(s) => write!(f, "invalid mass number {s:?}"),
            Self::InvalidIsomer(s) => write!(f, "invalid isomer designator {s:?}"),
            Self::InvalidNucleonCount { z, a } => {
                write!(f, "invalid nucleon count: Z={z}, A={a}")
            }
            Self::InvalidFormat(s) => write!(f, "invalid nuclide format {s:?}"),
        }
    }
}

impl std::error::Error for NuclideIdError {}

/// Compact, isomer-aware nuclide identifier `(Z, A, isomer)`.
///
/// Packed into a `u32` as `(Z << 24) | (A << 8) | isomer`, so `Ord` sorts
/// naturally by atomic number, mass number, and isomer level (`0` = ground
/// state, `1` = `m` / `m1`, `2` = `m2`, ...).
#[derive(Copy, Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct NuclideId(u32);

impl NuclideId {
    /// Construct a validated `NuclideId` from atomic number `z` (1..=118),
    /// mass number `a` (`a >= z`), and isomer level (`0` = ground state).
    pub const fn new(z: u8, a: u16, isomer: u8) -> Option<Self> {
        if z == 0 || (z as usize) > SYMBOL.len() || a < (z as u16) {
            return None;
        }
        Some(Self(
            ((z as u32) << 24) | ((a as u32) << 8) | (isomer as u32),
        ))
    }

    /// Construct from a raw packed `u32`, validating bounds.
    pub const fn from_raw(raw: u32) -> Option<Self> {
        let z = (raw >> 24) as u8;
        let a = ((raw >> 8) & 0xFFFF) as u16;
        let isomer = (raw & 0xFF) as u8;
        Self::new(z, a, isomer)
    }

    /// Return the raw packed `u32` representation.
    pub const fn to_raw(self) -> u32 {
        self.0
    }

    /// Encode in standard nuclear-engineering `ZZZAAAM` format (e.g. `Cs-137` -> `551370`,
    /// `Ba-137m` -> `561371`). Returns `None` if `isomer > 9` or `a > 999`.
    pub const fn to_zzzaaam(self) -> Option<u32> {
        let a = self.a() as u32;
        let iso = self.isomer() as u32;
        if a > 999 || iso > 9 {
            return None;
        }
        Some((self.z() as u32) * 10_000 + a * 10 + iso)
    }

    /// Decode from standard `ZZZAAAM` format (e.g. `551370` -> `Cs-137`, `561371` -> `Ba-137m`).
    pub const fn from_zzzaaam(code: u32) -> Option<Self> {
        let isomer = (code % 10) as u8;
        let a = ((code / 10) % 1_000) as u16;
        let z_u32 = code / 10_000;
        if z_u32 > u8::MAX as u32 {
            return None;
        }
        Self::new(z_u32 as u8, a, isomer)
    }

    /// Canonical hyphenated nuclide name (e.g. `"Cs-137"`, `"Ba-137m"`).
    pub fn to_name(self) -> String {
        self.to_string()
    }

    /// Parse a nuclide name (alias for [`NuclideId::parse`]).
    pub fn from_name(input: &str) -> Result<Self, NuclideIdError> {
        Self::parse(input)
    }

    /// Chemical [`Element`] corresponding to this nuclide's atomic number `Z`.
    pub const fn element(self) -> Element {
        Element::from_protons(self.z())
    }

    /// Atomic number `Z` (1..=118).
    pub const fn z(self) -> u8 {
        (self.0 >> 24) as u8
    }

    /// Mass number `A` (`Z + N`).
    pub const fn a(self) -> u16 {
        ((self.0 >> 8) & 0xFFFF) as u16
    }

    /// Neutron number `N` (`A - Z`).
    pub const fn n(self) -> u16 {
        self.a() - (self.z() as u16)
    }

    /// Isomer level (`0` = ground state, `1` = `m`/`m1`, `2` = `m2`, ...).
    pub const fn isomer(self) -> u8 {
        (self.0 & 0xFF) as u8
    }

    /// True if this is the nuclear ground state (`isomer == 0`).
    pub const fn is_ground_state(self) -> bool {
        self.isomer() == 0
    }

    /// Return the corresponding ground-state `NuclideId`.
    pub const fn ground_state(self) -> Self {
        Self(self.0 & !0xFF)
    }

    /// Chemical element symbol (e.g. `"Cs"`).
    pub fn symbol(self) -> &'static str {
        SYMBOL[(self.z() as usize) - 1]
    }

    /// Chemical element name in the requested language (e.g. `"Cesium"`).
    pub fn element_name(self, lang: Lang) -> &'static str {
        let idx = (self.z() as usize) - 1;
        match lang {
            Lang::En => NAME_EN[idx],
            Lang::Es => NAME_ES[idx],
            Lang::Pl => NAME_PL[idx],
            Lang::De => NAME_DE[idx],
            Lang::Fr => NAME_FR[idx],
            Lang::Ru => NAME_RU[idx],
        }
    }

    /// Look up the corresponding ground-state [`Nuclide`] in the built-in table.
    pub fn to_ground_nuclide(self) -> Option<Nuclide> {
        Nuclide::from_nucleons(self.z() as usize, self.n() as usize)
    }

    /// Parse common nuclide notations:
    /// - `"Cs-137"`, `"Cs137"`, `"137Cs"`, `"137-Cs"`, `"cs-137"`
    /// - `"Ba-137m"`, `"Ba-137m1"`, `"Ba137m"`, `"137mBa"`, `"137Ba-m"`, `"Am-242m2"`
    pub fn parse(input: &str) -> Result<Self, NuclideIdError> {
        let s = input.trim();
        if s.is_empty() {
            return Err(NuclideIdError::Empty);
        }

        // Remove optional '-' separators and classify leading digits vs leading letters.
        let compact: String = s.chars().filter(|&c| c != '-' && c != ' ').collect();
        if compact.is_empty() {
            return Err(NuclideIdError::Empty);
        }

        let first = compact.as_bytes()[0];
        let (sym_part, mass_part, iso_part) = if first.is_ascii_digit() {
            // Mass-first form: "137Cs", "137mBa", "242m2Am", "137Bam"
            let mass_end = compact
                .find(|c: char| !c.is_ascii_digit())
                .ok_or_else(|| NuclideIdError::InvalidFormat(s.to_string()))?;
            let mass = &compact[..mass_end];
            let rest = &compact[mass_end..];

            // Check for isomer right after mass (e.g. "137mBa", "242m2Am"):
            // starts with 'm'/'M' followed by an ASCII letter (element symbol) or digit+letter.
            if let Some((iso, sym)) = split_leading_isomer_before_symbol(rest) {
                (sym, mass, iso)
            } else {
                // Element symbol then optional trailing isomer (e.g. "137Ba", "137Bam", "137Bam1")
                let (sym, iso) = split_symbol_and_trailing_isomer(rest);
                (sym, mass, iso)
            }
        } else if first.is_ascii_alphabetic() {
            // Element-first form: "Cs137", "Ba137m", "Am242m2"
            let sym_end = compact
                .find(|c: char| !c.is_ascii_alphabetic())
                .ok_or_else(|| NuclideIdError::InvalidFormat(s.to_string()))?;
            let sym = &compact[..sym_end];
            let rest = &compact[sym_end..];
            let mass_end = rest
                .find(|c: char| !c.is_ascii_digit())
                .unwrap_or(rest.len());
            let mass = &rest[..mass_end];
            let iso = &rest[mass_end..];
            (sym, mass, iso)
        } else {
            return Err(NuclideIdError::InvalidFormat(s.to_string()));
        };

        let z = lookup_z(sym_part)
            .ok_or_else(|| NuclideIdError::UnknownElement(sym_part.to_string()))?;

        if mass_part.is_empty() {
            return Err(NuclideIdError::InvalidMassNumber(mass_part.to_string()));
        }
        let a = mass_part
            .parse::<u16>()
            .map_err(|_| NuclideIdError::InvalidMassNumber(mass_part.to_string()))?;

        let isomer = parse_isomer(iso_part)?;

        Self::new(z, a, isomer).ok_or(NuclideIdError::InvalidNucleonCount { z, a })
    }
}

fn lookup_z(symbol: &str) -> Option<u8> {
    SYMBOL
        .iter()
        .position(|&sym| sym.eq_ignore_ascii_case(symbol))
        .map(|idx| (idx + 1) as u8)
}

fn parse_isomer(s: &str) -> Result<u8, NuclideIdError> {
    if s.is_empty() {
        return Ok(0);
    }
    let bytes = s.as_bytes();
    if bytes[0] != b'm' && bytes[0] != b'M' {
        return Err(NuclideIdError::InvalidIsomer(s.to_string()));
    }
    if bytes.len() == 1 {
        return Ok(1);
    }
    let level = s[1..]
        .parse::<u8>()
        .map_err(|_| NuclideIdError::InvalidIsomer(s.to_string()))?;
    if level == 0 {
        return Err(NuclideIdError::InvalidIsomer(s.to_string()));
    }
    Ok(level)
}

/// For mass-first forms like `"137mBa"` or `"242m2Am"`, split leading `"m"` / `"m2"`
/// before the element symbol, while avoiding mis-splitting elements starting with `M`
/// like `"99Mo"` or `"54Mn"`.
fn split_leading_isomer_before_symbol(rest: &str) -> Option<(&str, &str)> {
    let bytes = rest.as_bytes();
    if bytes.len() < 2 || (bytes[0] != b'm' && bytes[0] != b'M') {
        return None;
    }
    // If the entire `rest` is a valid element symbol (e.g. "Mo", "Mn", "Mg", "Mt", "Md", "Mc"),
    // it is NOT an isomer prefix.
    if lookup_z(rest).is_some() {
        return None;
    }
    // Check "m<digits><symbol>" first (e.g. "m2Am", "m1Ba")
    let after_m = &rest[1..];
    let digits_len = after_m
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after_m.len());
    if digits_len > 0 {
        let sym = &after_m[digits_len..];
        if !sym.is_empty() && lookup_z(sym).is_some() {
            return Some((&rest[..1 + digits_len], sym));
        }
    }
    // Check "m<symbol>" (e.g. "mBa", "mTc")
    if lookup_z(after_m).is_some() {
        return Some((&rest[..1], after_m));
    }
    None
}

/// For `"Ba"`, `"Bam"`, `"Bam1"`, `"Fm"`, `"Fmm"`: split element symbol and trailing isomer.
fn split_symbol_and_trailing_isomer(rest: &str) -> (&str, &str) {
    // If the whole string is a valid element symbol (e.g. "Am", "Cm", "Fm", "Pm", "Sm", "Tm"),
    // there is no isomer suffix.
    if lookup_z(rest).is_some() {
        return (rest, "");
    }
    // Try longest valid symbol prefix (2 chars then 1 char).
    for prefix_len in [2usize, 1] {
        if rest.len() > prefix_len && rest.is_char_boundary(prefix_len) {
            let sym = &rest[..prefix_len];
            let tail = &rest[prefix_len..];
            if lookup_z(sym).is_some() {
                return (sym, tail);
            }
        }
    }
    (rest, "")
}

impl fmt::Display for NuclideId {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}-{}", self.symbol(), self.a())?;
        match self.isomer() {
            0 => Ok(()),
            1 => write!(f, "m"),
            level => write!(f, "m{level}"),
        }
    }
}

impl FromStr for NuclideId {
    type Err = NuclideIdError;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        Self::parse(s)
    }
}

impl From<Nuclide> for NuclideId {
    fn from(nuc: Nuclide) -> Self {
        let (z, a) = nuc.isotope();
        Self::new(z as u8, a as u16, 0).expect("valid ground-state Nuclide")
    }
}

#[cfg(feature = "serde")]
impl serde::Serialize for NuclideId {
    fn serialize<S: serde::Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        serializer.serialize_str(&self.to_string())
    }
}

#[cfg(feature = "serde")]
impl<'de> serde::Deserialize<'de> for NuclideId {
    fn deserialize<D: serde::Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        let s = String::deserialize(deserializer)?;
        Self::parse(&s).map_err(serde::de::Error::custom)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parse_and_display_ground_and_isomer_notations() {
        let cases = [
            ("Cs-137", 55, 137, 0, "Cs-137"),
            ("Cs137", 55, 137, 0, "Cs-137"),
            ("137Cs", 55, 137, 0, "Cs-137"),
            ("137-Cs", 55, 137, 0, "Cs-137"),
            ("cs-137", 55, 137, 0, "Cs-137"),
            ("Ba-137m", 56, 137, 1, "Ba-137m"),
            ("Ba-137m1", 56, 137, 1, "Ba-137m"),
            ("137mBa", 56, 137, 1, "Ba-137m"),
            ("137Ba-m", 56, 137, 1, "Ba-137m"),
            ("Am-242m2", 95, 242, 2, "Am-242m2"),
            ("242m2Am", 95, 242, 2, "Am-242m2"),
            ("99Mo", 42, 99, 0, "Mo-99"),
            ("99mTc", 43, 99, 1, "Tc-99m"),
            ("241Am", 95, 241, 0, "Am-241"),
            ("257Fm", 100, 257, 0, "Fm-257"),
        ];

        for (input, z, a, iso, display) in cases {
            let id = NuclideId::parse(input).unwrap_or_else(|e| panic!("{input}: {e}"));
            assert_eq!((id.z(), id.a(), id.isomer()), (z, a, iso), "input={input}");
            assert_eq!(id.to_string(), display, "input={input}");
            assert_eq!(NuclideId::from_raw(id.to_raw()), Some(id));
        }
    }

    #[test]
    fn ground_nuclide_roundtrip() {
        let cs137 = Nuclide::new("Cs-137").unwrap();
        let id = NuclideId::from(cs137);
        assert_eq!(id.to_string(), "Cs-137");
        assert!(id.is_ground_state());
        assert_eq!(id.to_ground_nuclide(), Some(cs137));

        let ba137m = NuclideId::parse("Ba-137m").unwrap();
        assert!(!ba137m.is_ground_state());
        assert_eq!(ba137m.ground_state(), NuclideId::parse("Ba-137").unwrap());
        assert_eq!(ba137m.to_ground_nuclide(), Nuclide::new("Ba-137"));
    }

    #[test]
    fn rejects_invalid_ids() {
        assert!(NuclideId::parse("").is_err());
        assert!(NuclideId::parse("Xx-100").is_err());
        assert!(NuclideId::parse("Cs-10").is_err()); // A < Z
        assert!(NuclideId::parse("Ba-137m0").is_err());
        assert!(NuclideId::parse("Ba-137x").is_err());
    }

    #[test]
    fn zzzaaam_and_element_parity() {
        let cs137 = NuclideId::from_name("Cs-137").unwrap();
        assert_eq!(cs137.to_name(), "Cs-137");
        assert_eq!(cs137.element(), Element::Cs);
        assert_eq!(cs137.to_zzzaaam(), Some(551_370));
        assert_eq!(NuclideId::from_zzzaaam(551_370), Some(cs137));

        let ba137m = NuclideId::from_name("Ba-137m").unwrap();
        assert_eq!(ba137m.element(), Element::Ba);
        assert_eq!(ba137m.to_zzzaaam(), Some(561_371));
        assert_eq!(NuclideId::from_zzzaaam(561_371), Some(ba137m));
        assert_eq!(NuclideId::from_zzzaaam(0), None);
    }
}
