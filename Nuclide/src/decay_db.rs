use std::fmt;
#[cfg(any(feature = "emissions-ddep", feature = "emissions-all"))]
use std::sync::OnceLock;

use crate::nuclide_id::NuclideId;
use crate::uncertain::Uncertain;

const MAGIC: &[u8; 8] = b"NUCDB001";

/// Error returned when decoding a `.nucdb` binary database.
#[non_exhaustive]
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum DecayDbError {
    DecompressFailed,
    InvalidMagic,
    Truncated,
    InvalidUtf8,
    InvalidNuclideId(u32),
    OutOfBounds,
}

impl fmt::Display for DecayDbError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::DecompressFailed => write!(f, "failed to zlib-decompress .nucdb stream"),
            Self::InvalidMagic => write!(f, "invalid .nucdb magic header (expected NUCDB001)"),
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
    /// IAEA LiveChart / NUBASE2020 ground-state evaluation (no discrete decay lines).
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
}

/// Classification of a discrete nuclear/atomic decay emission.
#[non_exhaustive]
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub enum EmissionKind {
    Gamma,
    XRay,
    Alpha,
    BetaMinus,
    BetaPlus,
    Annihilation,
    ConversionElectron,
    Auger,
    Other(u8),
}

impl EmissionKind {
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
    half_life_s: Uncertain<f64>,
    atomic_mass_u: Uncertain<f64>,
    specific_activity_bq_per_g: Uncertain<f64>,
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
    pub parent: NuclideId,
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
    pub daughter: Option<NuclideId>,
    pub branching_pct: f64,
    pub mode: &'a str,
}

/// Borrowed view of a single discrete emission line.
#[derive(Copy, Clone, Debug, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize))]
pub struct EmissionRef<'a> {
    pub energy_kev: Uncertain<f64>,
    pub intensity_pct: Uncertain<f64>,
    pub kind: EmissionKind,
    pub origin: &'a str,
}

/// Result returned from an energy-window search across the database.
#[derive(Copy, Clone, Debug, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize))]
pub struct EmissionMatch<'a> {
    pub nuclide: NuclideId,
    pub source: DataSource,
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

/// Borrowed view of a full nuclide record in [`DecayDb`].
#[derive(Copy, Clone)]
pub struct NuclideRecordRef<'a> {
    db: &'a DecayDb,
    entry: &'a NuclideEntry,
}

impl<'a> NuclideRecordRef<'a> {
    pub const fn id(&self) -> NuclideId {
        self.entry.id
    }

    /// Look up the corresponding ground-state [`crate::Nuclide`] in the built-in table.
    pub fn ground_nuclide(&self) -> Option<crate::Nuclide> {
        self.entry.id.to_ground_nuclide()
    }

    pub const fn source(&self) -> DataSource {
        self.entry.source
    }

    pub fn citation(&self) -> &'a str {
        self.db.str_at(self.entry.citation)
    }

    pub const fn half_life_s(&self) -> Uncertain<f64> {
        self.entry.half_life_s
    }

    pub const fn atomic_mass_u(&self) -> Uncertain<f64> {
        self.entry.atomic_mass_u
    }

    pub const fn specific_activity_bq_per_g(&self) -> Uncertain<f64> {
        self.entry.specific_activity_bq_per_g
    }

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

    pub fn parents(&self) -> &'a [ParentLink] {
        let start = self.entry.parent_start as usize;
        let end = start + self.entry.parent_len as usize;
        &self.db.parents[start..end]
    }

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
}

/// Compact, indexed in-memory nuclide decay and emission database.
pub struct DecayDb {
    strings: String,
    nuclides: Vec<NuclideEntry>,
    branches: Vec<BranchEntry>,
    parents: Vec<ParentLink>,
    emissions: Vec<EmissionEntry>,
    /// Pre-sorted `(energy_kev, nuclide_idx, emission_idx)` for O(log M) energy queries.
    energy_index: Vec<(f64, u32, u32)>,
}

impl DecayDb {
    /// Load the embedded LNHB/DDEP metrological dataset (~478 nuclides).
    #[cfg(feature = "emissions-ddep")]
    pub fn ddep() -> &'static Self {
        static DB: OnceLock<DecayDb> = OnceLock::new();
        DB.get_or_init(|| {
            const BYTES: &[u8] = include_bytes!("../data/ddep.nucdb");
            Self::from_compressed_bytes(BYTES).expect("embedded ddep.nucdb is valid")
        })
    }

    /// Load the embedded full-chart combined dataset (LNHB/DDEP + IAEA LiveChart ENSDF/NUBASE2020).
    #[cfg(feature = "emissions-all")]
    pub fn all() -> &'static Self {
        static DB: OnceLock<DecayDb> = OnceLock::new();
        DB.get_or_init(|| {
            const BYTES: &[u8] = include_bytes!("../data/all.nucdb");
            Self::from_compressed_bytes(BYTES).expect("embedded all.nucdb is valid")
        })
    }

    /// Decode a zlib-compressed `.nucdb` byte slice.
    #[cfg(any(feature = "emissions-ddep", feature = "emissions-all"))]
    pub fn from_compressed_bytes(bytes: &[u8]) -> Result<Self, DecayDbError> {
        let raw = miniz_oxide::inflate::decompress_to_vec_zlib(bytes)
            .map_err(|_| DecayDbError::DecompressFailed)?;
        Self::from_raw_bytes(&raw)
    }

    /// Decode an uncompressed `NUCDB001` binary payload.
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
            let hl = r.f64()?;
            let hl_err = r.f64()?;
            let am = r.f64()?;
            let am_err = r.f64()?;
            let sa = r.f64()?;
            let sa_err = r.f64()?;
            let daughter_start = r.u32()?;
            let daughter_len = r.u16()?;
            let emission_start = r.u32()?;
            let emission_len = r.u32()?;
            let parent_len = r.u16()?;
            let parent_start = r.u32()?;

            validate_span(
                &strings,
                StrSpan {
                    off: cit_off,
                    len: cit_len,
                },
            )?;
            if (daughter_start as usize) + (daughter_len as usize) > branch_count
                || (parent_start as usize) + (parent_len as usize) > parent_count
                || (emission_start as usize) + (emission_len as usize) > emission_count
            {
                return Err(DecayDbError::OutOfBounds);
            }

            nuclides.push(NuclideEntry {
                id,
                source,
                citation: StrSpan {
                    off: cit_off,
                    len: cit_len,
                },
                half_life_s: Uncertain::from_opt(hl, Some(hl_err)),
                atomic_mass_u: Uncertain::from_opt(am, Some(am_err)),
                specific_activity_bq_per_g: Uncertain::from_opt(sa, Some(sa_err)),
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
            energy_index,
        })
    }

    /// Number of nuclides (ground states + isomers) in the database.
    pub fn len(&self) -> usize {
        self.nuclides.len()
    }

    pub fn is_empty(&self) -> bool {
        self.nuclides.is_empty()
    }

    /// Total number of discrete emission lines across all nuclides.
    pub fn emission_count(&self) -> usize {
        self.emissions.len()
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
            if let Some(min_i) = filter.min_intensity_pct {
                if em.intensity_pct.value < min_i {
                    continue;
                }
            }
            if let Some(kinds) = filter.kinds {
                if !kinds.contains(&em.kind) {
                    continue;
                }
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
        Ok(u16::from_le_bytes(self.take(2)?.try_into().unwrap()))
    }

    fn u32(&mut self) -> Result<u32, DecayDbError> {
        Ok(u32::from_le_bytes(self.take(4)?.try_into().unwrap()))
    }

    fn f64(&mut self) -> Result<f64, DecayDbError> {
        Ok(f64::from_le_bytes(self.take(8)?.try_into().unwrap()))
    }
}

#[cfg(all(test, any(feature = "emissions-ddep", feature = "emissions-all")))]
mod tests {
    use super::*;

    #[cfg(feature = "emissions-ddep")]
    #[test]
    fn ddep_db_loads_and_matches_cs137_and_am241() {
        let db = DecayDb::ddep();
        assert!(
            db.len() >= 470,
            "expected >=470 DDEP nuclides, got {}",
            db.len()
        );
        assert!(db.emission_count() > 10_000);

        let cs137 = db.get_by_name("Cs-137").expect("Cs-137 in DDEP");
        assert_eq!(cs137.source(), DataSource::Ddep);
        assert!(cs137.citation().contains("LNHB"));
        assert!((cs137.half_life_s().value - 9.473e8).abs() < 1e6);
        assert!(cs137.emissions().any(|e| {
            e.kind == EmissionKind::Gamma
                && (e.energy_kev.value - 661.6553).abs() < 0.01
                && (e.intensity_pct.value - 85.01).abs() < 0.1
        }));

        // Energy-window lookup finds Cs-137 661.7 keV gamma
        let hits = db.emissions_in_window(
            661.66,
            0.5,
            EmissionFilter {
                min_intensity_pct: Some(50.0),
                kinds: Some(&[EmissionKind::Gamma]),
            },
        );
        assert!(hits
            .iter()
            .any(|h| h.nuclide == NuclideId::parse("Cs-137").unwrap()));
    }

    #[cfg(feature = "emissions-all")]
    #[test]
    fn all_db_loads_full_chart_with_isomers_and_decay_chains() {
        let db = DecayDb::all();
        assert!(
            db.len() >= 3_500,
            "expected >=3500 nuclides, got {}",
            db.len()
        );
        assert!(db.emission_count() > 50_000);

        // DDEP priority preserved for Cs-137
        assert_eq!(db.get_by_name("Cs-137").unwrap().source(), DataSource::Ddep);

        // Metastable isomer present
        let ba137m = db.get_by_name("Ba-137m").expect("Ba-137m present");
        assert!(ba137m
            .emissions()
            .any(|e| (e.energy_kev.value - 661.65).abs() < 0.2));

        // Dynamic decay chain traversal for Th-232
        let th232 = NuclideId::parse("Th-232").unwrap();
        let chain = db.decay_chain(th232, 0.1);
        assert!(chain.contains(&NuclideId::parse("Ac-228").unwrap()));
        assert!(chain.contains(&NuclideId::parse("Tl-208").unwrap()));
        assert!(chain.contains(&NuclideId::parse("Pb-208").unwrap()));

        // Beta-, beta+, conversion electrons, and Auger electrons present
        let cs137_rec = db.get_by_name("Cs-137").unwrap();
        assert!(cs137_rec
            .emissions()
            .any(|e| e.kind == EmissionKind::BetaMinus));
        assert!(cs137_rec
            .emissions()
            .any(|e| e.kind == EmissionKind::ConversionElectron));
        assert!(cs137_rec.emissions().any(|e| e.kind == EmissionKind::Auger));

        let na22_rec = db.get_by_name("Na-22").unwrap();
        assert!(na22_rec
            .emissions()
            .any(|e| e.kind == EmissionKind::BetaPlus));
        assert!(na22_rec
            .emissions()
            .any(|e| e.kind == EmissionKind::Annihilation));

        // Unified Nuclide <-> DecayDb values
        use crate::decay::TotalDecay;
        use crate::{ChemElement, Isotope, Nuclide};
        let cs137_nuc = Nuclide::new("Cs-137").unwrap();
        assert_eq!(cs137_nuc.decay_record(db).unwrap().id(), cs137_rec.id());
        assert!((cs137_nuc.half_life::<TotalDecay>() - cs137_rec.half_life_s().value).abs() < 1.0);
        assert!((cs137_nuc.am() - cs137_rec.atomic_mass_u().value).abs() < 1e-6);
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

    #[cfg(feature = "emissions-ddep")]
    #[test]
    fn ddep_db_integrity_and_acyclic() {
        assert_db_integrity(DecayDb::ddep(), false);
    }

    #[cfg(feature = "emissions-all")]
    #[test]
    fn all_db_integrity_and_acyclic() {
        let db = DecayDb::all();
        assert_db_integrity(db, true);

        // Verify previously self-looping 0+X IT isomers are now separate isomers decaying to ground state
        for (iso_name, gs_name) in [
            ("Br-92m", "Br-92"),
            ("Eu-140m", "Eu-140"),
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

        // Verify exotic multi-nucleon delayed decay modes resolve to concrete daughters
        for (parent, mode, daughter) in [
            ("Ne-31", "B-3N", "Na-28"),
            ("Si-23", "EC2P", "Na-21"),
            ("S-27", "B+2P", "Al-25"),
        ] {
            let rec = db
                .get_by_name(parent)
                .unwrap_or_else(|| panic!("{parent} missing"));
            let d_id = NuclideId::parse(daughter).unwrap();
            assert!(
                rec.daughters()
                    .any(|b| b.daughter == Some(d_id) && b.mode.eq_ignore_ascii_case(mode)),
                "{parent} should resolve {mode} -> {daughter}"
            );
        }
    }
}
