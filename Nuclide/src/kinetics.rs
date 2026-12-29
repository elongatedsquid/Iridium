//! Deterministic radioactive decay kinetics (Bateman equations) and activity/mass unit conversions.
//!
//! # Theoretical Basis
//! - **Radioactive decay law**: $\lambda = \ln 2 / T_{1/2}$, $A = \lambda N$, $m = N M / N_A$
//!   with exact SI/CODATA 2022 $N_A = 6.022\,140\,76 \times 10^{23}\text{ mol}^{-1}$ and
//!   $1\text{ Ci} = 3.7 \times 10^{10}\text{ Bq}$ (BIPM/ICRU).
//! - **Coupled decay chains** (H. Bateman, *Proc. Cambridge Philos. Soc.* 15, 423–427 (1910)):
//!   $\frac{d\mathbf{N}}{dt} = \mathbf{M}\mathbf{N}(t)$ where $M_{ii} = -\lambda_i$ and
//!   $M_{ji} = b_{i \to j} \lambda_i$ for each decay branch $i \to j$.
//! - **Numerical integration** (C. Van Loan, *IEEE Trans. Autom. Control* 23(3), 395–404 (1978);
//!   N. J. Higham, *Functions of Matrices*, SIAM 2008):
//!   The decay DAG is topologically ordered so $\mathbf{M}$ is lower-triangular Metzler
//!   ($M_{ii} \le 0$, $M_{ji} \ge 0$). Scaling-and-squaring with $H = t\mathbf{M}/2^s$
//!   ($\|H\|_\infty \le 0.5$) computes both $\mathbf{E} = \exp(t\mathbf{M})$ and
//!   $\mathbf{I} = \int_0^t \exp(\tau\mathbf{M})\,d\tau$ via Taylor series + non-negative squaring
//!   ($\mathbf{I}_{k+1} = \mathbf{I}_k + \mathbf{E}_k \mathbf{I}_k$, $\mathbf{E}_{k+1} = \mathbf{E}_k^2$).
//!   This avoids all $(\lambda_m - \lambda_i)$ divisions, handles equal/near-equal half-lives,
//!   stable daughters ($\lambda = 0$), and extreme stiffness ratios (e.g. Th-232 / Po-212).

use std::collections::{BTreeMap, HashMap, VecDeque};
use std::fmt;
use std::str::FromStr;

use crate::decay_db::{DecayDb, DecayModeKind};
use crate::nuclide_id::NuclideId;
use crate::uncertain::Uncertain;

/// Exact SI / CODATA 2022 Avogadro constant $N_A$ in $\text{mol}^{-1}$.
pub const AVOGADRO: f64 = crate::constant::AVOGADRO;

/// Exact BIPM/ICRU definition of 1 Curie in Becquerels ($3.7 \times 10^{10}\text{ Bq}$).
pub const BQ_PER_CURIE: f64 = 3.7e10;

/// Common time units for radioactive half-lives and measurement durations.
#[non_exhaustive]
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub enum TimeUnit {
    /// Microsecond ($10^{-6}\text{ s}$).
    Us,
    /// Millisecond ($10^{-3}\text{ s}$).
    Ms,
    /// Second ($1\text{ s}$).
    S,
    /// Minute ($60\text{ s}$).
    Min,
    /// Hour ($3600\text{ s}$).
    H,
    /// Day ($86\,400\text{ s}$).
    D,
    /// Julian year ($365.25\text{ d} = 31\,557\,600\text{ s}$).
    Yr,
}

impl TimeUnit {
    /// All time units in ascending order.
    pub const ALL: &'static [Self] = &[
        Self::Us,
        Self::Ms,
        Self::S,
        Self::Min,
        Self::H,
        Self::D,
        Self::Yr,
    ];

    /// Short ASCII unit symbol (`"us"`, `"ms"`, `"s"`, `"min"`, `"h"`, `"d"`, `"yr"`).
    pub const fn symbol(self) -> &'static str {
        match self {
            Self::Us => "us",
            Self::Ms => "ms",
            Self::S => "s",
            Self::Min => "min",
            Self::H => "h",
            Self::D => "d",
            Self::Yr => "yr",
        }
    }

    /// Number of seconds in 1 unit of `self`.
    pub const fn seconds(self) -> f64 {
        match self {
            Self::Us => 1e-6,
            Self::Ms => 1e-3,
            Self::S => 1.0,
            Self::Min => 60.0,
            Self::H => 3_600.0,
            Self::D => 86_400.0,
            Self::Yr => 365.25 * 86_400.0,
        }
    }

    /// Convert a value in `self` to seconds.
    pub fn to_seconds(self, value: f64) -> f64 {
        value * self.seconds()
    }

    /// Convert seconds into `self`.
    pub fn from_seconds(self, seconds: f64) -> f64 {
        seconds / self.seconds()
    }

    /// Pick the largest [`TimeUnit`] (`Us`..=`Yr`) with `|seconds| >= unit.seconds()`.
    ///
    /// Returns [`TimeUnit::S`] for `0.0` or non-finite values, and [`TimeUnit::Us`] for
    /// sub-microsecond non-zero values.
    pub fn best(seconds: f64) -> Self {
        if !seconds.is_finite() || seconds == 0.0 {
            return Self::S;
        }
        let abs_s = seconds.abs();
        for &unit in Self::ALL.iter().rev() {
            if abs_s >= unit.seconds() {
                return unit;
            }
        }
        Self::Us
    }

    /// Auto-scale a duration in seconds into `(scaled_value, unit)`.
    pub fn scale(seconds: f64) -> (f64, Self) {
        if !seconds.is_finite() || seconds == 0.0 {
            return (0.0, Self::S);
        }
        let unit = Self::best(seconds);
        (unit.from_seconds(seconds), unit)
    }
}

impl fmt::Display for TimeUnit {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.symbol())
    }
}

impl FromStr for TimeUnit {
    type Err = String;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s.trim() {
            "us" | "µs" | "μs" => Ok(Self::Us),
            "ms" => Ok(Self::Ms),
            "s" | "sec" => Ok(Self::S),
            "min" | "m" => Ok(Self::Min),
            "h" | "hr" => Ok(Self::H),
            "d" | "day" | "days" => Ok(Self::D),
            "yr" | "y" | "a" | "year" | "years" => Ok(Self::Yr),
            other => Err(format!("unknown time unit: {other:?}")),
        }
    }
}

/// Format a nuclear half-life in seconds as a human-readable string
/// (`"stable"`, `"unknown"`, `"0 s"`, `"µs"`, `"ms"`, `"s"`, `"min"`, `"h"`, `"days"`,
/// `"yr"`, `"Myr"`, `"Gyr"`, or scientific notation in years for $\ge 10^{12}\text{ s}$).
pub fn format_half_life(seconds: f64) -> String {
    if seconds.is_infinite() {
        return "stable".into();
    }
    if seconds.is_nan() {
        return "unknown".into();
    }
    let abs_s = seconds.abs();
    if abs_s == 0.0 {
        return "0 s".into();
    }
    let year = TimeUnit::Yr.seconds();
    if abs_s >= 1e12 {
        return format!("{:.3e} yr", seconds / year);
    }
    if abs_s >= year {
        let y = seconds / year;
        if y.abs() >= 1e9 {
            return format!("{:.2} Gyr", y / 1e9);
        }
        if y.abs() >= 1e6 {
            return format!("{:.2} Myr", y / 1e6);
        }
        return format!("{y:.2} yr");
    }
    if abs_s >= TimeUnit::D.seconds() {
        return format!("{:.2} days", seconds / TimeUnit::D.seconds());
    }
    if abs_s >= TimeUnit::H.seconds() {
        return format!("{:.2} h", seconds / TimeUnit::H.seconds());
    }
    if abs_s >= TimeUnit::Min.seconds() {
        return format!("{:.2} min", seconds / TimeUnit::Min.seconds());
    }
    if abs_s < 1e-3 {
        return format!("{:.2} µs", seconds * 1e6);
    }
    if abs_s < 1.0 {
        return format!("{:.2} ms", seconds * 1e3);
    }
    format!("{seconds:.2} s")
}

/// Common radioactivity units with exact conversions to/from Becquerels (Bq).
#[non_exhaustive]
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub enum ActivityUnit {
    /// Becquerel ($1\text{ s}^{-1}$).
    Bq,
    /// Kilobecquerel ($10^3\text{ Bq}$).
    KBq,
    /// Megabecquerel ($10^6\text{ Bq}$).
    MBq,
    /// Gigabecquerel ($10^9\text{ Bq}$).
    GBq,
    /// Terabecquerel ($10^{12}\text{ Bq}$).
    TBq,
    /// Curie ($3.7 \times 10^{10}\text{ Bq}$).
    Ci,
    /// Millicurie ($3.7 \times 10^7\text{ Bq}$).
    MCi,
    /// Microcurie ($3.7 \times 10^4\text{ Bq}$).
    UCi,
    /// Nanocurie ($37\text{ Bq}$).
    NCi,
    /// Picocurie ($0.037\text{ Bq}$).
    PCi,
    /// Disintegrations per minute ($1/60\text{ Bq}$).
    Dpm,
}

impl ActivityUnit {
    /// All activity units in standard display order.
    pub const ALL: &'static [Self] = &[
        Self::Bq,
        Self::KBq,
        Self::MBq,
        Self::GBq,
        Self::TBq,
        Self::Ci,
        Self::MCi,
        Self::UCi,
        Self::NCi,
        Self::PCi,
        Self::Dpm,
    ];

    /// SI Becquerel-family units in ascending order.
    pub const SI_UNITS: &'static [Self] =
        &[Self::Bq, Self::KBq, Self::MBq, Self::GBq, Self::TBq];

    /// Curie-family units in descending order.
    pub const CURIE_UNITS: &'static [Self] =
        &[Self::Ci, Self::MCi, Self::UCi, Self::NCi, Self::PCi];

    /// Short ASCII unit symbol (e.g. `"Bq"`, `"kBq"`, `"uCi"`, `"dpm"`).
    pub const fn symbol(self) -> &'static str {
        match self {
            Self::Bq => "Bq",
            Self::KBq => "kBq",
            Self::MBq => "MBq",
            Self::GBq => "GBq",
            Self::TBq => "TBq",
            Self::Ci => "Ci",
            Self::MCi => "mCi",
            Self::UCi => "uCi",
            Self::NCi => "nCi",
            Self::PCi => "pCi",
            Self::Dpm => "dpm",
        }
    }

    /// Number of Becquerels in 1 unit of `self`.
    pub const fn bq_factor(self) -> f64 {
        match self {
            Self::Bq => 1.0,
            Self::KBq => 1e3,
            Self::MBq => 1e6,
            Self::GBq => 1e9,
            Self::TBq => 1e12,
            Self::Ci => BQ_PER_CURIE,
            Self::MCi => BQ_PER_CURIE * 1e-3,
            Self::UCi => BQ_PER_CURIE * 1e-6,
            Self::NCi => BQ_PER_CURIE * 1e-9,
            Self::PCi => BQ_PER_CURIE * 1e-12,
            Self::Dpm => 1.0 / 60.0,
        }
    }

    /// Convert a quantity in `self` to Becquerels (Bq).
    pub fn to_bq(self, value: f64) -> f64 {
        value * self.bq_factor()
    }

    /// Convert a quantity in Becquerels (Bq) into `self`.
    pub fn from_bq(self, bq: f64) -> f64 {
        bq / self.bq_factor()
    }

    /// Pick the largest SI unit (`Bq`..=`TBq`) with `|activity_bq| >= unit.bq_factor()`.
    ///
    /// Returns [`ActivityUnit::Bq`] for zero, non-finite, or sub-Becquerel values.
    pub fn best_si(activity_bq: f64) -> Self {
        if !activity_bq.is_finite() || activity_bq == 0.0 {
            return Self::Bq;
        }
        let abs_a = activity_bq.abs();
        for &unit in Self::SI_UNITS.iter().rev() {
            if abs_a >= unit.bq_factor() {
                return unit;
            }
        }
        Self::Bq
    }

    /// Auto-scale a Becquerel value into `(scaled_value, unit)` using [`Self::best_si`].
    pub fn scale_si(activity_bq: f64) -> (f64, Self) {
        let unit = Self::best_si(activity_bq);
        (unit.from_bq(activity_bq), unit)
    }

    /// Auto-scale an uncertain Becquerel activity into `(scaled_activity, unit)` using [`Self::best_si`].
    pub fn scale_si_uncertain(activity_bq: Uncertain<f64>) -> (Uncertain<f64>, Self) {
        let unit = Self::best_si(activity_bq.value);
        let scaled = Uncertain {
            value: unit.from_bq(activity_bq.value),
            uncertainty: activity_bq.uncertainty.map(|u| unit.from_bq(u)),
        };
        (scaled, unit)
    }
}

impl fmt::Display for ActivityUnit {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.symbol())
    }
}

impl FromStr for ActivityUnit {
    type Err = String;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s.trim() {
            "Bq" | "bq" => Ok(Self::Bq),
            "kBq" | "KBq" | "kbq" => Ok(Self::KBq),
            "MBq" | "mbq" => Ok(Self::MBq),
            "GBq" | "gbq" => Ok(Self::GBq),
            "TBq" | "tbq" => Ok(Self::TBq),
            "Ci" | "ci" => Ok(Self::Ci),
            "mCi" | "mci" => Ok(Self::MCi),
            "uCi" | "µCi" | "μCi" | "uci" => Ok(Self::UCi),
            "nCi" | "nci" => Ok(Self::NCi),
            "pCi" | "pci" => Ok(Self::PCi),
            "dpm" | "DPM" | "Dpm" => Ok(Self::Dpm),
            other => Err(format!("unknown activity unit: {other:?}")),
        }
    }
}

/// Decay constant $\lambda = \ln 2 / T_{1/2}$ in $\text{s}^{-1}$.
///
/// Returns `0.0` for stable nuclides ($T_{1/2} = \infty$) or non-positive/non-finite half-lives.
pub fn decay_constant(half_life_s: f64) -> f64 {
    if half_life_s.is_infinite() && half_life_s.is_sign_positive() {
        return 0.0;
    }
    if !half_life_s.is_finite() || half_life_s <= 0.0 {
        return 0.0;
    }
    std::f64::consts::LN_2 / half_life_s
}

/// Single-nuclide radioactive decay factor $2^{-t / T_{1/2}}$.
///
/// Returns `1.0` for stable ($T_{1/2} = \infty$) or non-positive/non-finite half-lives.
pub fn decay_factor(half_life_s: f64, elapsed_s: f64) -> f64 {
    if half_life_s <= 0.0 || !half_life_s.is_finite() {
        return 1.0;
    }
    (-elapsed_s / half_life_s).exp2()
}

/// Single-nuclide decay-corrected activity $A(t) = A_0 \, 2^{-t / T_{1/2}}$ in Bq.
pub fn decay_activity(a0_bq: f64, half_life_s: f64, elapsed_s: f64) -> f64 {
    a0_bq * decay_factor(half_life_s, elapsed_s)
}

/// Single-nuclide decay-corrected activity propagating uncertainty on `a0_bq` linearly.
pub fn decay_activity_uncertain(
    a0_bq: Uncertain<f64>,
    half_life_s: f64,
    elapsed_s: f64,
) -> Uncertain<f64> {
    let f = decay_factor(half_life_s, elapsed_s);
    Uncertain {
        value: a0_bq.value * f,
        uncertainty: a0_bq.uncertainty.map(|u| u * f),
    }
}

/// Total disintegrations during `duration_s` for a single nuclide starting at `a_start_bq`:
/// $$N = A_{\text{start}} \frac{T_{1/2}}{\ln 2} \left(1 - 2^{-\Delta t / T_{1/2}}\right).$$
///
/// Returns `0.0` for `duration_s <= 0.0`, and `a_start_bq * duration_s` for stable or
/// non-positive/non-finite `half_life_s`.
pub fn integrated_decays(a_start_bq: f64, half_life_s: f64, duration_s: f64) -> f64 {
    if duration_s <= 0.0 {
        return 0.0;
    }
    if half_life_s <= 0.0 || !half_life_s.is_finite() {
        return a_start_bq * duration_s;
    }
    let factor = (half_life_s / std::f64::consts::LN_2) * (1.0 - (-duration_s / half_life_s).exp2());
    a_start_bq * factor
}

/// Total disintegrations during `duration_s`, propagating uncertainty on `a_start_bq` linearly.
pub fn integrated_decays_uncertain(
    a_start_bq: Uncertain<f64>,
    half_life_s: f64,
    duration_s: f64,
) -> Uncertain<f64> {
    if duration_s <= 0.0 {
        return Uncertain {
            value: 0.0,
            uncertainty: a_start_bq.uncertainty.map(|_| 0.0),
        };
    }
    let factor = if half_life_s <= 0.0 || !half_life_s.is_finite() {
        duration_s
    } else {
        (half_life_s / std::f64::consts::LN_2) * (1.0 - (-duration_s / half_life_s).exp2())
    };
    Uncertain {
        value: a_start_bq.value * factor,
        uncertainty: a_start_bq.uncertainty.map(|u| u * factor),
    }
}

/// Instantaneous activity $A = \lambda N$ in Bq.
pub fn activity_bq_from_atoms(atoms: f64, half_life_s: f64) -> f64 {
    atoms * decay_constant(half_life_s)
}

/// Number of atoms $N = A / \lambda$ corresponding to activity `activity_bq` (Bq).
///
/// Returns `None` if the nuclide is stable ($\lambda = 0$) or `activity_bq` is not finite/non-negative.
pub fn atoms_from_activity_bq(activity_bq: f64, half_life_s: f64) -> Option<f64> {
    let lambda = decay_constant(half_life_s);
    if lambda <= 0.0 || !activity_bq.is_finite() || activity_bq < 0.0 {
        return None;
    }
    Some(activity_bq / lambda)
}

/// Number of atoms $N = m \cdot N_A / M$ for sample mass `mass_g` (g) and atomic mass `atomic_mass_u` (u / g·mol⁻¹).
pub fn atoms_from_mass_g(mass_g: f64, atomic_mass_u: f64) -> Option<f64> {
    if !mass_g.is_finite() || mass_g < 0.0 || !atomic_mass_u.is_finite() || atomic_mass_u <= 0.0 {
        return None;
    }
    Some((mass_g / atomic_mass_u) * AVOGADRO)
}

/// Sample mass $m = N \cdot M / N_A$ in grams.
pub fn mass_g_from_atoms(atoms: f64, atomic_mass_u: f64) -> Option<f64> {
    if !atoms.is_finite() || atoms < 0.0 || !atomic_mass_u.is_finite() || atomic_mass_u <= 0.0 {
        return None;
    }
    Some((atoms / AVOGADRO) * atomic_mass_u)
}

/// Collection of nuclide atom counts $N_i$ representing a radioactive sample or mixture.
#[derive(Clone, Debug, Default, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct Inventory {
    atoms: BTreeMap<NuclideId, f64>,
}

impl Inventory {
    /// Create an empty inventory.
    pub fn new() -> Self {
        Self::default()
    }

    /// Add `count` atoms of `id` to the inventory (ignores non-finite or non-positive counts).
    pub fn add_atoms(&mut self, id: NuclideId, count: f64) -> &mut Self {
        if count.is_finite() && count > 0.0 {
            *self.atoms.entry(id).or_insert(0.0) += count;
        }
        self
    }

    /// Builder-style helper to add `count` atoms of `id`.
    pub fn with_atoms(mut self, id: NuclideId, count: f64) -> Self {
        self.add_atoms(id, count);
        self
    }

    /// Add `activity_bq` Bq of `id` using its half-life in `db`. Returns `None` if `id` is missing or stable.
    pub fn add_activity_bq(&mut self, db: &DecayDb, id: NuclideId, activity_bq: f64) -> Option<()> {
        let rec = db.get(id)?;
        let n = atoms_from_activity_bq(activity_bq, rec.half_life_s().value)?;
        self.add_atoms(id, n);
        Some(())
    }

    /// Builder-style helper to add `activity_bq` Bq of `id`.
    pub fn with_activity_bq(
        mut self,
        db: &DecayDb,
        id: NuclideId,
        activity_bq: f64,
    ) -> Option<Self> {
        self.add_activity_bq(db, id, activity_bq)?;
        Some(self)
    }

    /// Add `mass_g` grams of `id` using its atomic mass in `db`.
    pub fn add_mass_g(&mut self, db: &DecayDb, id: NuclideId, mass_g: f64) -> Option<()> {
        let rec = db.get(id)?;
        let n = atoms_from_mass_g(mass_g, rec.atomic_mass_u().value)?;
        self.add_atoms(id, n);
        Some(())
    }

    /// Builder-style helper to add `mass_g` grams of `id`.
    pub fn with_mass_g(mut self, db: &DecayDb, id: NuclideId, mass_g: f64) -> Option<Self> {
        self.add_mass_g(db, id, mass_g)?;
        Some(self)
    }

    /// Number of atoms of `id` in this inventory (`0.0` if absent).
    pub fn atoms(&self, id: NuclideId) -> f64 {
        self.atoms.get(&id).copied().unwrap_or(0.0)
    }

    /// Total atom count across all nuclides in this inventory.
    pub fn total_atoms(&self) -> f64 {
        self.atoms.values().sum()
    }

    /// Instantaneous activity of `id` in Bq using `db` (`0.0` if absent, unknown, or stable).
    pub fn activity_bq(&self, db: &DecayDb, id: NuclideId) -> f64 {
        let n = self.atoms(id);
        if n <= 0.0 {
            return 0.0;
        }
        match db.get(id) {
            Some(rec) => activity_bq_from_atoms(n, rec.half_life_s().value),
            None => 0.0,
        }
    }

    /// Total instantaneous activity of the entire inventory in Bq.
    pub fn total_activity_bq(&self, db: &DecayDb) -> f64 {
        self.atoms
            .iter()
            .map(|(&id, &n)| match db.get(id) {
                Some(rec) => activity_bq_from_atoms(n, rec.half_life_s().value),
                None => 0.0,
            })
            .sum()
    }

    /// Mass of `id` in grams using `db` (`0.0` if absent or atomic mass unavailable).
    pub fn mass_g(&self, db: &DecayDb, id: NuclideId) -> f64 {
        let n = self.atoms(id);
        if n <= 0.0 {
            return 0.0;
        }
        db.get(id)
            .and_then(|rec| mass_g_from_atoms(n, rec.atomic_mass_u().value))
            .unwrap_or(0.0)
    }

    /// Iterate over `(NuclideId, atoms)` pairs sorted by [`NuclideId`].
    pub fn iter(&self) -> impl ExactSizeIterator<Item = (NuclideId, f64)> + '_ {
        self.atoms.iter().map(|(&id, &n)| (id, n))
    }

    /// Number of distinct nuclides in the inventory.
    pub fn len(&self) -> usize {
        self.atoms.len()
    }

    /// True if the inventory contains no nuclides.
    pub fn is_empty(&self) -> bool {
        self.atoms.is_empty()
    }
}

/// Configuration for [`DecayDb::evolve`].
#[derive(Copy, Clone, Debug, PartialEq)]
pub struct EvolveOptions {
    /// Ignore decay branches with `branching_pct < min_branching_pct`.
    pub min_branching_pct: f64,
    /// Normalize outgoing daughter branching ratios to sum to 1.0 when non-SF branches
    /// are recorded with slight rounding drift (e.g. 99.99% -> 100%). Default: `false`.
    pub normalize_branching: bool,
}

impl Default for EvolveOptions {
    fn default() -> Self {
        Self {
            min_branching_pct: 0.0,
            normalize_branching: false,
        }
    }
}

/// Runtime override of a nuclide's half-life and outgoing decay branches for
/// [`DecayDb::evolve_with_overrides`].
#[derive(Clone, Debug, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct NuclideOverride {
    /// Nuclide identifier to override (or introduce if absent from [`DecayDb`]).
    pub id: NuclideId,
    /// Half-life in seconds (`f64::INFINITY` for stable nuclides).
    pub half_life_s: f64,
    /// Outgoing `(daughter, branching_pct, mode_kind)` tuples (`branching_pct` in `0..=100`).
    pub branches: Vec<(Option<NuclideId>, f64, DecayModeKind)>,
}

/// Result of evolving an [`Inventory`] over `elapsed_s` seconds via [`DecayDb::evolve`].
#[derive(Clone, Debug, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct EvolveResult {
    /// Elapsed time in seconds.
    pub elapsed_s: f64,
    /// Instantaneous atom counts $N_i(t)$ at `t = elapsed_s`.
    pub inventory: Inventory,
    /// Instantaneous nuclear activities $A_i(t)$ in Bq at `t = elapsed_s`.
    ///
    /// Preserves exact secular-equilibrium activities even for ultra-short-lived
    /// daughters whose atom count $N_i(t) = A_i(t) / \lambda_i$ underflows `f64`.
    pub activities_bq: BTreeMap<NuclideId, f64>,
    /// Cumulative number of nuclear decays $\int_0^t A_i(\tau)\,d\tau$ of each nuclide over `[0, t]`.
    pub cumulative_decays: BTreeMap<NuclideId, f64>,
}

impl EvolveResult {
    /// Instantaneous activity of `id` in Bq at `elapsed_s` (`0.0` if absent or stable).
    pub fn activity_bq(&self, id: NuclideId) -> f64 {
        self.activities_bq.get(&id).copied().unwrap_or(0.0)
    }

    /// Time-averaged activity $\frac{1}{t}\int_0^t A_i(\tau)\,d\tau$ of `id` in Bq over `[0, elapsed_s]`.
    ///
    /// Reduces to [`Self::activity_bq`] when `elapsed_s <= 0.0`.
    pub fn average_activity_bq(&self, id: NuclideId) -> f64 {
        if self.elapsed_s > 0.0 {
            self.decays(id) / self.elapsed_s
        } else {
            self.activity_bq(id)
        }
    }

    /// Cumulative decays of `id` over `[0, elapsed_s]` (`0.0` if none).
    pub fn decays(&self, id: NuclideId) -> f64 {
        self.cumulative_decays.get(&id).copied().unwrap_or(0.0)
    }
}

/// Threshold $\lambda_i t > 2^{60}$ ($\approx 1.15 \times 10^{18}$ mean lifetimes) above which a
/// nuclide is contracted via exact quasi-steady-state (QSS) secular equilibrium so scaling-and-squaring
/// steps `s` never exceed `62` even for arbitrarily large `elapsed_s` or $\lambda_i$.
const QSS_LAMBDA_T_THRESHOLD: f64 = 1_152_921_504_606_846_976.0; // 2^60

/// Evaluate $\varphi_1(x) = \frac{1 - e^{-x}}{x}$ for $x \ge 0$ without catastrophic cancellation.
#[inline]
fn phi1_decay(x: f64) -> f64 {
    if x <= 0.0 {
        1.0
    } else if x < 1e-4 {
        1.0 - x * (0.5 - x * ((1.0 / 6.0) - x * (1.0 / 24.0)))
    } else {
        -(-x).exp_m1() / x
    }
}

/// Solve the coupled Bateman decay ODEs on a decay network (with optional runtime overrides).
///
/// Uses non-negative Van Loan (1978) scaling-and-squaring with exact diagonal anchors on
/// lower-triangular DAGs, quasi-steady-state (QSS) secular-equilibrium contraction when
/// $\lambda_i t > 2^{60}$, and a dense matrix-exponential fallback if user overrides contain a cycle.
pub(crate) fn solve_bateman_with_overrides(
    db: &DecayDb,
    initial: &Inventory,
    elapsed_s: f64,
    options: EvolveOptions,
    overrides: &[NuclideOverride],
) -> EvolveResult {
    let override_map: HashMap<NuclideId, &NuclideOverride> =
        overrides.iter().map(|ov| (ov.id, ov)).collect();

    let lookup_lambda = |id: NuclideId| -> f64 {
        if let Some(ov) = override_map.get(&id) {
            decay_constant(ov.half_life_s)
        } else if let Some(rec) = db.get(id) {
            decay_constant(rec.half_life_s().value)
        } else {
            0.0
        }
    };

    if initial.is_empty() || !elapsed_s.is_finite() || elapsed_s <= 0.0 {
        let mut activities_bq = BTreeMap::new();
        for (id, n0) in initial.iter() {
            let act = n0 * lookup_lambda(id);
            if act > 0.0 {
                activities_bq.insert(id, act);
            }
        }
        return EvolveResult {
            elapsed_s: elapsed_s.max(0.0),
            inventory: initial.clone(),
            activities_bq,
            cumulative_decays: BTreeMap::new(),
        };
    }

    // 1. Collect all reachable nuclides and directed edges (parent -> [(daughter, frac_br)]).
    let mut edges: HashMap<NuclideId, Vec<(NuclideId, f64)>> = HashMap::new();
    let mut lambdas: HashMap<NuclideId, f64> = HashMap::new();
    let mut queue: VecDeque<NuclideId> = VecDeque::new();

    for (id, n0) in initial.iter() {
        if n0 > 0.0 && !edges.contains_key(&id) {
            edges.insert(id, Vec::new());
            queue.push_back(id);
        }
    }

    while let Some(u) = queue.pop_front() {
        let lam = lookup_lambda(u);
        lambdas.insert(u, lam);
        if lam == 0.0 {
            continue;
        }

        let mut out_edges: Vec<(NuclideId, f64)> = Vec::new();
        let mut br_sum = 0.0_f64;

        let mut push_branch = |daughter: Option<NuclideId>, branching_pct: f64, mode_kind: DecayModeKind| {
            if !branching_pct.is_finite()
                || branching_pct < options.min_branching_pct
                || branching_pct <= 0.0
                || mode_kind == DecayModeKind::SpontaneousFission
            {
                return;
            }
            if let Some(d_id) = daughter {
                if d_id == u {
                    return;
                }
                let frac = branching_pct * 0.01;
                br_sum += frac;
                if let Some(existing) = out_edges.iter_mut().find(|(id, _)| *id == d_id) {
                    existing.1 += frac;
                } else {
                    out_edges.push((d_id, frac));
                }
                if let std::collections::hash_map::Entry::Vacant(e) = edges.entry(d_id) {
                    e.insert(Vec::new());
                    queue.push_back(d_id);
                }
            }
        };

        if let Some(ov) = override_map.get(&u) {
            for &(daughter, br_pct, mode_kind) in &ov.branches {
                push_branch(daughter, br_pct, mode_kind);
            }
        } else if let Some(rec) = db.get(u) {
            for br in rec.daughters() {
                push_branch(br.daughter, br.branching_pct, br.mode_kind());
            }
        }

        if options.normalize_branching && br_sum > 0.0 {
            for (_, frac) in &mut out_edges {
                *frac /= br_sum;
            }
        }
        edges.insert(u, out_edges);
    }

    // 2. Topological sort (Kahn's algorithm) so the generator matrix M is strictly lower-triangular
    //    for all physical (acyclic) decay networks.
    let mut in_deg: HashMap<NuclideId, usize> = edges.keys().map(|&id| (id, 0)).collect();
    for outs in edges.values() {
        for &(v, _) in outs {
            if let Some(d) = in_deg.get_mut(&v) {
                *d += 1;
            }
        }
    }
    let mut ready: VecDeque<NuclideId> = {
        let mut roots: Vec<NuclideId> = in_deg
            .iter()
            .filter_map(|(&id, &deg)| (deg == 0).then_some(id))
            .collect();
        roots.sort_unstable();
        roots.into_iter().collect()
    };
    let mut order: Vec<NuclideId> = Vec::with_capacity(edges.len());
    while let Some(u) = ready.pop_front() {
        order.push(u);
        if let Some(outs) = edges.get(&u) {
            for &(v, _) in outs {
                if let Some(d) = in_deg.get_mut(&v) {
                    *d -= 1;
                    if *d == 0 {
                        ready.push_back(v);
                    }
                }
            }
        }
    }

    let has_cycle = order.len() < edges.len();
    if has_cycle {
        let mut remaining: Vec<NuclideId> = edges
            .keys()
            .copied()
            .filter(|id| !order.contains(id))
            .collect();
        remaining.sort_unstable();
        order.extend(remaining);
    }

    let n = order.len();
    let idx_of: HashMap<NuclideId, usize> =
        order.iter().enumerate().map(|(i, &id)| (id, i)).collect();

    let mut lam_vec = vec![0.0_f64; n];
    let mut adj_idx: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n];
    for (i, &u) in order.iter().enumerate() {
        lam_vec[i] = lambdas.get(&u).copied().unwrap_or(0.0);
        if let Some(outs) = edges.get(&u) {
            for &(v, frac) in outs {
                if let Some(&j) = idx_of.get(&v) {
                    adj_idx[i].push((j, frac));
                }
            }
        }
    }

    let mut n0_vec = vec![0.0_f64; n];
    for (id, count) in initial.iter() {
        if let Some(&i) = idx_of.get(&id) {
            n0_vec[i] = count;
        }
    }

    if has_cycle {
        // Cyclic custom-override fallback: dense n x n generator matrix exponential.
        let mut m_dense = vec![0.0_f64; n * n];
        for i in 0..n {
            let lam = lam_vec[i];
            m_dense[i * n + i] = -lam;
            for &(j, frac) in &adj_idx[i] {
                m_dense[j * n + i] += lam * frac;
            }
        }
        let (nt_vec, int_n_vec) = evolve_dense_cyclic(&m_dense, &n0_vec, n, elapsed_s);
        return pack_evolve_result(
            &order,
            &lam_vec,
            &nt_vec,
            &int_n_vec,
            None,
            elapsed_s,
        );
    }

    // 3. Acyclic DAG: check if any node exceeds QSS_LAMBDA_T_THRESHOLD (2^60).
    let is_qss_node = |lam: f64| -> bool {
        let prod = lam * elapsed_s;
        !prod.is_finite() || prod > QSS_LAMBDA_T_THRESHOLD
    };
    let needs_qss = lam_vec.iter().copied().any(is_qss_node);

    if !needs_qss {
        let mut m = vec![0.0_f64; n * n];
        for i in 0..n {
            let lam = lam_vec[i];
            m[i * n + i] = -lam;
            for &(j, frac) in &adj_idx[i] {
                if j > i {
                    m[j * n + i] += lam * frac;
                }
            }
        }
        let (nt_vec, int_n_vec) = evolve_lower_triangular(&m, &n0_vec, n, elapsed_s);
        return pack_evolve_result(
            &order,
            &lam_vec,
            &nt_vec,
            &int_n_vec,
            None,
            elapsed_s,
        );
    }

    // 4. Extreme-stiffness QSS contraction: nodes with lam * t > 2^60 are in exact secular
    //    equilibrium on the slow timescale; contract them out so the slow matrix has s <= 62.
    let is_qss: Vec<bool> = lam_vec.iter().copied().map(is_qss_node).collect();
    let mut slow_nodes: Vec<usize> = Vec::new();
    let mut slow_of: Vec<Option<usize>> = vec![None; n];
    for (i, &qss) in is_qss.iter().enumerate() {
        if !qss {
            slow_of[i] = Some(slow_nodes.len());
            slow_nodes.push(i);
        }
    }

    let ns = slow_nodes.len();
    let mut n0_slow = vec![0.0_f64; ns];
    for (si, &orig_i) in slow_nodes.iter().enumerate() {
        n0_slow[si] = n0_vec[orig_i];
    }

    // Deposit any initial atoms starting on QSS nodes directly into their first slow descendants.
    let mut init_flow = vec![0.0_f64; n];
    for i in 0..n {
        if is_qss[i] {
            init_flow[i] += n0_vec[i];
        }
        let f = init_flow[i];
        if is_qss[i] && f > 0.0 {
            for &(j, frac) in &adj_idx[i] {
                if j > i {
                    if let Some(sj) = slow_of[j] {
                        n0_slow[sj] += f * frac;
                    } else {
                        init_flow[j] += f * frac;
                    }
                }
            }
        }
    }

    // Build contracted lower-triangular slow generator matrix M_slow (ns x ns).
    let mut m_slow = vec![0.0_f64; ns * ns];
    for (si, &orig_i) in slow_nodes.iter().enumerate() {
        let lam = lam_vec[orig_i];
        m_slow[si * ns + si] = -lam;
        if lam == 0.0 {
            continue;
        }
        let mut reach = vec![0.0_f64; n];
        for &(j, frac) in &adj_idx[orig_i] {
            if j > orig_i {
                reach[j] += frac;
            }
        }
        for u in (orig_i + 1)..n {
            let r = reach[u];
            if r == 0.0 {
                continue;
            }
            if let Some(su) = slow_of[u] {
                m_slow[su * ns + si] += lam * r;
            } else {
                for &(w, frac) in &adj_idx[u] {
                    if w > u {
                        reach[w] += r * frac;
                    }
                }
            }
        }
    }

    let (nt_slow, int_n_slow) = if ns > 0 {
        evolve_lower_triangular(&m_slow, &n0_slow, ns, elapsed_s)
    } else {
        (Vec::new(), Vec::new())
    };

    // Reconstruct full N(t), instantaneous activities A(t), and cumulative decays D(t) in topological order.
    let mut nt_full = vec![0.0_f64; n];
    let mut act_full = vec![0.0_f64; n];
    let mut decays_full = vec![0.0_f64; n];
    let mut incoming_act = vec![0.0_f64; n];
    let mut incoming_decays = vec![0.0_f64; n];

    for i in 0..n {
        if let Some(si) = slow_of[i] {
            let nt = nt_slow[si].max(0.0);
            nt_full[i] = nt;
            act_full[i] = (lam_vec[i] * nt).max(0.0);
            decays_full[i] = (lam_vec[i] * int_n_slow[si]).max(0.0);
        } else {
            // Ultra-stiff QSS node: instantaneous secular equilibrium A_i(t) = incoming_act[i],
            // cumulative decays D_i(t) = N_i(0) + incoming_decays[i].
            let act = incoming_act[i].max(0.0);
            act_full[i] = act;
            nt_full[i] = if lam_vec[i] > 0.0 {
                act / lam_vec[i]
            } else {
                0.0
            };
            decays_full[i] = (n0_vec[i] + incoming_decays[i]).max(0.0);
        }
        let a_i = act_full[i];
        let d_i = decays_full[i];
        for &(j, frac) in &adj_idx[i] {
            if j > i {
                incoming_act[j] += a_i * frac;
                incoming_decays[j] += d_i * frac;
            }
        }
    }

    let mut inv_out = Inventory::new();
    let mut acts_out = BTreeMap::new();
    let mut decays_out = BTreeMap::new();
    for (i, &id) in order.iter().enumerate() {
        if nt_full[i] > 0.0 {
            inv_out.add_atoms(id, nt_full[i]);
        }
        if act_full[i] > 0.0 {
            acts_out.insert(id, act_full[i]);
        }
        if decays_full[i] > 0.0 {
            decays_out.insert(id, decays_full[i]);
        }
    }
    EvolveResult {
        elapsed_s,
        inventory: inv_out,
        activities_bq: acts_out,
        cumulative_decays: decays_out,
    }
}

fn pack_evolve_result(
    order: &[NuclideId],
    lam_vec: &[f64],
    nt_vec: &[f64],
    int_n_vec: &[f64],
    explicit_acts: Option<&[f64]>,
    elapsed_s: f64,
) -> EvolveResult {
    let mut inv_out = Inventory::new();
    let mut acts_out = BTreeMap::new();
    let mut decays_out = BTreeMap::new();
    for (i, &id) in order.iter().enumerate() {
        let nt = nt_vec[i].max(0.0);
        if nt > 0.0 {
            inv_out.add_atoms(id, nt);
        }
        let act = explicit_acts
            .map_or_else(|| lam_vec[i] * nt, |acts| acts[i])
            .max(0.0);
        if act > 0.0 {
            acts_out.insert(id, act);
        }
        let d = (lam_vec[i] * int_n_vec[i]).max(0.0);
        if d > 0.0 {
            decays_out.insert(id, d);
        }
    }
    EvolveResult {
        elapsed_s,
        inventory: inv_out,
        activities_bq: acts_out,
        cumulative_decays: decays_out,
    }
}

/// Core Van Loan (1978) scaling-and-squaring solver for a lower-triangular Metzler matrix `m`
/// ($n \times n$, row-major, $\|t\mathbf{M}\|_\infty \le 2^{61}$).
///
/// Anchors diagonals to their exact closed forms $\exp(-\lambda_i \tau_k)$ and
/// $\tau_k \varphi_1(\lambda_i \tau_k)$ after each squaring step so off-diagonal squarings are
/// 100% non-negative and slow parents never suffer `1.0 + tiny` precision loss.
/// Returns `(N(t), ∫₀ᵗ N(τ) dτ)`.
pub(crate) fn evolve_lower_triangular(
    m: &[f64],
    n0: &[f64],
    n: usize,
    t: f64,
) -> (Vec<f64>, Vec<f64>) {
    if n == 0 {
        return (Vec::new(), Vec::new());
    }

    // Compute infinity norm of t * M to select scaling s so ||H||_inf <= 0.5.
    let mut norm_inf = 0.0_f64;
    for i in 0..n {
        let mut row_sum = 0.0_f64;
        for j in 0..=i {
            row_sum += (m[i * n + j] * t).abs();
        }
        if row_sum > norm_inf {
            norm_inf = row_sum;
        }
    }

    let s: u32 = if norm_inf > 0.5 {
        ((norm_inf / 0.5).log2().ceil().max(0.0) as u32).min(1020)
    } else {
        0
    };
    let scale = 0.5_f64.powi(s as i32);
    let dt = t * scale;

    // H = dt * M (lower-triangular, ||H||_inf <= 0.5)
    let mut h = vec![0.0_f64; n * n];
    for i in 0..n {
        for j in 0..=i {
            h[i * n + j] = m[i * n + j] * dt;
        }
    }

    // Taylor series of order 18:
    //   E0 = sum_{r=0..=18} H^r / r!
    //   I0 = dt * sum_{r=0..=18} H^r / (r + 1)!
    let mut e = vec![0.0_f64; n * n];
    let mut integ = vec![0.0_f64; n * n];
    let mut term = vec![0.0_f64; n * n];
    let mut next_term = vec![0.0_f64; n * n];
    for i in 0..n {
        term[i * n + i] = 1.0;
    }

    for r in 1..=18_usize {
        mul_lower(&term, &h, &mut next_term, n);
        let inv_r = 1.0 / (r as f64);
        let inv_r1 = 1.0 / ((r + 1) as f64);
        let mut max_entry = 0.0_f64;
        for i in 0..n {
            for j in 0..=i {
                let idx = i * n + j;
                let v = next_term[idx] * inv_r;
                term[idx] = v;
                if i != j {
                    e[idx] += v;
                    integ[idx] += dt * v * inv_r1;
                }
                let av = v.abs();
                if av > max_entry {
                    max_entry = av;
                }
            }
        }
        if max_entry < 1e-22 {
            break;
        }
    }

    // Clamp tiny negative floating-point dust on off-diagonals and set exact closed-form diagonals.
    for i in 0..n {
        for j in 0..i {
            let idx = i * n + j;
            if e[idx] < 0.0 {
                e[idx] = 0.0;
            }
            if integ[idx] < 0.0 {
                integ[idx] = 0.0;
            }
        }
        let lam_dt = (-m[i * n + i]).max(0.0) * dt;
        e[i * n + i] = (-lam_dt).exp();
        integ[i * n + i] = dt * phi1_decay(lam_dt);
    }

    // Non-negative squaring: I_{k+1} = I_k + E_k * I_k, E_{k+1} = E_k * E_k,
    // re-anchoring diagonals to exact closed forms at tau = 2^{k+1} * dt.
    let mut tmp_e = vec![0.0_f64; n * n];
    let mut tmp_i = vec![0.0_f64; n * n];
    let mut tau = dt;
    for _ in 0..s {
        tau *= 2.0;
        mul_lower(&e, &integ, &mut tmp_i, n);
        for i in 0..n {
            for j in 0..i {
                let idx = i * n + j;
                integ[idx] += tmp_i[idx];
            }
        }
        mul_lower(&e, &e, &mut tmp_e, n);
        e.copy_from_slice(&tmp_e);
        for i in 0..n {
            let lam_tau = (-m[i * n + i]).max(0.0) * tau;
            e[i * n + i] = (-lam_tau).exp();
            integ[i * n + i] = tau * phi1_decay(lam_tau);
        }
    }

    let mut nt = vec![0.0_f64; n];
    let mut int_n = vec![0.0_f64; n];
    for i in 0..n {
        let mut s_n = 0.0;
        let mut s_i = 0.0;
        for (j, &n0_j) in n0.iter().enumerate().take(i + 1) {
            let idx = i * n + j;
            s_n += e[idx] * n0_j;
            s_i += integ[idx] * n0_j;
        }
        nt[i] = s_n;
        int_n[i] = s_i;
    }
    (nt, int_n)
}

/// Dense scaling-and-squaring fallback used only when custom user overrides form a cycle.
fn evolve_dense_cyclic(m: &[f64], n0: &[f64], n: usize, t: f64) -> (Vec<f64>, Vec<f64>) {
    let mut norm_inf = 0.0_f64;
    for i in 0..n {
        let mut row_sum = 0.0_f64;
        for j in 0..n {
            row_sum += (m[i * n + j] * t).abs();
        }
        if row_sum > norm_inf {
            norm_inf = row_sum;
        }
    }
    let s: u32 = if norm_inf > 0.5 {
        ((norm_inf / 0.5).log2().ceil().max(0.0) as u32).min(1020)
    } else {
        0
    };
    let dt = t * 0.5_f64.powi(s as i32);
    let h: Vec<f64> = m.iter().map(|&v| v * dt).collect();

    let mut e = vec![0.0_f64; n * n];
    let mut integ = vec![0.0_f64; n * n];
    let mut term = vec![0.0_f64; n * n];
    let mut next_term = vec![0.0_f64; n * n];
    for i in 0..n {
        term[i * n + i] = 1.0;
        e[i * n + i] = 1.0;
        integ[i * n + i] = dt;
    }
    for r in 1..=18_usize {
        mul_dense(&term, &h, &mut next_term, n);
        let inv_r = 1.0 / (r as f64);
        let inv_r1 = 1.0 / ((r + 1) as f64);
        let mut max_entry = 0.0_f64;
        for idx in 0..(n * n) {
            let v = next_term[idx] * inv_r;
            term[idx] = v;
            e[idx] += v;
            integ[idx] += dt * v * inv_r1;
            max_entry = max_entry.max(v.abs());
        }
        if max_entry < 1e-22 {
            break;
        }
    }
    let mut tmp_e = vec![0.0_f64; n * n];
    let mut tmp_i = vec![0.0_f64; n * n];
    for _ in 0..s {
        mul_dense(&e, &integ, &mut tmp_i, n);
        for idx in 0..(n * n) {
            integ[idx] += tmp_i[idx];
        }
        mul_dense(&e, &e, &mut tmp_e, n);
        e.copy_from_slice(&tmp_e);
    }
    let mut nt = vec![0.0_f64; n];
    let mut int_n = vec![0.0_f64; n];
    for i in 0..n {
        let mut s_n = 0.0;
        let mut s_i = 0.0;
        for (j, &n0_j) in n0.iter().enumerate() {
            s_n += e[i * n + j] * n0_j;
            s_i += integ[i * n + j] * n0_j;
        }
        nt[i] = s_n;
        int_n[i] = s_i;
    }
    (nt, int_n)
}

/// Multiply two lower-triangular `n x n` row-major matrices: `out = a * b`.
fn mul_lower(a: &[f64], b: &[f64], out: &mut [f64], n: usize) {
    for i in 0..n {
        let row_i = i * n;
        for j in 0..=i {
            let mut sum = 0.0_f64;
            for k in j..=i {
                sum += a[row_i + k] * b[k * n + j];
            }
            out[row_i + j] = sum;
        }
    }
}

/// Multiply two dense `n x n` row-major matrices: `out = a * b`.
fn mul_dense(a: &[f64], b: &[f64], out: &mut [f64], n: usize) {
    for i in 0..n {
        let row_i = i * n;
        for j in 0..n {
            let mut sum = 0.0_f64;
            for k in 0..n {
                sum += a[row_i + k] * b[k * n + j];
            }
            out[row_i + j] = sum;
        }
    }
}

impl DecayDb {
    /// Deterministically evolve a nuclide [`Inventory`] forward by `elapsed_s` seconds
    /// using the coupled Bateman decay equations.
    pub fn evolve(
        &self,
        initial: &Inventory,
        elapsed_s: f64,
        options: EvolveOptions,
    ) -> EvolveResult {
        solve_bateman_with_overrides(self, initial, elapsed_s, options, &[])
    }

    /// Deterministically evolve a nuclide [`Inventory`] forward by `elapsed_s` seconds,
    /// shadowing or extending database records with runtime [`NuclideOverride`] entries.
    pub fn evolve_with_overrides(
        &self,
        initial: &Inventory,
        elapsed_s: f64,
        options: EvolveOptions,
        overrides: &[NuclideOverride],
    ) -> EvolveResult {
        solve_bateman_with_overrides(self, initial, elapsed_s, options, overrides)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn activity_unit_conversions_match_exact_bipm_definitions() {
        assert_eq!(ActivityUnit::Ci.to_bq(1.0), 3.7e10);
        assert!((ActivityUnit::UCi.to_bq(1.0) - 3.7e4).abs() < 1e-9);
        assert!((ActivityUnit::Dpm.to_bq(60.0) - 1.0).abs() < 1e-12);
        assert!((ActivityUnit::MBq.from_bq(3.7e10) - 37_000.0).abs() < 1e-6);
    }

    #[test]
    fn degenerate_equal_lambda_chain_has_no_nan_and_matches_analytic_limit() {
        // Synthetic 3-step chain A -> B -> C (stable) with IDENTICAL decay constants λ_A = λ_B = λ:
        // Exact analytical solution:
        //   N_A(t) = N0 * exp(-λt)
        //   N_B(t) = N0 * (λt) * exp(-λt)
        //   N_C(t) = N0 * (1 - (1 + λt) * exp(-λt))
        let lam = 0.25_f64;
        let t = 4.0_f64;
        let n0 = 1e12_f64;
        let m = [
            -lam, 0.0, 0.0, // A
            lam, -lam, 0.0, // B
            0.0, lam, 0.0, // C (stable)
        ];
        let (nt, int_n) = evolve_lower_triangular(&m, &[n0, 0.0, 0.0], 3, t);

        let lt = lam * t;
        let exp_lt = (-lt).exp();
        let expected_a = n0 * exp_lt;
        let expected_b = n0 * lt * exp_lt;
        let expected_c = n0 * (1.0 - (1.0 + lt) * exp_lt);

        assert!((nt[0] - expected_a).abs() / n0 < 1e-13);
        assert!((nt[1] - expected_b).abs() / n0 < 1e-13);
        assert!((nt[2] - expected_c).abs() / n0 < 1e-13);
        // Atom conservation
        assert!(((nt[0] + nt[1] + nt[2]) - n0).abs() / n0 < 1e-13);
        // Cumulative decays of A = N0 - N_A(t), decays of B = N_C(t)
        assert!((lam * int_n[0] - (n0 - expected_a)).abs() / n0 < 1e-13);
        assert!((lam * int_n[1] - expected_c).abs() / n0 < 1e-13);
    }

    #[cfg(feature = "emissions")]
    #[test]
    fn ba140_la140_transient_equilibrium_and_sr90_y90_secular_equilibrium() {
        let db = DecayDb::all();

        // 1. Ba-140 (T1/2 = 12.753 d) -> La-140 (T1/2 = 1.6786 d) -> Ce-140 (stable):
        //    Textbook transient equilibrium:
        //    - Exact peak La-140 activity at t_max = ln(λ2 / λ1) / (λ2 - λ1) ≈ 5.657 d
        //    - Asymptotic activity ratio A(La-140) / A(Ba-140) -> T1 / (T1 - T2) ≈ 1.1516
        let ba140 = NuclideId::parse("Ba-140").unwrap();
        let la140 = NuclideId::parse("La-140").unwrap();
        let t1 = db.get(ba140).unwrap().half_life_s().value;
        let t2 = db.get(la140).unwrap().half_life_s().value;
        let lam1 = decay_constant(t1);
        let lam2 = decay_constant(t2);
        let t_max = (lam2 / lam1).ln() / (lam2 - lam1);

        let inv0 = Inventory::new().with_atoms(ba140, 1e15);
        let res_peak = db.evolve(&inv0, t_max, EvolveOptions::default());

        // Exact atom conservation across Ba-140 + La-140 + Ce-140
        assert!(
            (res_peak.inventory.total_atoms() - 1e15).abs() / 1e15 < 1e-12,
            "total atoms = {}",
            res_peak.inventory.total_atoms()
        );

        let a_peak = res_peak.inventory.activity_bq(db, la140);
        let a_early = db
            .evolve(&inv0, t_max * 0.5, EvolveOptions::default())
            .inventory
            .activity_bq(db, la140);
        let a_late = db
            .evolve(&inv0, t_max * 1.5, EvolveOptions::default())
            .inventory
            .activity_bq(db, la140);
        assert!(a_peak > a_early && a_peak > a_late);

        // Asymptotic transient equilibrium ratio after 20 half-lives of La-140
        let res_asym = db.evolve(&inv0, 20.0 * t2, EvolveOptions::default());
        let ratio_asym =
            res_asym.inventory.activity_bq(db, la140) / res_asym.inventory.activity_bq(db, ba140);
        let expected_ratio = t1 / (t1 - t2);
        assert!(
            (ratio_asym - expected_ratio).abs() / expected_ratio < 1e-4,
            "got {ratio_asym}, expected {expected_ratio}"
        );

        // 2. Sr-90 (T1/2 = 28.8 y) -> Y-90 (T1/2 = 64.0 h) -> Zr-90 (stable) secular equilibrium:
        let sr90 = NuclideId::parse("Sr-90").unwrap();
        let y90 = NuclideId::parse("Y-90").unwrap();
        let sr_inv = Inventory::new()
            .with_activity_bq(db, sr90, 1e6)
            .expect("Sr-90 is unstable");
        let sr_res = db.evolve(&sr_inv, 40.0 * 86_400.0, EvolveOptions::default());
        let sec_ratio =
            sr_res.inventory.activity_bq(db, y90) / sr_res.inventory.activity_bq(db, sr90);
        assert!(
            (sec_ratio - 1.0).abs() < 1e-3,
            "expected Y-90 / Sr-90 secular equilibrium ratio ≈ 1.0, got {sec_ratio}"
        );

        // 3. Stiff multi-step branching chain: Th-232 (T1/2 = 1.4e10 y) -> ... -> Po-212 (3e-7 s) -> Pb-208
        let th232 = NuclideId::parse("Th-232").unwrap();
        let th_inv = Inventory::new().with_atoms(th232, 1e20);
        let th_res = db.evolve(&th_inv, 1e10, EvolveOptions::default());
        assert!(
            (th_res.inventory.total_atoms() - 1e20).abs() / 1e20 < 1e-6,
            "stiff Th-232 chain atom conservation failed: {}",
            th_res.inventory.total_atoms()
        );
    }

    #[test]
    fn activity_unit_display_parse_and_scaling() {
        assert_eq!(ActivityUnit::ALL.len(), 11);
        for &u in ActivityUnit::ALL {
            let s = u.to_string();
            assert_eq!(s, u.symbol());
            assert_eq!(s.parse::<ActivityUnit>().unwrap(), u);
        }
        assert_eq!(ActivityUnit::UCi.to_string(), "uCi");
        assert_eq!("µCi".parse::<ActivityUnit>().unwrap(), ActivityUnit::UCi);
        assert_eq!("μCi".parse::<ActivityUnit>().unwrap(), ActivityUnit::UCi);
        assert_eq!("dpm".parse::<ActivityUnit>().unwrap(), ActivityUnit::Dpm);
        assert!("bogus".parse::<ActivityUnit>().is_err());

        assert_eq!(ActivityUnit::scale_si(0.0), (0.0, ActivityUnit::Bq));
        assert_eq!(ActivityUnit::scale_si(0.5), (0.5, ActivityUnit::Bq));
        assert_eq!(ActivityUnit::scale_si(2_500.0), (2.5, ActivityUnit::KBq));
        assert_eq!(ActivityUnit::scale_si(3.0e6), (3.0, ActivityUnit::MBq));
        assert_eq!(ActivityUnit::scale_si(4.0e12), (4.0, ActivityUnit::TBq));

        let (scaled, unit) = ActivityUnit::scale_si_uncertain(Uncertain::new(2_000.0, 100.0));
        assert_eq!(unit, ActivityUnit::KBq);
        assert!((scaled.value - 2.0).abs() < 1e-12);
        assert!((scaled.uncertainty.unwrap() - 0.1).abs() < 1e-12);
    }

    #[test]
    fn single_nuclide_decay_and_integrated_decays() {
        let a = decay_activity_uncertain(Uncertain::new(1000.0, 50.0), 100.0, 100.0);
        assert!((a.value - 500.0).abs() < 1e-12);
        assert!((a.uncertainty.unwrap() - 25.0).abs() < 1e-12);

        // Non-positive or infinite half-life => no decay
        assert_eq!(decay_activity(1000.0, 0.0, 100.0), 1000.0);
        assert_eq!(decay_activity(1000.0, f64::INFINITY, 100.0), 1000.0);

        // One half-life of decays: N = A0 * (T / ln2) * 0.5
        let n = integrated_decays_uncertain(Uncertain::new(1000.0, 10.0), 100.0, 100.0);
        let expected = 1000.0 * (100.0 / std::f64::consts::LN_2) * 0.5;
        assert!((n.value - expected).abs() < 1e-9);
        assert!((n.uncertainty.unwrap() - expected * 0.01).abs() < 1e-9);

        assert_eq!(integrated_decays(1000.0, 100.0, 0.0), 0.0);
        assert_eq!(integrated_decays(1000.0, -1.0, 5.0), 5000.0);
        assert_eq!(integrated_decays(1000.0, f64::INFINITY, 5.0), 5000.0);
    }

    #[test]
    fn time_unit_and_half_life_formatting() {
        assert_eq!(TimeUnit::ALL.len(), 7);
        for &u in TimeUnit::ALL {
            let s = u.to_string();
            assert_eq!(s, u.symbol());
            assert_eq!(s.parse::<TimeUnit>().unwrap(), u);
        }
        assert_eq!("µs".parse::<TimeUnit>().unwrap(), TimeUnit::Us);
        assert!("bogus".parse::<TimeUnit>().is_err());

        assert_eq!(TimeUnit::scale(0.0), (0.0, TimeUnit::S));
        assert_eq!(TimeUnit::scale(120.0), (2.0, TimeUnit::Min));
        assert_eq!(TimeUnit::scale(1e-7).1, TimeUnit::Us);

        assert_eq!(format_half_life(f64::INFINITY), "stable");
        assert_eq!(format_half_life(f64::NAN), "unknown");
        assert_eq!(format_half_life(0.0), "0 s");
        assert_eq!(format_half_life(5e-6), "5.00 µs");
        assert_eq!(format_half_life(0.025), "25.00 ms");
        assert_eq!(format_half_life(42.0), "42.00 s");
        assert_eq!(format_half_life(120.0), "2.00 min");
        assert_eq!(format_half_life(7200.0), "2.00 h");
        assert_eq!(format_half_life(86_400.0 * 3.0), "3.00 days");
        assert_eq!(format_half_life(31_557_600.0 * 5.0), "5.00 yr");
    }

    #[cfg(feature = "emissions")]
    #[test]
    fn isomer_ingrowth_overrides_and_extreme_stiff_qss_are_accurate() {
        let db = DecayDb::all();
        let cs137 = NuclideId::parse("Cs-137").unwrap();
        let ba137m = NuclideId::parse("Ba-137m").unwrap();
        let u238 = NuclideId::parse("U-238").unwrap();
        let pa234m = NuclideId::parse("Pa-234m").unwrap();
        let i135 = NuclideId::parse("I-135").unwrap();
        let xe135m = NuclideId::parse("Xe-135m").unwrap();
        let mo99 = NuclideId::parse("Mo-99").unwrap();
        let tc99m = NuclideId::parse("Tc-99m").unwrap();
        let th232 = NuclideId::parse("Th-232").unwrap();
        let tl208 = NuclideId::parse("Tl-208").unwrap();

        // 1. Cs-137 -> Ba-137m (94.7%) secular equilibrium after 1 h
        let inv_cs = Inventory::new().with_activity_bq(db, cs137, 1.0).unwrap();
        let res_cs = db.evolve(&inv_cs, 3_600.0, EvolveOptions::default());
        assert!((res_cs.activity_bq(ba137m) - 0.947).abs() < 0.003);

        // 2. U-238 -> Th-234 -> Pa-234m secular equilibrium after 10 yr
        let inv_u = Inventory::new().with_activity_bq(db, u238, 1.0).unwrap();
        let res_u = db.evolve(&inv_u, 10.0 * 31_557_600.0, EvolveOptions::default());
        assert!((res_u.activity_bq(pa234m) - 1.0).abs() < 1e-3);

        // 3. I-135 -> Xe-135m (16.5%) + Mo-99 -> Tc-99m (87.6%) transient equilibrium
        let inv_i = Inventory::new().with_activity_bq(db, i135, 1.0).unwrap();
        let res_i = db.evolve(&inv_i, 7_200.0, EvolveOptions::default());
        assert!(res_i.activity_bq(xe135m) > 0.10);

        let inv_mo = Inventory::new().with_activity_bq(db, mo99, 1.0).unwrap();
        let res_mo = db.evolve(&inv_mo, 48.0 * 3_600.0, EvolveOptions::default());
        let ratio_tc_mo = res_mo.activity_bq(tc99m) / res_mo.activity_bq(mo99);
        assert!((ratio_tc_mo - 0.9638).abs() < 0.01, "got {ratio_tc_mo}");

        // 4. Extreme elapsed time (1e302 s) and synthetic ultra-fast daughter (lam = 1e305 s^-1)
        let inv_th = Inventory::new().with_activity_bq(db, th232, 1.0).unwrap();
        let huge_s = 1e302_f64;
        let res_huge = db.evolve(&inv_th, huge_s, EvolveOptions::default());
        assert_eq!(res_huge.activity_bq(th232), 0.0);
        assert_eq!(res_huge.activity_bq(tl208), 0.0);
        let th_lam = decay_constant(db.get(th232).unwrap().half_life_s().value);
        let expected_th_avg = 1.0 / (th_lam * huge_s);
        assert!(
            (res_huge.average_activity_bq(th232) - expected_th_avg).abs() / expected_th_avg
                < 1e-12
        );
        assert!(
            (res_huge.average_activity_bq(tl208) / res_huge.average_activity_bq(th232) - 0.3593)
                .abs()
                < 1e-4
        );

        // Runtime overrides (including ultra-fast daughter whose atoms underflow f64, plus cycle)
        let overrides = [
            NuclideOverride {
                id: cs137,
                half_life_s: std::f64::consts::LN_2,
                branches: vec![(Some(ba137m), 100.0, DecayModeKind::IsomericTransition)],
            },
            NuclideOverride {
                id: ba137m,
                half_life_s: std::f64::consts::LN_2 / 1e305,
                branches: vec![],
            },
        ];
        let stiff_inv = Inventory::new().with_atoms(cs137, 1.0);
        let res_stiff =
            db.evolve_with_overrides(&stiff_inv, 100.0, EvolveOptions::default(), &overrides);
        let expected = (-100.0_f64).exp();
        assert!((res_stiff.activity_bq(cs137) - expected).abs() / expected < 1e-12);
        assert!((res_stiff.activity_bq(ba137m) - expected).abs() / expected < 1e-12);

        let cyclic = [
            NuclideOverride {
                id: cs137,
                half_life_s: 100.0,
                branches: vec![(Some(ba137m), 100.0, DecayModeKind::BetaMinus)],
            },
            NuclideOverride {
                id: ba137m,
                half_life_s: 50.0,
                branches: vec![(Some(cs137), 100.0, DecayModeKind::IsomericTransition)],
            },
        ];
        let res_cyc =
            db.evolve_with_overrides(&stiff_inv, 10.0, EvolveOptions::default(), &cyclic);
        assert!(res_cyc.activity_bq(cs137) > 0.0 && res_cyc.activity_bq(ba137m) > 0.0);
    }
}
