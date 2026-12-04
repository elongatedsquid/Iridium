use crate::constant::*;
use crate::mmodel::mass_model;
use crate::nuclide_id::NuclideId;
use crate::nuclidedata::{
    atomic_mass::ATOMIC_MASS,
    index::{SYMBOL, SYMBOL_INDEX},
    lang::*,
    spinparity::SPIN_PARITY,
};
use crate::traits::ChemElement;

/// Efficient representation of nuclide
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash)]
pub struct Nuclide {
    idx: usize,
}

impl std::fmt::Display for Nuclide {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let (z, n) = self.isotope();
        write!(f, "{}-{}", SYMBOL[z - 1], n)
    }
}

impl std::str::FromStr for Nuclide {
    type Err = &'static str;

    fn from_str(input: &str) -> Result<Self, Self::Err> {
        match Nuclide::new(input) {
            Some(x) => Ok(x),
            None => Err("Parsing error"),
        }
    }
}

#[cfg(feature = "serde")]
impl serde::Serialize for Nuclide {
    fn serialize<S: serde::Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        serializer.serialize_str(&self.to_string())
    }
}

#[cfg(feature = "serde")]
impl<'de> serde::Deserialize<'de> for Nuclide {
    fn deserialize<D: serde::Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        let s = String::deserialize(deserializer)?;
        Self::new(&s).ok_or_else(|| serde::de::Error::custom(format!("invalid nuclide {s:?}")))
    }
}

impl Nuclide {
    /// Initializes a new ground-state `Nuclide` from common nuclide notations
    /// (e.g. `"U-235"`, `"U235"`, `"235U"`, `"u-235"`). Returns `None` for
    /// unknown nuclides or metastable isomers (use [`NuclideId::parse`] for isomers).
    /// ```
    ///         use nuclide::Nuclide;
    ///          
    ///         let u235 = Nuclide::new("U-235").unwrap();
    ///         assert_eq!(u235.to_string(),"U-235");
    /// ```
    pub fn new(input: &str) -> Option<Nuclide> {
        let id = NuclideId::parse(input).ok()?;
        if !id.is_ground_state() {
            return None;
        }
        id.to_ground_nuclide()
    }

    /// In : proton, neutron
    /// Out: Nuclide  
    pub fn from_nucleons_unchecked(protons: usize, neutrons: usize) -> Self {
        let (start, a_min, _) = SYMBOL_INDEX[protons - 1];
        let a = protons + neutrons;
        Nuclide {
            idx: start + a - a_min,
        }
    }

    /// In: proton, neutron
    /// Returns None if the Nuclide doesn't exist
    pub fn from_nucleons(protons: usize, neutrons: usize) -> Option<Self> {
        if protons == 0 {
            return None;
        }

        let (start, a_min, a_max) = *SYMBOL_INDEX.get(protons - 1)?;
        let a = protons + neutrons;
        (a_min..=a_max).contains(&a).then_some(Nuclide {
            idx: start + a - a_min,
        })
    }

    /// Construct a nuclide from a table index (`0..NUCLIDE_COUNT`), returning `None` if out of range.
    pub const fn assign(idx: usize) -> Option<Self> {
        if idx < NUCLIDE_COUNT {
            Some(Self { idx })
        } else {
            None
        }
    }

    pub(crate) const fn assign_unchecked(idx: usize) -> Self {
        Self { idx }
    }

    /// Transforms a nuclide to the given table index (`0..NUCLIDE_COUNT`), returning `false` if out of range.
    pub fn change(&mut self, idx: usize) -> bool {
        if idx < NUCLIDE_COUNT {
            self.idx = idx;
            true
        } else {
            false
        }
    }

    /// Returns the approximate mass (u) and binding energy (MeV) of a nuclide, theoretical or real,
    /// using the Duflo–Zuker DZ-10 mass model and CODATA 2022 `u c² = 931.49410242 MeV`.
    pub fn create(z: usize, n: usize) -> (f64, f64) {
        let b_e = mass_model(z + n, z);
        (
            (z as f64 * PROTONMASS + n as f64 * NEUTRONMASS) - (b_e / DALTON_MEV),
            b_e,
        )
    }

    /// Empirical atomic mass excess `Δ = (M - A) · u c²` in keV (AME2020 / CODATA 2022).
    pub fn mass_excess_kev(&self) -> f64 {
        let (_, a) = self.isotope();
        (self.am() - a as f64) * DALTON_MEV * 1_000.0
    }

    /// Empirical total nuclear binding energy in MeV from neutral atomic masses (AME2020):
    /// `B(Z, N) = [Z · m(¹H) + N · m_n - M(Z, A)] · u c²`.
    pub fn empirical_binding_energy(&self) -> f64 {
        let (z, n) = self.proton_neutron();
        let h1_mass = ATOMIC_MASS[0];
        (z as f64 * h1_mass + n as f64 * NEUTRONMASS - self.am()) * DALTON_MEV
    }

    /// Empirical nuclear binding energy per nucleon `B(Z, N) / A` in MeV.
    pub fn binding_energy_per_nucleon(&self) -> f64 {
        let (_, a) = self.isotope();
        self.empirical_binding_energy() / (a as f64)
    }

    /// Returns the underlying unique value. Can be used in conjunction with "assign" and "change" to rapidly create or
    /// convert nuclides without decay
    pub fn nuclide_index(&self) -> usize {
        self.idx
    }

    /// Returns the atomic number and the nucleon count
    pub fn isotope(&self) -> (usize, usize) {
        let z = self.atomic_num() as usize;
        let (start, a_min, _) = SYMBOL_INDEX[z - 1];
        let a = self.idx - start + a_min;
        (z, a)
    }

    ///Returns the element name.     
    pub fn element_name(&self, lang: Lang) -> String {
        let idx = self.atomic_num().wrapping_sub(1) as usize;
        match lang {
            Lang::En => NAME_EN[idx].to_string(),
            Lang::Es => NAME_ES[idx].to_string(),
            Lang::Pl => NAME_PL[idx].to_string(),
            Lang::De => NAME_DE[idx].to_string(),
            Lang::Fr => NAME_FR[idx].to_string(),
            Lang::Ru => NAME_RU[idx].to_string(),
        }
    }

    ///Returns the proton and neutron count
    pub fn proton_neutron(&self) -> (usize, usize) {
        let (z, a) = self.isotope();
        (z, a - z)
    }

    /// Approximate neutron separation energy
    pub fn neutron_separation(&self) -> f64 {
        let (z, n) = self.proton_neutron();
        mass_model(z + n, z) - mass_model(z + n - 1, z)
    }

    /// Approximate proton separation energy
    pub fn proton_separation(&self) -> f64 {
        let (z, n) = self.proton_neutron();
        mass_model(z + n, z) - mass_model(z + n - 1, z - 1)
    }

    /// returns a vector of all isotopes of the element
    pub fn isotope_list(&self) -> Vec<Self> {
        let proton = self.atomic_num() as usize;
        let start = SYMBOL_INDEX[proton - 1].0;
        let delta = SYMBOL_INDEX[proton - 1].2 - SYMBOL_INDEX[proton - 1].1;
        let mut n_vector = vec![];
        for i in 0..delta + 1 {
            n_vector.push(Nuclide::assign_unchecked(start + i))
        }
        n_vector
    }

    /// Returns the nuclide (if it exists) that has swapped proton-neutron count
    pub fn mirror(&self) -> Option<Self> {
        let (z, n) = self.proton_neutron();
        Nuclide::from_nucleons(n, z)
    }
    /*
      isobar = permutations of z+1,n-1 and z-1,n+1

    Iterate through the symbollist


    z-(z-i) n+(z-i)

    check that n+(z-i) is valid for the point z-(z-i)
      */
    /// Produces an iterator of all nuclides sorted by atomic number, e.g all hydrogen isotopes, all helium isotopes, ...
    pub fn list() -> Vec<Self> {
        (0..NUCLIDE_COUNT)
            .map(Nuclide::assign_unchecked)
            .collect::<Vec<Self>>()
    }

    /// Produces a list of all nuclides that share the same atomic number as the selected nuclide
    pub fn isobar_list(&self) -> Vec<Self> {
        let table = Nuclide::list();
        let mut isobars = vec![];
        let a = self.proton_neutron().0 + self.proton_neutron().1;
        for i in table {
            let (z, n) = i.proton_neutron();
            if (z + n) == a {
                isobars.push(i)
            }
        }
        isobars
    }

    /// Produces a list of nuclides that share the same number of neutrons
    pub fn isotone_list(&self) -> Vec<Self> {
        let n = self.proton_neutron().1;

        let mut n_vector = vec![];
        for (idx, el) in SYMBOL_INDEX.iter().enumerate() {
            let n_lo = el.1 - (idx + 1);
            let n_hi = el.2 - (idx + 1);
            if n >= n_lo && n <= n_hi {
                n_vector.push(Nuclide::from_nucleons_unchecked(idx + 1, n))
            }
        }
        n_vector
    }

    /// Returns the isomer-aware [`crate::NuclideId`] for this ground-state nuclide.
    pub fn id(&self) -> crate::NuclideId {
        crate::NuclideId::from(*self)
    }

    /// Look up this nuclide's evaluated decay and emission record in a [`crate::DecayDb`].
    pub fn decay_record<'a>(&self, db: &'a crate::DecayDb) -> Option<crate::NuclideRecordRef<'a>> {
        db.get(self.id())
    }

    /// Returns the spin and parity as an `(i8, i8)` pair (negatively signed for `-` parity),
    /// or `None` if unknown.
    pub fn spin_parity(&self) -> Option<(i8, i8)> {
        let sp = SPIN_PARITY[self.idx];
        if sp == (127, 127) {
            None
        } else {
            Some(sp)
        }
    }
}
