//! Standard shielding, environmental, actinide, and detector crystal materials.
//!
//! Combines a recursive-descent stoichiometric formula parser (backed directly by
//! [`Element`] natural-abundance atomic masses) with Bragg-additivity
//! photon attenuation and a built-in library of public-domain **PNNL-15870** (*Compendium
//! of Material Composition Data for Radiation Transport Modeling*) shielding/environmental
//! materials and common semiconductor/scintillator detector active media.

use std::sync::OnceLock;

use crate::element::Element;
use crate::nuclidedata::index::SYMBOL;
use crate::photoatomic::{
    AttenuationError, CrossSectionChannel, MAX_Z, element_mass_attenuation,
};
use crate::traits::ChemElement;

/// Maximum allowed parenthesis nesting depth in chemical formulas.
const MAX_FORMULA_DEPTH: usize = 32;

/// High-level functional grouping of a built-in or user-defined [`Material`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub enum MaterialCategory {
    /// Nuclear fuel and actinide metals/oxides (`Uranium`, `UO2`, `Plutonium`, `PuO2`, `Thorium`, `ThO2`).
    Actinide,
    /// Semiconductor, inorganic/organic scintillator, and neutron-detector active media.
    Detector,
    /// Structural, geological, biological, and atmospheric media (`Air`, `Water`, `Concrete`, `Soil`, `Tissue`).
    Environmental,
    /// Structural metals, alloys, and dedicated attenuators (`Lead`, `Iron`, `Tungsten`, `Copper`, etc.).
    #[default]
    Shielding,
}

impl MaterialCategory {
    /// Human-readable category label.
    #[must_use]
    pub const fn label(self) -> &'static str {
        match self {
            Self::Shielding => "Shielding & Metals",
            Self::Environmental => "Environmental & Structural",
            Self::Actinide => "Actinides & Nuclear Fuel",
            Self::Detector => "Detector Crystals & Media",
        }
    }
}

/// A physical shielding, environmental, fuel, or detector material defined by density and elemental mass fractions.
#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct Material {
    /// Functional classification of the material.
    #[cfg_attr(feature = "serde", serde(default))]
    pub category: MaterialCategory,
    /// Elemental composition as `(atomic_number, mass_fraction)` pairs normalized to sum to `1.0`.
    pub components: Vec<(u8, f64)>,
    /// Bulk mass density in `g/cm^3`.
    pub density_g_cm3: f64,
    /// Human-readable material name.
    pub name: String,
}

impl Material {
    /// Returns the mass-fraction weighted effective atomic number (`Z_eff`).
    ///
    /// Returns `0.0` if `components` is empty or has non-positive total weight.
    #[must_use]
    pub fn effective_z(&self) -> f64 {
        let mut weight_sum = 0.0;
        let mut weighted_z = 0.0;
        for &(atomic_num, weight) in &self.components {
            if weight.is_finite() && weight > 0.0 {
                weighted_z = weight.mul_add(f64::from(atomic_num), weighted_z);
                weight_sum += weight;
            }
        }
        if weight_sum > 0.0 {
            weighted_z / weight_sum
        } else {
            0.0
        }
    }

    /// Constructs a [`Material`] by parsing a stoichiometric chemical formula.
    ///
    /// Supports element symbols (`H`..`Cf`, `Z = 1..=98`), integer or floating-point
    /// subscripts (`H2O`, `Cd0.9Zn0.1Te`), and nested parentheses up to
    /// `MAX_FORMULA_DEPTH` (32) levels (`Ca(OH)2`). Stoichiometric counts are converted
    /// to normalized mass fractions using [`Element::am`](crate::traits::ChemElement::am).
    ///
    /// # Errors
    ///
    /// Returns [`AttenuationError::InvalidDensity`], [`AttenuationError::EmptyMaterial`],
    /// or [`AttenuationError::InvalidFormula`].
    pub fn from_formula<Name: Into<String>>(
        name: Name,
        formula: &str,
        density_g_cm3: f64,
    ) -> Result<Self, AttenuationError> {
        Self::from_formula_with_category(name, formula, density_g_cm3, MaterialCategory::Shielding)
    }

    /// Constructs a [`Material`] with an explicit [`MaterialCategory`] from a chemical formula.
    ///
    /// # Errors
    ///
    /// Returns [`AttenuationError::InvalidDensity`], [`AttenuationError::EmptyMaterial`],
    /// or [`AttenuationError::InvalidFormula`].
    pub fn from_formula_with_category<Name: Into<String>>(
        name: Name,
        formula: &str,
        density_g_cm3: f64,
        category: MaterialCategory,
    ) -> Result<Self, AttenuationError> {
        validate_density(density_g_cm3)?;
        if formula.trim().is_empty() {
            return Err(AttenuationError::EmptyMaterial);
        }

        let mut moles = [0.0_f64; MAX_Z as usize];
        let mut cursor = FormulaCursor::new(formula);
        cursor.parse_sequence(&mut moles, 1.0, false, 0)?;
        if moles.iter().any(|count| !count.is_finite()) {
            return Err(AttenuationError::InvalidFormula(format!(
                "stoichiometric count overflow in '{formula}'"
            )));
        }

        let mut total_mass = 0.0;
        for (idx, &count) in moles.iter().enumerate() {
            if count > 0.0 {
                let z = u8::try_from(idx + 1)
                    .map_err(|err| AttenuationError::InvalidFormula(format!("{formula}: {err}")))?;
                let weight = Element::from_protons(z).am();
                total_mass = count.mul_add(weight, total_mass);
            }
        }
        if !total_mass.is_finite() {
            return Err(AttenuationError::InvalidFormula(format!(
                "stoichiometric mass overflow in '{formula}'"
            )));
        }
        if total_mass <= 0.0 {
            return Err(AttenuationError::EmptyMaterial);
        }

        let mut components = Vec::new();
        for (idx, &count) in moles.iter().enumerate() {
            if count > 0.0 {
                let z = u8::try_from(idx + 1)
                    .map_err(|err| AttenuationError::InvalidFormula(format!("{formula}: {err}")))?;
                let weight = Element::from_protons(z).am();
                components.push((z, (count * weight) / total_mass));
            }
        }

        Ok(Self {
            category,
            components,
            density_g_cm3,
            name: name.into(),
        })
    }

    /// Constructs a [`Material`] from raw `(atomic_number, mass_fraction)` pairs, filtering
    /// out-of-range or non-positive entries and normalizing weights to sum to `1.0`.
    #[must_use]
    pub fn from_mass_fractions<Name: Into<String>>(
        name: Name,
        density_g_cm3: f64,
        raw: &[(u8, f64)],
        category: MaterialCategory,
    ) -> Self {
        let valid: Vec<(u8, f64)> = raw
            .iter()
            .copied()
            .filter(|&(z, w)| (1..=MAX_Z).contains(&z) && w.is_finite() && w > 0.0)
            .collect();
        let total: f64 = valid.iter().map(|&(_, w)| w).sum();
        let components = if total.is_finite() && total > 0.0 {
            valid.into_iter().map(|(z, w)| (z, w / total)).collect()
        } else {
            Vec::new()
        };
        Self {
            category,
            components,
            density_g_cm3,
            name: name.into(),
        }
    }

    /// Computes the linear attenuation coefficient `mu = rho * (mu/rho)` in `cm^-1`.
    ///
    /// # Errors
    ///
    /// Returns [`AttenuationError::InvalidDensity`] if `density_g_cm3` is
    /// non-positive or non-finite, or any error propagated from
    /// [`Self::mass_attenuation_cm2_per_g`].
    pub fn linear_attenuation_per_cm(
        &self,
        energy_kev: f64,
        channel: CrossSectionChannel,
    ) -> Result<f64, AttenuationError> {
        validate_density(self.density_g_cm3)?;
        let mu_rho = self.mass_attenuation_cm2_per_g(energy_kev, channel)?;
        Ok(self.density_g_cm3 * mu_rho)
    }

    /// Computes the mixture mass-attenuation coefficient (`cm^2/g`) using the Bragg additivity rule.
    ///
    /// # Errors
    ///
    /// Returns [`AttenuationError::EmptyMaterial`], [`AttenuationError::InvalidAtomicNumber`],
    /// or [`AttenuationError::EnergyOutOfRange`].
    pub fn mass_attenuation_cm2_per_g(
        &self,
        energy_kev: f64,
        channel: CrossSectionChannel,
    ) -> Result<f64, AttenuationError> {
        if self.components.is_empty() {
            return Err(AttenuationError::EmptyMaterial);
        }
        let mut weight_sum = 0.0;
        let mut weighted_mu = 0.0;
        for &(z, weight) in &self.components {
            if !weight.is_finite() || weight < 0.0 {
                return Err(AttenuationError::EmptyMaterial);
            }
            if weight == 0.0 {
                continue;
            }
            let elem_mu = element_mass_attenuation(z, energy_kev, channel)?;
            weighted_mu = weight.mul_add(elem_mu, weighted_mu);
            weight_sum += weight;
        }
        if !weight_sum.is_finite() || weight_sum <= 0.0 {
            return Err(AttenuationError::EmptyMaterial);
        }
        Ok(weighted_mu / weight_sum)
    }
}

struct FormulaCursor<'input> {
    bytes: &'input [u8],
    input: &'input str,
    pos: usize,
}

impl<'input> FormulaCursor<'input> {
    const fn new(input: &'input str) -> Self {
        Self {
            bytes: input.as_bytes(),
            input,
            pos: 0,
        }
    }

    fn parse_element_index(&mut self) -> Result<usize, AttenuationError> {
        let start = self.pos;
        self.pos += 1;
        if self.peek().is_some_and(|ch| ch.is_ascii_lowercase()) {
            self.pos += 1;
        }
        let symbol = self
            .input
            .get(start..self.pos)
            .ok_or_else(|| AttenuationError::InvalidFormula(self.input.to_owned()))?;
        SYMBOL[..MAX_Z as usize]
            .iter()
            .position(|&sym| sym == symbol)
            .ok_or_else(|| {
                AttenuationError::InvalidFormula(format!(
                    "unknown or unsupported element symbol '{symbol}' in '{}'",
                    self.input
                ))
            })
    }

    fn parse_optional_number(&mut self) -> Result<f64, AttenuationError> {
        self.skip_whitespace();
        let start = self.pos;
        let mut saw_dot = false;
        let mut saw_digit = false;
        while let Some(ch) = self.peek() {
            if ch.is_ascii_digit() {
                saw_digit = true;
                self.pos += 1;
            } else if ch == b'.' && !saw_dot {
                saw_dot = true;
                self.pos += 1;
            } else {
                break;
            }
        }
        if self.pos == start {
            return Ok(1.0);
        }
        if !saw_digit {
            return Err(AttenuationError::InvalidFormula(format!(
                "invalid subscript at offset {start} in '{}'",
                self.input
            )));
        }
        let token = self
            .input
            .get(start..self.pos)
            .ok_or_else(|| AttenuationError::InvalidFormula(self.input.to_owned()))?;
        let value = token.parse::<f64>().map_err(|err| {
            AttenuationError::InvalidFormula(format!(
                "invalid subscript '{token}' in '{}': {err}",
                self.input
            ))
        })?;
        if !value.is_finite() || value < 0.0 {
            return Err(AttenuationError::InvalidFormula(format!(
                "subscript must be finite and non-negative in '{}'",
                self.input
            )));
        }
        Ok(value)
    }

    fn parse_sequence(
        &mut self,
        moles: &mut [f64; MAX_Z as usize],
        multiplier: f64,
        expect_close: bool,
        depth: usize,
    ) -> Result<(), AttenuationError> {
        if depth > MAX_FORMULA_DEPTH {
            return Err(AttenuationError::InvalidFormula(format!(
                "parenthesis nesting exceeds {MAX_FORMULA_DEPTH} in '{}'",
                self.input
            )));
        }
        let mut saw_term = false;
        loop {
            self.skip_whitespace();
            match self.peek() {
                None => {
                    if expect_close {
                        return Err(AttenuationError::InvalidFormula(format!(
                            "unclosed '(' in '{}'",
                            self.input
                        )));
                    }
                    break;
                }
                Some(b')') => {
                    if !expect_close {
                        return Err(AttenuationError::InvalidFormula(format!(
                            "unexpected ')' in '{}'",
                            self.input
                        )));
                    }
                    if !saw_term {
                        return Err(AttenuationError::InvalidFormula(format!(
                            "empty group '()' in '{}'",
                            self.input
                        )));
                    }
                    self.pos += 1;
                    break;
                }
                Some(b'(') => {
                    self.pos += 1;
                    let mut group = [0.0_f64; MAX_Z as usize];
                    self.parse_sequence(&mut group, 1.0, true, depth + 1)?;
                    let factor = self.parse_optional_number()? * multiplier;
                    if !factor.is_finite() {
                        return Err(AttenuationError::InvalidFormula(format!(
                            "stoichiometric multiplier overflow in '{}'",
                            self.input
                        )));
                    }
                    for (dst, &src) in moles.iter_mut().zip(group.iter()) {
                        if src > 0.0 {
                            *dst = src.mul_add(factor, *dst);
                            if !dst.is_finite() {
                                return Err(AttenuationError::InvalidFormula(format!(
                                    "stoichiometric count overflow in '{}'",
                                    self.input
                                )));
                            }
                        }
                    }
                    saw_term = true;
                }
                Some(ch) if ch.is_ascii_uppercase() => {
                    let elem_idx = self.parse_element_index()?;
                    let count = self.parse_optional_number()? * multiplier;
                    if !count.is_finite() {
                        return Err(AttenuationError::InvalidFormula(format!(
                            "stoichiometric count overflow in '{}'",
                            self.input
                        )));
                    }
                    if let Some(slot) = moles.get_mut(elem_idx) {
                        *slot += count;
                        if !slot.is_finite() {
                            return Err(AttenuationError::InvalidFormula(format!(
                                "stoichiometric count overflow in '{}'",
                                self.input
                            )));
                        }
                    }
                    saw_term = true;
                }
                Some(_) => {
                    return Err(AttenuationError::InvalidFormula(format!(
                        "unexpected character at offset {} in '{}'",
                        self.pos, self.input
                    )));
                }
            }
        }
        Ok(())
    }

    fn peek(&self) -> Option<u8> {
        self.bytes.get(self.pos).copied()
    }

    fn skip_whitespace(&mut self) {
        while self.peek().is_some_and(|ch| ch.is_ascii_whitespace()) {
            self.pos += 1;
        }
    }
}

/// Returns the built-in PNNL-15870 shielding, environmental, actinide, and detector material library.
#[must_use]
pub fn builtin_materials() -> &'static [Material] {
    static MATERIALS: OnceLock<Vec<Material>> = OnceLock::new();
    MATERIALS.get_or_init(build_builtin_materials).as_slice()
}

/// Returns all built-in materials belonging to `category`.
#[must_use]
pub fn builtin_materials_by_category(category: MaterialCategory) -> Vec<&'static Material> {
    builtin_materials()
        .iter()
        .filter(|mat| mat.category == category)
        .collect()
}

/// Looks up a built-in material by name or common alias (case-insensitive, surrounding whitespace ignored).
#[must_use]
pub fn find_builtin_material(name: &str) -> Option<&'static Material> {
    let query = name.trim();
    if let Some(exact) = builtin_materials()
        .iter()
        .find(|material| material.name.eq_ignore_ascii_case(query))
    {
        return Some(exact);
    }
    let canonical = match query.to_ascii_lowercase().as_str() {
        "concrete" => "Concrete (Ordinary)",
        "hdpe" | "pe" => "Polyethylene",
        "pmma" | "plexiglass" | "lucite" => "Acrylic",
        "pyrex" => "Borosilicate Glass",
        "steel" => "Carbon Steel",
        "ss304" | "stainless steel" => "Stainless Steel 304",
        "nai" => "NaI(Tl)",
        "csi" => "CsI(Tl)",
        "labr3" => "LaBr3(Ce)",
        "sri2" => "SrI2(Eu)",
        "cdznte" => "CZT",
        "ge" | "germanium" => "HPGe",
        "si" => "Silicon",
        "li6 glass" | "gs20" => "Li-6 Glass (GS20)",
        "he3" | "he-3" => "He-3 Gas (4 atm)",
        "tissue" | "soft tissue" => "ICRU Tissue (Soft)",
        "pvt" | "plastic scintillator" => "PVT Scintillator",
        _ => return None,
    };
    builtin_materials()
        .iter()
        .find(|material| material.name.eq_ignore_ascii_case(canonical))
}

fn build_builtin_materials() -> Vec<Material> {
    let mut materials = build_metals_and_actinides();
    materials.extend(build_environmental_and_structural());
    materials.extend(build_detector_materials());
    materials
}

fn build_metals_and_actinides() -> Vec<Material> {
    use MaterialCategory::{Actinide, Shielding};
    vec![
        Material::from_mass_fractions("Lead", 11.342, &[(82, 1.0)], Shielding),
        Material::from_mass_fractions("Iron", 7.874, &[(26, 1.0)], Shielding),
        // PNNL-15870 Steel, Carbon
        Material::from_mass_fractions("Carbon Steel", 7.85, &[(6, 0.005), (26, 0.995)], Shielding),
        // PNNL-15870 Steel, Stainless 304
        Material::from_mass_fractions(
            "Stainless Steel 304",
            7.94,
            &[
                (6, 0.000_4),
                (14, 0.005),
                (15, 0.000_23),
                (16, 0.000_15),
                (24, 0.19),
                (25, 0.01),
                (26, 0.701_72),
                (28, 0.0925),
            ],
            Shielding,
        ),
        Material::from_mass_fractions("Aluminum", 2.7, &[(13, 1.0)], Shielding),
        Material::from_mass_fractions("Copper", 8.96, &[(29, 1.0)], Shielding),
        Material::from_mass_fractions("Tin", 7.31, &[(50, 1.0)], Shielding),
        Material::from_mass_fractions("Cadmium", 8.65, &[(48, 1.0)], Shielding),
        Material::from_mass_fractions("Tantalum", 16.65, &[(73, 1.0)], Shielding),
        Material::from_mass_fractions("Tungsten", 19.25, &[(74, 1.0)], Shielding),
        Material::from_mass_fractions("Bismuth", 9.78, &[(83, 1.0)], Shielding),
        Material::from_mass_fractions("Beryllium", 1.848, &[(4, 1.0)], Shielding),
        Material::from_mass_fractions("Uranium", 19.05, &[(92, 1.0)], Actinide),
        formula_builtin("UO2", "UO2", 10.97, Actinide),
        formula_builtin("U3O8", "U3O8", 8.30, Actinide),
        formula_builtin("UF6", "UF6", 5.09, Actinide),
        Material::from_mass_fractions("Plutonium", 19.816, &[(94, 1.0)], Actinide),
        formula_builtin("PuO2", "PuO2", 11.46, Actinide),
        Material::from_mass_fractions("Thorium", 11.72, &[(90, 1.0)], Actinide),
        formula_builtin("ThO2", "ThO2", 10.0, Actinide),
    ]
}

fn build_environmental_and_structural() -> Vec<Material> {
    use MaterialCategory::{Environmental, Shielding};
    vec![
        // PNNL-15870 Air, Dry (near sea level)
        Material::from_mass_fractions(
            "Air",
            0.001_205,
            &[
                (6, 0.000_124),
                (7, 0.755_268),
                (8, 0.231_781),
                (18, 0.012_827),
            ],
            Environmental,
        ),
        formula_builtin("Water", "H2O", 1.0, Environmental),
        // PNNL-15870 Concrete, Ordinary
        Material::from_mass_fractions(
            "Concrete (Ordinary)",
            2.3,
            &[
                (1, 0.0221),
                (6, 0.002_484),
                (8, 0.574_93),
                (11, 0.015_208),
                (12, 0.001_266),
                (13, 0.019_953),
                (14, 0.304_627),
                (19, 0.010_045),
                (20, 0.042_951),
                (26, 0.006_435),
            ],
            Environmental,
        ),
        // PNNL-15870 Concrete, Barite (Type BA)
        Material::from_mass_fractions(
            "Concrete (High-Density)",
            3.35,
            &[
                (1, 0.003_585),
                (8, 0.311_622),
                (12, 0.001_195),
                (13, 0.004_183),
                (14, 0.010_457),
                (16, 0.107_858),
                (20, 0.050_194),
                (26, 0.047_505),
                (56, 0.463_4),
            ],
            Environmental,
        ),
        formula_builtin("Polyethylene", "C2H4", 0.94, Shielding),
        // PNNL-15870 Borated Polyethylene (5 wt% natural boron)
        Material::from_mass_fractions(
            "Borated Polyethylene (5% B)",
            1.00,
            &[(1, 0.125_355), (5, 0.050_000), (6, 0.824_645)],
            Shielding,
        ),
        formula_builtin("PVC", "C2H3Cl", 1.3, Environmental),
        formula_builtin("Acrylic", "C5H8O2", 1.19, Environmental),
        // PNNL-15870 Borosilicate Glass (Pyrex)
        Material::from_mass_fractions(
            "Borosilicate Glass",
            2.23,
            &[
                (5, 0.040_064),
                (8, 0.539_562),
                (11, 0.028_191),
                (13, 0.011_644),
                (14, 0.377_22),
                (19, 0.003_321),
            ],
            Environmental,
        ),
        Material::from_mass_fractions(
            "Dry Soil",
            1.5,
            &[
                (8, 0.5),
                (11, 0.005),
                (12, 0.01),
                (13, 0.06),
                (14, 0.36),
                (19, 0.015),
                (20, 0.02),
                (26, 0.03),
            ],
            Environmental,
        ),
        // PNNL-15870 Wood (Southern Pine)
        Material::from_mass_fractions(
            "Wood",
            0.64,
            &[
                (1, 0.059_642),
                (6, 0.497_018),
                (7, 0.004_97),
                (8, 0.427_435),
                (12, 0.001_988),
                (16, 0.004_97),
                (19, 0.001_988),
                (20, 0.001_988),
            ],
            Environmental,
        ),
        // PNNL-15870 Tissue, Soft (ICRU Four-Component)
        Material::from_mass_fractions(
            "ICRU Tissue (Soft)",
            1.00,
            &[
                (1, 0.101_172),
                (6, 0.111_000),
                (7, 0.026_000),
                (8, 0.761_828),
            ],
            Environmental,
        ),
    ]
}

fn build_detector_materials() -> Vec<Material> {
    use MaterialCategory::Detector;
    vec![
        // Thallium-doped sodium iodide (~0.1 mol% Tl)
        formula_builtin("NaI(Tl)", "Na0.999Tl0.001I", 3.667, Detector),
        // Thallium-doped cesium iodide
        formula_builtin("CsI(Tl)", "Cs0.999Tl0.001I", 4.51, Detector),
        // Sodium-doped cesium iodide
        formula_builtin("CsI(Na)", "Cs0.999Na0.001I", 4.51, Detector),
        // Cerium-doped lanthanum bromide (5 mol% Ce)
        formula_builtin("LaBr3(Ce)", "La0.95Ce0.05Br3", 5.08, Detector),
        // Cerium bromide
        formula_builtin("CeBr3", "CeBr3", 5.10, Detector),
        // Europium-doped strontium iodide (3 mol% Eu)
        formula_builtin("SrI2(Eu)", "Sr0.97Eu0.03I2", 4.55, Detector),
        // Bismuth germanate
        formula_builtin("BGO", "Bi4Ge3O12", 7.13, Detector),
        // Lutetium-yttrium oxyorthosilicate
        formula_builtin("LYSO", "Lu1.8Y0.2SiO5", 7.10, Detector),
        // Cadmium zinc telluride (10 mol% Zn)
        formula_builtin("CZT", "Cd0.9Zn0.1Te", 5.78, Detector),
        // Cadmium telluride
        formula_builtin("CdTe", "CdTe", 5.85, Detector),
        // High-purity germanium crystal (at ~77 K)
        Material::from_mass_fractions("HPGe", 5.323, &[(32, 1.0)], Detector),
        // Silicon semiconductor diode/PIN/SDD
        Material::from_mass_fractions("Silicon", 2.329, &[(14, 1.0)], Detector),
        // Elpasolite dual gamma/neutron scintillator Cs2LiYCl6(Ce)
        formula_builtin("CLYC", "Cs2LiY0.99Ce0.01Cl6", 3.31, Detector),
        // PNNL-15870 / GS20 cerium-activated lithium-6 silicate glass
        Material::from_mass_fractions(
            "Li-6 Glass (GS20)",
            2.50,
            &[
                (3, 0.074_2),
                (8, 0.476_2),
                (12, 0.024_2),
                (13, 0.095_2),
                (14, 0.261_8),
                (58, 0.068_4),
            ],
            Detector,
        ),
        // He-3 proportional counter gas at 4 atm and 10 atm (293 K, 3.016 g/mol)
        Material::from_mass_fractions("He-3 Gas (4 atm)", 0.000_502, &[(2, 1.0)], Detector),
        Material::from_mass_fractions("He-3 Gas (10 atm)", 0.001_255, &[(2, 1.0)], Detector),
        // PNNL-15870 Polyvinyltoluene (PVT) plastic scintillator (EJ-200 / BC-408)
        Material::from_mass_fractions(
            "PVT Scintillator",
            1.032,
            &[(1, 0.085_000), (6, 0.915_000)],
            Detector,
        ),
    ]
}

fn formula_builtin(
    name: &str,
    formula: &str,
    density_g_cm3: f64,
    category: MaterialCategory,
) -> Material {
    Material::from_formula_with_category(name, formula, density_g_cm3, category)
        .expect("built-in material formula must be valid")
}

fn validate_density(density_g_cm3: f64) -> Result<(), AttenuationError> {
    if !density_g_cm3.is_finite() || density_g_cm3 <= 0.0 {
        return Err(AttenuationError::InvalidDensity(density_g_cm3));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn all_builtin_and_detector_materials_evaluate() {
        for name in [
            "Air",
            "Water",
            "Lead",
            "Iron",
            "Concrete (Ordinary)",
            "NaI(Tl)",
            "CsI(Tl)",
            "LaBr3(Ce)",
            "CeBr3",
            "SrI2(Eu)",
            "BGO",
            "LYSO",
            "CZT",
            "HPGe",
            "Silicon",
            "CLYC",
            "Li-6 Glass (GS20)",
            "He-3 Gas (4 atm)",
            "PVT Scintillator",
        ] {
            let mat = find_builtin_material(name)
                .unwrap_or_else(|| panic!("missing builtin material {name}"));
            let sum: f64 = mat.components.iter().map(|&(_, w)| w).sum();
            assert!((sum - 1.0).abs() < 1e-6, "{name} sum={sum}");
            let mu = mat
                .linear_attenuation_per_cm(661.7, CrossSectionChannel::TotalWithoutCoherent)
                .unwrap();
            assert!(mu > 0.0 && mu.is_finite(), "{name} mu={mu}");
        }
        assert_eq!(find_builtin_material("nai").unwrap().name, "NaI(Tl)");
        assert_eq!(find_builtin_material("cdznte").unwrap().name, "CZT");
        assert!(builtin_materials_by_category(MaterialCategory::Detector).len() >= 15);
    }

    #[test]
    fn formula_parser_matches_water_and_caoh2() {
        let h2o = Material::from_formula("Water", "H2O", 1.0).unwrap();
        let mu = h2o
            .linear_attenuation_per_cm(661.7, CrossSectionChannel::TotalWithoutCoherent)
            .unwrap();
        assert!((mu - 0.0857).abs() / 0.0857 < 0.02, "got {mu}");

        let nested = Material::from_formula("Salt", "Ca(OH)2", 2.21).unwrap();
        let ca_w = nested.components.iter().find(|&&(z, _)| z == 20).unwrap().1;
        let expected_ca = 40.078 / 2.0_f64.mul_add(15.999 + 1.008, 40.078);
        assert!((ca_w - expected_ca).abs() < 1e-3);
    }
}
