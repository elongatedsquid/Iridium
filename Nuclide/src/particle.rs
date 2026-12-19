//! Subatomic and nuclear decay product particle representations.

use crate::nstruct::Nuclide;

/// Conversion factor from MeV/c² to kg (CODATA 2018/2022).
const MEV_TO_KG: f64 = 1.782_661_921_627_897_5e-30;

/// Lepton carrying kinetic energy in MeV.
#[derive(Debug, Copy, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub enum Lepton {
    /// Electron (`e⁻` / `β⁻`) with kinetic energy in MeV.
    Electron(f64),
    /// Muon (`μ⁻`) with kinetic energy in MeV.
    Muon(f64),
    /// Tau lepton (`τ⁻`) with kinetic energy in MeV.
    Tau(f64),
    /// Electron neutrino (`ν_e`) with kinetic energy in MeV.
    ElectronNeutrino(f64),
    /// Muon neutrino (`ν_μ`) with kinetic energy in MeV.
    MuNeutrino(f64),
    /// Tau neutrino (`ν_τ`) with kinetic energy in MeV.
    TauNeutrino(f64),
}

/// Anti-lepton carrying kinetic energy in MeV.
#[derive(Debug, Copy, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub enum AntiLepton {
    /// Positron (`e⁺` / `β⁺`) with kinetic energy in MeV.
    Electron(f64),
    /// Antimuon (`μ⁺`) with kinetic energy in MeV.
    Muon(f64),
    /// Antitau (`τ⁺`) with kinetic energy in MeV.
    Tau(f64),
    /// Electron antineutrino (`ν̄_e`) with kinetic energy in MeV.
    ElectronNeutrino(f64),
    /// Muon antineutrino (`ν̄_μ`) with kinetic energy in MeV.
    MuNeutrino(f64),
    /// Tau antineutrino (`ν̄_τ`) with kinetic energy in MeV.
    TauNeutrino(f64),
}

/// Nucleon carrying kinetic energy in MeV.
#[derive(Debug, Copy, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub enum Baryon {
    /// Proton (`p`) with kinetic energy in MeV.
    Proton(f64),
    /// Neutron (`n`) with kinetic energy in MeV.
    Neutron(f64),
}

/// Anti-nucleon carrying kinetic energy in MeV.
#[derive(Debug, Copy, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub enum AntiBaryon {
    /// Antiproton (`p̄`) with kinetic energy in MeV.
    Proton(f64),
    /// Antineutron (`n̄`) with kinetic energy in MeV.
    Neutron(f64),
}

impl Lepton {
    /// Rest mass in MeV/c².
    pub const fn rest_mass(&self) -> f64 {
        match self {
            Lepton::Electron(_) => 0.510_998_950,
            Lepton::Muon(_) => 105.658_375_5,
            Lepton::Tau(_) => 1776.86,
            Lepton::ElectronNeutrino(_) | Lepton::MuNeutrino(_) | Lepton::TauNeutrino(_) => 0.0,
        }
    }

    /// Rest mass in kg.
    pub fn rest_mass_kg(&self) -> f64 {
        self.rest_mass() * MEV_TO_KG
    }

    /// Kinetic energy in MeV.
    pub const fn kinetic(&self) -> f64 {
        match self {
            Lepton::Electron(x)
            | Lepton::Muon(x)
            | Lepton::Tau(x)
            | Lepton::ElectronNeutrino(x)
            | Lepton::MuNeutrino(x)
            | Lepton::TauNeutrino(x) => *x,
        }
    }

    /// Electric charge in units of elementary charge `e`.
    pub const fn charge(&self) -> f64 {
        match self {
            Lepton::Electron(_) | Lepton::Muon(_) | Lepton::Tau(_) => -1.0,
            Lepton::ElectronNeutrino(_) | Lepton::MuNeutrino(_) | Lepton::TauNeutrino(_) => 0.0,
        }
    }

    /// Relativistic momentum magnitude `p` in MeV/c: `sqrt(E_k^2 + 2 E_k m)`.
    pub fn momentum(&self) -> f64 {
        let ek = self.kinetic().max(0.0);
        let m = self.rest_mass();
        (ek * ek + 2.0 * ek * m).sqrt()
    }
}

impl AntiLepton {
    /// Rest mass in MeV/c².
    pub const fn rest_mass(&self) -> f64 {
        match self {
            AntiLepton::Electron(_) => 0.510_998_950,
            AntiLepton::Muon(_) => 105.658_375_5,
            AntiLepton::Tau(_) => 1776.86,
            AntiLepton::ElectronNeutrino(_)
            | AntiLepton::MuNeutrino(_)
            | AntiLepton::TauNeutrino(_) => 0.0,
        }
    }

    /// Rest mass in kg.
    pub fn rest_mass_kg(&self) -> f64 {
        self.rest_mass() * MEV_TO_KG
    }

    /// Kinetic energy in MeV.
    pub const fn kinetic(&self) -> f64 {
        match self {
            AntiLepton::Electron(x)
            | AntiLepton::Muon(x)
            | AntiLepton::Tau(x)
            | AntiLepton::ElectronNeutrino(x)
            | AntiLepton::MuNeutrino(x)
            | AntiLepton::TauNeutrino(x) => *x,
        }
    }

    /// Electric charge in units of elementary charge `e`.
    pub const fn charge(&self) -> f64 {
        match self {
            AntiLepton::Electron(_) | AntiLepton::Muon(_) | AntiLepton::Tau(_) => 1.0,
            AntiLepton::ElectronNeutrino(_)
            | AntiLepton::MuNeutrino(_)
            | AntiLepton::TauNeutrino(_) => 0.0,
        }
    }

    /// Relativistic momentum magnitude `p` in MeV/c: `sqrt(E_k^2 + 2 E_k m)`.
    pub fn momentum(&self) -> f64 {
        let ek = self.kinetic().max(0.0);
        let m = self.rest_mass();
        (ek * ek + 2.0 * ek * m).sqrt()
    }
}

impl Baryon {
    /// Rest mass in MeV/c².
    pub const fn rest_mass(&self) -> f64 {
        match self {
            Baryon::Proton(_) => 938.272_088_16,
            Baryon::Neutron(_) => 939.565_420_52,
        }
    }

    /// Rest mass in kg.
    pub fn rest_mass_kg(&self) -> f64 {
        self.rest_mass() * MEV_TO_KG
    }

    /// Kinetic energy in MeV.
    pub const fn kinetic(&self) -> f64 {
        match self {
            Baryon::Proton(x) | Baryon::Neutron(x) => *x,
        }
    }

    /// Electric charge in units of elementary charge `e`.
    pub const fn charge(&self) -> f64 {
        match self {
            Baryon::Proton(_) => 1.0,
            Baryon::Neutron(_) => 0.0,
        }
    }

    /// Relativistic momentum magnitude `p` in MeV/c: `sqrt(E_k^2 + 2 E_k m)`.
    pub fn momentum(&self) -> f64 {
        let ek = self.kinetic().max(0.0);
        let m = self.rest_mass();
        (ek * ek + 2.0 * ek * m).sqrt()
    }
}

impl AntiBaryon {
    /// Rest mass in MeV/c².
    pub const fn rest_mass(&self) -> f64 {
        match self {
            AntiBaryon::Proton(_) => 938.272_088_16,
            AntiBaryon::Neutron(_) => 939.565_420_52,
        }
    }

    /// Rest mass in kg.
    pub fn rest_mass_kg(&self) -> f64 {
        self.rest_mass() * MEV_TO_KG
    }

    /// Kinetic energy in MeV.
    pub const fn kinetic(&self) -> f64 {
        match self {
            AntiBaryon::Proton(x) | AntiBaryon::Neutron(x) => *x,
        }
    }

    /// Electric charge in units of elementary charge `e`.
    pub const fn charge(&self) -> f64 {
        match self {
            AntiBaryon::Proton(_) => -1.0,
            AntiBaryon::Neutron(_) => 0.0,
        }
    }

    /// Relativistic momentum magnitude `p` in MeV/c: `sqrt(E_k^2 + 2 E_k m)`.
    pub fn momentum(&self) -> f64 {
        let ek = self.kinetic().max(0.0);
        let m = self.rest_mass();
        (ek * ek + 2.0 * ek * m).sqrt()
    }
}

/// Generalized representation of potential decay particles.
#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub enum Particle {
    /// Photon energy in MeV.
    Photon(f64),
    /// Leptons including electrons, neutrinos, and muons/taus.
    Lepton(Lepton),
    /// Anti-leptons including positrons and anti-neutrinos.
    AntiLepton(AntiLepton),
    /// Proton or neutron.
    Baryon(Baryon),
    /// Anti-proton or anti-neutron.
    AntiBaryon(AntiBaryon),
    /// Alpha particle kinetic energy in MeV.
    Alpha(f64),
    /// Deuterium nucleus kinetic energy in MeV.
    Deuteron(f64),
    /// Tritium nucleus kinetic energy in MeV.
    Triton(f64),
    /// Daughter/cluster nucleus and kinetic energy in MeV.
    Element(Nuclide, f64),
}

impl Particle {
    /// Returns a human-readable string describing the particle's energy and type (e.g. `"0.662 MeV γ"`).
    pub fn identity(&self) -> String {
        match self {
            Particle::Photon(x) => format!("{x} MeV γ"),
            Particle::Lepton(x) => match x {
                Lepton::Electron(y) => format!("{y} MeV β-"),
                Lepton::Muon(y) => format!("{y} MeV μ"),
                Lepton::Tau(y) => format!("{y} MeV τ"),
                Lepton::ElectronNeutrino(y) => format!("{y} MeV νe"),
                Lepton::MuNeutrino(y) => format!("{y} MeV νμ"),
                Lepton::TauNeutrino(y) => format!("{y} MeV ντ"),
            },
            Particle::AntiLepton(x) => match x {
                AntiLepton::Electron(y) => format!("{y} MeV β+"),
                AntiLepton::Muon(y) => format!("{y} MeV -μ"),
                AntiLepton::Tau(y) => format!("{y} MeV -τ"),
                AntiLepton::ElectronNeutrino(y) => format!("{y} MeV -νe"),
                AntiLepton::MuNeutrino(y) => format!("{y} MeV -νμ"),
                AntiLepton::TauNeutrino(y) => format!("{y} MeV -ντ"),
            },
            Particle::Baryon(x) => match x {
                Baryon::Proton(y) => format!("{y} MeV p"),
                Baryon::Neutron(y) => format!("{y} MeV n"),
            },
            Particle::AntiBaryon(x) => match x {
                AntiBaryon::Proton(y) => format!("{y} MeV -p"),
                AntiBaryon::Neutron(y) => format!("{y} MeV -n"),
            },
            Particle::Alpha(x) => format!("{x} MeV α"),
            Particle::Deuteron(x) => format!("{x} MeV d"),
            Particle::Triton(x) => format!("{x} MeV t"),
            Particle::Element(x, z) => format!("{z}{x}"),
        }
    }

    /// Returns the particle's kinetic energy in MeV (or photon energy for [`Particle::Photon`]).
    pub fn energy(&self) -> f64 {
        match self {
            Particle::Photon(x)
            | Particle::Alpha(x)
            | Particle::Deuteron(x)
            | Particle::Triton(x)
            | Particle::Element(_, x) => *x,
            Particle::Lepton(x) => x.kinetic(),
            Particle::AntiLepton(x) => x.kinetic(),
            Particle::Baryon(x) => x.kinetic(),
            Particle::AntiBaryon(x) => x.kinetic(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn antiparticle_charges_are_correct() {
        assert_eq!(Baryon::Proton(1.0).charge(), 1.0);
        assert_eq!(AntiBaryon::Proton(1.0).charge(), -1.0);
        assert_eq!(Baryon::Neutron(1.0).charge(), 0.0);
        assert_eq!(AntiBaryon::Neutron(1.0).charge(), 0.0);
        assert_eq!(Lepton::Electron(1.0).charge(), -1.0);
        assert_eq!(AntiLepton::Electron(1.0).charge(), 1.0);
    }

    #[test]
    fn relativistic_momentum_matches_exact_formula() {
        // 1 MeV electron: p = sqrt(1^2 + 2 * 1 * 0.51099895) ≈ 1.42197 MeV/c
        let e = Lepton::Electron(1.0);
        let p = e.momentum();
        assert!((p - 1.421_969_725_4).abs() < 1e-6);

        // Massless neutrino: p == E_k
        let nu = Lepton::ElectronNeutrino(2.5);
        assert!((nu.momentum() - 2.5).abs() < 1e-12);
    }
}
