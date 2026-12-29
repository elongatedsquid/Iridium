# Iridium (`nuclide`)

A standalone, batteries-included nuclear physics, radioactive decay, and atomic data library in Rust.

## Overview

`nuclide` (`v0.4.0`, located in [`Nuclide/`](Nuclide)) combines hardcoded ground-state atomic/nuclear tables with feature-gated radiation-physics catalogs and a compact, zlib-compressed embedded evaluation database (`all.nucdb`, format `NUCDB002`) covering **1,749 nuclides** (including **539 metastable isomers**), **215,370 discrete decay emissions**, **34 thermal neutron cross sections**, and **18,798 neutron-induced and spontaneous fission product yields** — with zero mandatory runtime dependencies (only optional `miniz_oxide` and `serde`).

Primary evaluated data sources include **LNHB/DDEP** [10], **IAEA LiveChart / ENSDF / PGAA** [9, 11], **NUBASE2020 / AME2020** [8, 17], **Sears (1992)** thermal neutron cross sections [12], **PNNL-15870** material compositions, **ANSI/ANS-6.1.1 / ICRP-74 / ANSI/ANS-6.4.3** dosimetry & G-P buildup tables, and **ENDF/B-VIII.0 Photo-Atomic, Atomic Relaxation & Spontaneous Fission Yields** [15, 23].

## Cargo Features

| Feature | Default | Description |
| --- | --- | --- |
| `spectroscopy` | **Yes** | Umbrella feature enabling `emissions`, `photoatomic`, `materials`, `xrays`, `reactions`, and `dosimetry`. |
| `emissions` | **Yes** | Embeds `Nuclide/data/all.nucdb` (`NUCDB002`) via `miniz_oxide` and enables `DecayDb::all()`. |
| `photoatomic` | **Yes** | ENDF/B-VIII.0 (`Z = 1..=98`, `1..=20,000 keV`) photon mass-attenuation tables (`photoatomic`). |
| `materials` | **Yes** | Formula parser, Bragg mixture rule, PNNL-15870 shielding media, and detector crystal materials (`materials`). |
| `xrays` | **Yes** | Periodic-table (`Z = 6..=98`) K- and L-shell fluorescence X-rays from ENDF/B-VIII.0 EADL (`xrays`). |
| `reactions` | **Yes** | IAEA PGAA `(n,γ)`, `(n,n')`, `(α,n)`, `(α,p)` reaction gammas and SF neutron multiplicity/Watt spectra (`reactions`). |
| `dosimetry` | **Yes** | ANSI/ANS-6.1.1 AP dose, ICRP-74 `H*(10)`, neutron dose/removal, and ANSI/ANS-6.4.3 G-P buildup factors (`dosimetry`). |
| `serde` | No | Derives `Serialize` / `Deserialize` for public types. |

With `--no-default-features`, the crate has **zero dependencies** and still provides all 3,585 ground-state nuclides, elemental/periodic-table data, `NuclideId`, `Uncertain<f64>`, `DecayRng`, `ActivityUnit`, and `BinnedSpectrum`.

## Available Data & Capabilities

### Atomic & Elemental Properties (`Element`, `Nuclide`, `ChemElement`)
- **Periodic table & multilingual lookups**: symbols, atomic numbers, periods, IUPAC groups, natural abundance fractions (`NuclideFraction`), and element names in English, Spanish, French, German, Polish, and Russian (`Lang`).
- **Electronegativity**: Oganov–Tantardini thermochemical [1], Allen [2], Pauling [3], and Mulliken scales.
- **Atomic structure**: electron affinities in kJ/mol [24], first-ionization (outermost subshell binding) energies for $Z = 1\text{–}100$ from LLNL EADL [23], Pyykkö single/double/triple covalent radii [5, 6, 7], Rahm–Hoffmann–Ashcroft atomic/ionic radii [18], and Batsanov crystalline/isolated van der Waals radii [4].

### Nuclear & Decay Evaluation Database (`DecayDb`, `NuclideId`, `Uncertain<f64>`)
- **Isomer-aware identifiers (`NuclideId`)**: parses `"Cs-137"`, `"Cs137"`, `"137Cs"`, `"Ba-137m"`, `"Am-242m2"`, and `ZZZAAAM` codes.
- **Evaluated nuclear metadata** (with `1σ` uncertainties via `Uncertain<f64>`): half-lives, atomic masses, specific activities (Bq/g), isomer excitation energies ($E_x$), empirical mass excess ($\Delta$), empirical binding energies ($B$ and $B/A$), spin-parity ($J^\pi$), natural abundances, separation energies ($S_n, S_p$), and decay $Q$-values ($Q_{\beta^-}, Q_\alpha, Q_{\text{EC}}$).
- **Discrete decay emissions & fast energy search**: $\gamma$, X-ray, $\alpha$, $\beta^-$, $\beta^+$, 511 keV annihilation, conversion electrons, and Auger electrons with $O(\log M)$ energy-window search (`emissions_in_range`, `emissions_in_window`).
- **Typed decay branches & chain traversal**: structured `DecayModeKind` plus `decay_chain` and `decay_chain_with_isomers`.
- **Reaction data**: 2200 m/s thermal neutron absorption & bound scattering cross sections in barns (NIST NCNR / Sears 1992 [12]) and IAEA cumulative & independent fission product yields (`Thermal`, `Fast`, `HighEnergy` 14 MeV) for `Th-232`, `U-233`, `U-235`, `U-238`, `Np-237`, `Pu-239`, `Pu-241`, and `Am-241`.
- **Theoretical mass model**: Duflo–Zuker 10-parameter (DZ-10) mass and binding-energy prediction (`Nuclide::create`) [19].

### Deterministic Decay Kinetics & Monte Carlo (`kinetics`, `DecayRng`)
- **Bateman equation solver (`DecayDb::evolve`)**: solves coupled branching decay DAGs using Van Loan (1978) scaling-and-squaring [13, 14] on the topologically sorted Metzler generator matrix, returning both instantaneous atom counts $N_i(t)$ / activities $A_i(t)$ and cumulative decays $\int_0^t A_i(\tau)\,d\tau$ without cancellation on equal half-lives or stiff chains.
- **Unit conversions (`ActivityUnit`)**: exact BIPM/ICRU/CODATA conversions between `Bq`, `kBq`, `MBq`, `GBq`, `TBq`, `Ci`, `mCi`, `µCi`, `nCi`, `pCi`, `dpm`, atom counts, and sample mass (g).
- **Seedable Monte Carlo decay (`DecayRng`)**: deterministic SplitMix64 PRNG [20] for reproducible single-atom decay chains (`decay_with_rng`, `decay_time_with_rng`).

### Radiation Physics & Spectroscopy (`spectrum`)
- **Mean emitted energies & decay heat**: per-radiation-type mean energy per disintegration (`mean_energies_kev`) and decay heat in W/Bq (`decay_heat_w_per_bq`).
- **Air kerma rate constant ($\Gamma_\delta$)**: computed per ICRU Report 85a [21] from ENDF/B-VIII.0 photo-atomic (LLNL EPDL97) dry-air $(\mu_{\text{en}}/\rho)_{\text{air}}$ [15, 16] in $\mu\text{Gy}\cdot\text{m}^2/(\text{h}\cdot\text{MBq})$.
- **Detector spectrum synthesis (`BinnedSpectrum`)**: aggregates inventory emission lines (`inventory_emissions`) and applies area-conserving Gaussian FWHM broadening.

## Usage

### Basic Nuclide Lookup & Deterministic Monte Carlo Decay
```rust
use nuclide::decay::TotalDecay;
use nuclide::{ChemElement, DecayRng, Isotope, Nuclide};

let mut u238 = Nuclide::new("U-238").unwrap();
assert_eq!(Nuclide::new("238U"), Some(u238));

// Empirical AME2020 binding energy per nucleon (MeV)
let fe56 = Nuclide::new("Fe-56").unwrap();
assert!((fe56.binding_energy_per_nucleon() - 8.7903).abs() < 1e-3);

// Deterministic stochastic decay chain with a seeded PRNG
let mut rng = DecayRng::from_seed(42);
let (decay_energy_mev, particles) = u238.decay_with_rng::<TotalDecay>(5e20, &mut rng);
assert_eq!(u238.to_string(), "Pb-206");
```

### Evaluated Database, Fission Yields & Thermal Cross Sections
```rust
use nuclide::{
    DecayDb, EmissionFilter, EmissionKind, FissionYieldKind, NeutronSpectrum, NuclideId,
};

let db = DecayDb::all();

// Isomer-aware lookup with evaluated metadata & uncertainties
let ba137m = db.get_by_name("Ba-137m").unwrap();
assert_eq!(ba137m.spin_parity(), "11/2-");
assert!((ba137m.excitation_kev().value - 661.66).abs() < 0.5);

// Energy-window gamma search (661.66 ± 0.5 keV, intensity >= 50%)
let hits = db.emissions_in_window(
    661.66,
    0.5,
    EmissionFilter {
        min_intensity_pct: Some(50.0),
        kinds: Some(&[EmissionKind::Gamma]),
    },
);

// Thermal neutron absorption cross section (barns) & U-235 thermal fission yield
let cd113_xs = db.get_by_name("Cd-113").unwrap().thermal_absorption_barns().unwrap();
let u235 = NuclideId::parse("U-235").unwrap();
let cs137 = NuclideId::parse("Cs-137").unwrap();
let fy = db
    .fission_yield(u235, cs137, FissionYieldKind::Cumulative, NeutronSpectrum::Thermal)
    .unwrap();
```

### Bateman Decay Kinetics & Spectrum Synthesis
```rust
use nuclide::{BinnedSpectrum, DecayDb, EmissionFilter, EmissionKind, EvolveOptions, Inventory, NuclideId};

let db = DecayDb::all();
let ba140 = NuclideId::parse("Ba-140").unwrap();
let la140 = NuclideId::parse("La-140").unwrap();

// Evolve 1e15 atoms of Ba-140 forward by 5 days
let initial = Inventory::new().with_atoms(ba140, 1e15);
let evolved = db.evolve(&initial, 5.0 * 86_400.0, EvolveOptions::default());
let la140_bq = evolved.inventory.activity_bq(db, la140);

// Aggregate gamma lines from the evolved inventory and synthesize a detector spectrum
let lines = db.inventory_emissions(
    &evolved.inventory,
    EmissionFilter {
        min_intensity_pct: Some(1.0),
        kinds: Some(&[EmissionKind::Gamma]),
    },
);
let spectrum = BinnedSpectrum::from_emissions(&lines, 0.0, 2_000.0, 2000, |e| 0.05 * e.sqrt());
```

## Rebuilding the Embedded Database

The embedded database `Nuclide/data/all.nucdb` is built by [`scripts/build_nucdb.py`](scripts/build_nucdb.py) (Python 3 stdlib only):

```bash
python3 scripts/build_nucdb.py
```

## References

1. Tantardini, C., & Oganov, A. R. (2021). "Thermochemical electronegativities of the elements." *Nature Communications* 12, 2087. doi:10.1038/s41467-021-22429-0
2. Allen, L. C. (1989). "Electronegativity is the average one-electron energy of the valence-shell electrons in ground-state free atoms." *J. Am. Chem. Soc.* 111(25), 9003–9014. doi:10.1021/ja00207a003
3. Murphy, L. R., Meek, T. L., Allred, A. L., & Allen, L. C. (2000). "Evaluation and test of Pauling's electronegativity scale." *J. Phys. Chem. A* 104(24), 5867–5871. doi:10.1021/jp000288e
4. Batsanov, S. S. (2001). "Van der Waals radii of elements." *Inorganic Materials* 37, 871–885. doi:10.1023/A:1011625728803
5. Pyykkö, P., & Atsumi, M. (2009). "Molecular single-bond covalent radii for elements 1–118." *Chem. Eur. J.* 15(1), 186–197. doi:10.1002/chem.200800987
6. Pyykkö, P., & Atsumi, M. (2009). "Molecular double-bond covalent radii for elements Li–E112." *Chem. Eur. J.* 15(46), 12770–12779. doi:10.1002/chem.200901472
7. Pyykkö, P., Riedel, S., & Patzschke, M. (2005). "Triple-bond covalent radii." *Chem. Eur. J.* 11(12), 3511–3520. doi:10.1002/chem.200401299
8. Kondev, F. G., Wang, M., Huang, W. J., Naimi, S., & Audi, G. (2021). "The NUBASE2020 evaluation of nuclear physics properties." *Chin. Phys. C* 45, 030001.
9. Brookhaven National Laboratory, NNDC ENSDF. https://www.nndc.bnl.gov/ensdf/
10. Laboratoire National Henri Becquerel (LNHB) / Decay Data Evaluation Project (DDEP). http://www.lnhb.fr/nuclear-data/nuclear-data-table/
11. IAEA Nuclear Data Section, LiveChart of Nuclides REST API. https://nds.iaea.org/relnsd/v1/data
12. Sears, V. F. (1992). "Neutron scattering lengths and cross sections." *Neutron News* 3(3), 26–37 (NIST Center for Neutron Research).
13. Bateman, H. (1910). "The solution of a system of differential equations occurring in the theory of radioactive transformations." *Proc. Cambridge Philos. Soc.* 15, 423–427.
14. Van Loan, C. (1978). "Computing integrals involving the matrix exponential." *IEEE Trans. Autom. Control* 23(3), 395–404.
15. Cullen, D. E., Hubbell, J. H., & Kissel, L. (1997). *EPDL97: The Evaluated Photon Data Library, '97 Version*, UCRL-50400, Vol. 6, Rev. 5, Lawrence Livermore National Laboratory (ENDF/B-VIII.0 Photo-Atomic Sublibrary, IAEA-NDS-225, 2018).
16. Smith, D. S., & Stabin, M. G. (2012). "Exposure rate constants and lead shielding values for over 1,100 radionuclides." *Health Physics* 102(3), 271–291.
17. Wang, M., Huang, W. J., Kondev, F. G., Audi, G., & Naimi, S. (2021). "The AME 2020 atomic mass evaluation." *Chin. Phys. C* 45, 030003; CODATA 2018/2022 fundamental physical constants.
18. Rahm, M., Hoffmann, R., & Ashcroft, N. W. (2016). "Atomic and Ionic Radii of Elements 1–96." *Chem. Eur. J.* 22(41), 14625–14632. doi:10.1002/chem.201602949
19. Duflo, J., & Zuker, A. P. (1995). "Microscopic mass formulae." *Phys. Rev. C* 52, R23–R27 (10-parameter DZ-10 Fortran implementation distributed via IAEA AMDC / RIPL).
20. Steele, G. L., Lea, D., & Flood, C. H. (2014). "Fast splittable pseudorandom number generators." *Proc. ACM SIGPLAN OOPSLA 2014*, 453–472.
21. ICRU Report 85a (2011). *Fundamental Quantities and Units for Ionizing Radiation (Revised)*. *Journal of the ICRU* 11(1).
22. Planck Collaboration (2020). "Planck 2018 results. VI. Cosmological parameters." *Astron. Astrophys.* 641, A6 (cosmological neutrino mass upper bound).
23. Perkins, S. T., Cullen, D. E., et al. (1991). *Tables and Graphs of Atomic Subshell and Relaxation Data Derived from the LLNL Evaluated Atomic Data Library (EADL), Z = 1–100*, UCRL-50400, Vol. 30, Lawrence Livermore National Laboratory (ENDF/B-VIII.0 Atomic Relaxation Sublibrary, IAEA-NDS-224, 2018).
24. Andersen, T., Haugen, H. K., & Hotop, H. (1999). "Binding energies in atomic negative ions: III." *J. Phys. Chem. Ref. Data* 28(6), 1511–1533; Hotop, H., & Lineberger, W. C. (1985). *J. Phys. Chem. Ref. Data* 14(3), 731–750 (supplemented with relativistic theoretical estimates for actinides and superheavy elements).

## License & Data Attribution

- **Source Code**: Licensed under the **MIT License** (see [LICENSE](LICENSE)). Originally forked from [JASory/Iridium](https://github.com/JASory/Iridium) (`Copyright (c) 2023 JASory`) with subsequent extensions (`DecayDb`, `all.nucdb`, `kinetics`, `spectrum`, `DecayRng`).
- **Rust Dependencies**: Optional `miniz_oxide` (`MIT OR Zlib OR Apache-2.0`, transitive `adler2` under `0BSD OR MIT OR Apache-2.0`) and optional `serde` (`MIT OR Apache-2.0`). Zero dependencies with `--no-default-features`.
- **Embedded Scientific Data (`Nuclide/data/all.nucdb` & static tables)**: The MIT license applies to the Rust source code and build tooling. The compiled nuclear and atomic datasets are aggregated from freely redistributable scientific evaluations — **ENDF/B-VIII.0 Photo-Atomic & Atomic Relaxation** (LLNL EPDL97 / EADL, US DOE / IAEA NDS), **NNDC ENSDF**, **IAEA Nuclear Data Section** (LiveChart / AMDC), **CEA / LNE-LNHB / DDEP** (CC BY 4.0 / open metrological evaluations), **Sears (1992)** thermal neutron cross sections, and **AME2020 / NUBASE2020** — which carry their own scientific attribution expectations (per-nuclide DDEP/ENSDF/NUBASE citations are preserved inside `all.nucdb`). No NIST Standard Reference Data (SRD) or ICRP Publication 107 datasets are bundled.
