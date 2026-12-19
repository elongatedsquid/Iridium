//! Integration tests for [`nuclide::Nuclide`] parsing, decay, and elemental properties.

use nuclide::decay::{AlphaEmission, ElectronEmission, TotalDecay};
use nuclide::{ChemElement, DecayRng, Isotope, Nuclide};

/*
 Tests to perform 3
   Assignment
   Identity
   Deterministic decay
   Forced decay, each type


   Side tests to perform exhaustively
   decaymode
   from nucleons  Correct
   isotope
   isobar
   isotone
   identity

*/

const ISOTOPE_COUNT: [u8; 118] = [
    7, 9, 11, 12, 16, 16, 16, 18, 19, 20, 23, 23, 23, 24, 24, 24, 25, 26, 29, 29, 29, 29, 29, 30,
    31, 32, 32, 35, 33, 33, 33, 33, 33, 33, 37, 36, 36, 36, 37, 38, 39, 39, 40, 41, 41, 42, 42, 42,
    42, 42, 41, 42, 42, 43, 42, 42, 42, 41, 41, 40, 40, 41, 41, 40, 40, 39, 39, 39, 39, 38, 39, 38,
    40, 41, 41, 43, 43, 44, 43, 47, 43, 43, 41, 42, 39, 39, 37, 35, 33, 32, 31, 29, 34, 32, 30, 22,
    22, 20, 20, 20, 19, 17, 16, 16, 16, 16, 19, 18, 18, 18, 15, 13, 13, 8, 6, 6, 4, 3,
];

#[test]
fn decay_test() {
    let uranium = Nuclide::new("U-235").unwrap();
    let thorium = uranium
        .daughter::<AlphaEmission<1>>()
        .expect("Alpha decay of U-235 valid");
    let expected = Nuclide::new("Th-231").unwrap();
    assert_eq!(thorium, expected, "{thorium} != {expected}");

    let pa = thorium
        .daughter::<ElectronEmission<1>>()
        .expect("Electron emission of Th-231 valid");
    let expected = Nuclide::new("Pa-231").unwrap();
    assert_eq!(pa, expected, "{pa} != {expected}");
}

#[test] // Verifies that proton-neutron and from_nucleons are correct inverses
fn initialization_test() {
    for i in 0..3585 {
        let nuclide = Nuclide::assign(i).expect("valid index");
        let (z, n) = nuclide.proton_neutron();
        let testnuclide = Nuclide::from_nucleons(z, n).unwrap();
        assert_eq!(nuclide.nuclide_index(), testnuclide.nuclide_index());
        // Verifies that new and identity are inverses
        assert_eq!(
            nuclide.nuclide_index(),
            Nuclide::new(&nuclide.to_string()).unwrap().nuclide_index()
        )
    }

    let mut count = 0u32; //Bruteforce check of from_nucleons. Ensures that only unique values are counted
    for z in 0..300 {
        // generously exceeds the limit of 118 protons
        for n in 0..300 {
            // Exceeds the limit of 178 neutrons as well
            if let Some(nuclide) = Nuclide::from_nucleons(z, n) {
                count += 1;
                assert_eq!(nuclide.proton_neutron(), (z, n));
            }
        }
    }

    assert_eq!(3585, count); // Total of 3585 nuclides means that this is correct
}

#[test] // verifies that isotope lists are accurate
fn isotope_test() {
    for i in 1..119 {
        let p = Nuclide::from_nucleons(i, (i as f64 * 1.5).round() as usize).unwrap();
        let isocount = p.isotope_list().len();
        assert_eq!(isocount as u8, ISOTOPE_COUNT[i - 1])
    }
}

#[test]
fn mirror() {
    // Construct all mirrorable nuclides and show that the function correctly swaps the nucleons.
    // This does not test that the mirror function selects all mirrorable nuclides however

    let nuclides = Nuclide::list();
    let mut mirrors = vec![];
    let mut mirrorable = vec![];
    for atom in nuclides {
        if let Some(mir) = atom.mirror() {
            mirrors.push(mir);
            mirrorable.push(atom);
        }
    }

    for (og, mir) in mirrorable.iter().zip(mirrors.iter()) {
        assert_eq!(*og, mir.mirror().unwrap());
        assert_eq!(
            og.proton_neutron(),
            (mir.proton_neutron().1, mir.proton_neutron().0)
        )
    }

    assert_eq!(mirrors.len(), 514); // Currently believed by the author to be 514 mirror nuclide pairs
}

/*
   Checks that all potential daughter nuclides are documented and exist within the nuclide dataset

   This will panic if there are decays that include undocumented nuclides. This will also detect any decay looping
   errors where an isotope has a mode set to decay back into it's mother resulting in an infinite loop
*/

#[test]
fn no_ghost_nuclide() {
    let nuclides = Nuclide::list();

    for atom in nuclides.iter() {
        if atom.half_life::<TotalDecay>() == f64::INFINITY {
            // Skips nuclide if it is stable
            continue;
        }

        let mut radio_isotope = *atom;
        radio_isotope.decay::<TotalDecay>(f64::MAX); // sufficient to decay any nuclide to a stable state
    }
}

#[test]
fn unified_parsing_checked_assign_and_empirical_energies() {
    let u235 = Nuclide::new("U-235").unwrap();
    assert_eq!(Nuclide::new("235U"), Some(u235));
    assert_eq!(Nuclide::new("U235"), Some(u235));
    assert_eq!(Nuclide::new("u-235"), Some(u235));
    assert_eq!(Nuclide::new("Ba-137m"), None);

    assert!(Nuclide::assign(3585).is_none());
    let mut n = u235;
    assert!(!n.change(3585));
    assert_eq!(n, u235);

    // Z > 110 mullikan_en must not panic
    let og = Nuclide::new("Og-294").unwrap();
    assert_eq!(og.mullikan_en(), None);

    // AME2020 empirical binding energies:
    // He-4: B = 28.29566 MeV (7.0739 MeV/nucleon)
    let he4 = Nuclide::new("He-4").unwrap();
    assert!((he4.empirical_binding_energy() - 28.29566).abs() < 1e-3);
    assert!((he4.binding_energy_per_nucleon() - 7.0739).abs() < 1e-3);

    // Fe-56: B = 492.2595 MeV (8.79035 MeV/nucleon), mass excess ≈ -60607 keV
    let fe56 = Nuclide::new("Fe-56").unwrap();
    assert!((fe56.empirical_binding_energy() - 492.26).abs() < 0.05);
    assert!((fe56.binding_energy_per_nucleon() - 8.7903).abs() < 1e-3);
    assert!((fe56.mass_excess_kev() - (-60607.0)).abs() < 10.0);
}

#[test]
fn deterministic_decay_with_seedable_rng() {
    let mut a = Nuclide::new("U-238").unwrap();
    let mut b = Nuclide::new("U-238").unwrap();
    let mut rng_a = DecayRng::from_seed(42);
    let mut rng_b = DecayRng::from_seed(42);

    let (e_a, p_a) = a.decay_with_rng::<TotalDecay>(5e20, &mut rng_a);
    let (e_b, p_b) = b.decay_with_rng::<TotalDecay>(5e20, &mut rng_b);

    assert_eq!(a, b);
    assert_eq!(a.to_string(), "Pb-206");
    assert_eq!(e_a, e_b);
    assert_eq!(p_a, p_b);

    let mut r1 = DecayRng::from_seed(12345);
    let mut r2 = DecayRng::from_seed(12345);
    let u235 = Nuclide::new("U-235").unwrap();
    for _ in 0..32 {
        assert_eq!(
            u235.decay_time_with_rng::<TotalDecay>(1e16, &mut r1),
            u235.decay_time_with_rng::<TotalDecay>(1e16, &mut r2),
        );
    }
}
