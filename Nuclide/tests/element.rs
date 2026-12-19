//! Integration tests for [`nuclide::Element`] natural-abundance tables.

use nuclide::{ChemElement, Element};

#[test]
fn elements_have_valid_nuclide_fractions() {
    nuclide::Nuclide::new("S-34").expect("S-34 valid");

    for e in Element::iter() {
        // No panics in NuclideFraction construction or mullikan_en (Z > 110 returns None)
        e.abundant_nuclides();
        if e.atomic_number() > 110 {
            assert_eq!(e.mullikan_en(), None);
        } else {
            assert!(e.mullikan_en().is_some());
        }
    }
}
