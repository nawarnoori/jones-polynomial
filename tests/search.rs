//! Checks of the search against plain runs through all words.

mod common;

use jones_polynomial::search::{Class, Coefficients, Counts, Search};
use jones_polynomial::{components_of_closure, Error, Jones, TemperleyLieb};
use std::collections::BTreeSet;

/// The smaller of a polynomial and its mirror image.
fn up_to_mirror(jones: Jones) -> Jones {
    let mirror = jones.mirror();
    jones.min(mirror)
}

/// All words with a number of letters.
fn all_words(strands: usize, length: usize) -> impl Iterator<Item = Vec<i32>> {
    let letters = 2 * (strands - 1);
    (0..letters.pow(length as u32)).map(move |mut code| {
        (0..length)
            .map(|_| {
                let letter = code % letters;
                code /= letters;
                (letter as i32 / 2 + 1) * if letter.is_multiple_of(2) { 1 } else { -1 }
            })
            .collect()
    })
}

/// Search all parts and collect the polynomials up to mirror image.
fn run_all(
    search: &Search,
    parts: usize,
    kind: Coefficients,
    algebra: &TemperleyLieb,
) -> (BTreeSet<Jones>, Counts) {
    let mut found = BTreeSet::new();
    let mut total = Counts::default();
    for part in 0..parts {
        let counts = search
            .run(kind, part, |leaf| {
                let jones = match kind {
                    Coefficients::Integers => algebra.jones(&leaf.word()),
                    Coefficients::Modulo(m) => algebra.jones_mod(&leaf.word(), m),
                }
                .unwrap();
                assert_eq!(leaf.jones(), jones);
                assert_eq!(leaf.span(), jones.span());
                let terms = jones.coefficients().iter().filter(|&&c| c != 0).count();
                assert_eq!(leaf.terms(), terms);
                found.insert(up_to_mirror(jones));
            })
            .unwrap();
        total.words += counts.words;
        total.visited += counts.visited;
    }
    (found, total)
}

/// The search must meet every polynomial that a plain run through all words meets, apart from those
/// of words that can be shortened, which have to come from the words with two letters fewer.
#[test]
fn search_misses_nothing() {
    for (strands, length) in [(2, 5), (3, 6), (3, 7), (4, 5), (4, 6), (5, 5)] {
        let algebra = TemperleyLieb::new(strands).unwrap();
        for knots_only in [false, true] {
            let wanted =
                |word: &Vec<i32>| !knots_only || components_of_closure(strands, word).unwrap() == 1;
            let value = |word: Vec<i32>| up_to_mirror(algebra.jones(&word).unwrap());
            let shorter: BTreeSet<Jones> = all_words(strands, length - 2)
                .filter(wanted)
                .map(value)
                .collect();
            let plain: BTreeSet<Jones> = all_words(strands, length)
                .filter(|word| (0..length).all(|i| word[i] != -word[(i + 1) % length]))
                .filter(wanted)
                .map(value)
                .collect();
            let mut counts = Vec::new();
            for parts in [1, 7] {
                let mut search = Search::new(strands, length).unwrap().parts(parts).unwrap();
                if !knots_only {
                    search = search.all_links();
                }
                let (found, total) = run_all(&search, parts, Coefficients::Integers, &algebra);
                for missing in plain.difference(&found) {
                    assert!(shorter.contains(missing), "{strands} {length} {missing}");
                }
                assert!(found.is_subset(&plain));
                counts.push(total);
                for m in [3, 1000] {
                    let reduced = |v: &Jones| up_to_mirror(v.reduce(m).unwrap());
                    let expected: BTreeSet<Jones> = found.iter().map(reduced).collect();
                    let kind = Coefficients::Modulo(m);
                    let (found, total) = run_all(&search, parts, kind, &algebra);
                    assert_eq!(found, expected);
                    counts.push(total);
                }
            }
            // The number of parts and the kind of coefficients do not change what is visited.
            assert!(counts.iter().all(|c| *c == counts[0]));
        }
    }
}

/// Words with the largest length for which integer coefficients are possible on few strands.
#[test]
fn long_words_are_computed_correctly() {
    for (strands, length) in [(2, 63), (2, 64)] {
        let algebra = TemperleyLieb::new(strands).unwrap();
        let search = Search::new(strands, length).unwrap().all_links();
        let (found, counts) = run_all(&search, 1, Coefficients::Integers, &algebra);
        assert_eq!((found.len(), counts.visited), (1, 1));
    }
}

/// The number of visited words of the class `Trivial`, compared with a plain run through all words.
#[test]
fn class_of_words_that_act_trivially() {
    // The action on colourings: at a crossing of the colours x and y the new colour is 2x + 2y.
    let acts_trivially = |strands: usize, word: &[i32]| {
        (0..3usize.pow(strands as u32)).all(|code| {
            let start: Vec<usize> = (0..strands)
                .map(|i| code / 3usize.pow(i as u32) % 3)
                .collect();
            let mut colours = start.clone();
            for w in word {
                let i = w.unsigned_abs() as usize - 1;
                let (x, y) = (colours[i], colours[i + 1]);
                let new = (2 * x + 2 * y) % 3;
                (colours[i], colours[i + 1]) = if *w > 0 { (new, x) } else { (y, new) };
            }
            colours == start
        })
    };
    for (strands, length) in [(3, 6), (3, 8), (4, 6)] {
        let algebra = TemperleyLieb::new(strands).unwrap();
        let search = Search::new(strands, length).unwrap().all_links();
        let mut expected = BTreeSet::new();
        search
            .run(Coefficients::Integers, 0, |leaf| {
                if acts_trivially(strands, &leaf.word()) {
                    expected.insert(leaf.word());
                }
            })
            .unwrap();
        let restricted = search.class(Class::Trivial).unwrap();
        let mut found = BTreeSet::new();
        restricted
            .run(Coefficients::Integers, 0, |leaf| {
                assert_eq!(leaf.jones(), algebra.jones(&leaf.word()).unwrap());
                found.insert(leaf.word());
            })
            .unwrap();
        assert!(!expected.is_empty());
        assert_eq!(found, expected);
    }
}

/// No 5-strand knot of the class of Chen's link has fewer than 24 letters. With 24 there are some,
/// also in the one of 200 parts that is searched here. A sample of them has d = 4.
#[test]
fn class_of_chens_link() {
    let algebra = TemperleyLieb::new(5).unwrap();
    for (length, parts, some) in [(20, 1, false), (22, 1, false), (24, 200, true)] {
        let search = Search::new(5, length).unwrap().class(Class::Chen).unwrap();
        let search = search.parts(parts).unwrap();
        let mut knots = 0;
        search
            .run(Coefficients::Modulo(3), 0, |leaf| {
                if knots % 500 == 0 {
                    let jones = algebra.jones(&leaf.word()).unwrap();
                    assert_eq!(jones.lickorish_millett_d(), Some(4));
                }
                knots += 1;
            })
            .unwrap();
        assert_eq!(knots > 0, some, "{length} letters");
    }
}

#[test]
fn settings_that_do_not_fit_are_refused() {
    let bad = |result: Result<Search, Error>| matches!(result, Err(Error::BadSearch(_)));
    assert!(bad(Search::new(0, 5)));
    assert!(bad(Search::new(1, 5)));
    assert!(bad(Search::new(3, 1)));
    assert!(bad(Search::new(3, 65)));
    assert!(matches!(Search::new(13, 5), Err(Error::TooLarge(_))));
    let search = |strands| Search::new(strands, 5).unwrap();
    assert!(bad(search(3).parts(0)));
    assert!(bad(search(6).class(Class::Trivial)));
    for strands in 2..5 {
        assert!(bad(search(strands).class(Class::Chen)));
    }
    let search = search(3).parts(4).unwrap();
    let run = |kind, part| search.run(kind, part, |_| {});
    assert!(run(Coefficients::Integers, 3).is_ok());
    assert!(matches!(
        run(Coefficients::Integers, 4),
        Err(Error::BadSearch(_))
    ));
    for m in [0, 1, (1 << 31) + 1] {
        assert_eq!(run(Coefficients::Modulo(m), 0), Err(Error::BadModulus(m)));
    }
}
