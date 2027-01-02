//! Checks of the reading of Dowker-Thistlethwaite codes.
//!
//! The codes of the small knots are those of Rolfsen's table, as the database KnotInfo gives
//! them. The code of 17nh_1956596 comes from B. A. Burton's census of knots.

mod common;

use common::{poly, torus, Random};
use jones_polynomial::{Diagram, Engine, Error, Jones};

/// The knot 17nh_1956596, the smallest one whose polynomial is 1 modulo 5 but not 1.
const KNOT_17: &str = "nJFAgoBMPCdQHkIeL";

/// A code for the diagram, from a walk that begins at the given arc and goes forwards or
/// backwards.
fn code_of(diagram: &Diagram, start: usize, forwards: bool) -> Vec<i32> {
    let crossings = diagram.crossings();
    let n = crossings.len();
    // The crossing and the place at which each arc arrives, and those at which it leaves.
    let (mut head, mut tail) = (vec![(0, 0); 2 * n], vec![(0, 0); 2 * n]);
    for (c, (arcs, &sign)) in crossings.iter().zip(diagram.signs()).enumerate() {
        let (upper_in, upper_out) = if sign > 0 { (3, 1) } else { (1, 3) };
        head[arcs[0] as usize] = (c, 0);
        tail[arcs[2] as usize] = (c, 2);
        head[arcs[upper_in] as usize] = (c, upper_in);
        tail[arcs[upper_out] as usize] = (c, upper_out);
    }
    let mut passes = vec![[0i32; 2]; n];
    let mut arc = start;
    for number in 1..=2 * n as i32 {
        let (c, place) = if forwards { head[arc] } else { tail[arc] };
        arc = crossings[c][(place + 2) % 4] as usize;
        let upper = place % 2 == 1;
        // An even number has a minus sign on the upper strand.
        passes[c][(number % 2) as usize] = if number % 2 == 0 && upper {
            -number
        } else {
            number
        };
    }
    passes.sort_by_key(|pair| pair[1]);
    for (k, pair) in passes.iter().enumerate() {
        assert_eq!(pair[1], 2 * k as i32 + 1);
    }
    passes.iter().map(|pair| pair[0]).collect()
}

/// Whether two polynomials belong to the same knot up to its mirror image, as far as they can tell.
fn same_up_to_mirror(a: &Jones, b: &Jones) -> bool {
    a == b || *a == b.mirror()
}

fn jones(code: &str) -> Jones {
    let diagram = Diagram::from_dt_text(code).unwrap();
    // The documentation promises that the crossing with the number 1, which comes first, is negative.
    assert_eq!(diagram.signs()[0], -1, "{code}");
    Engine::new().jones(&diagram).unwrap()
}

#[test]
fn small_knots() {
    for (name, code, expected) in [
        ("3_1", "4 6 2", poly(-8, &[-1, 1, 0, 1])),
        ("4_1", "4 6 8 2", poly(-4, &[1, -1, 1, -1, 1])),
        ("5_1", "6 8 10 2 4", poly(-14, &[-1, 1, -1, 1, 0, 1])),
        ("5_2", "4 8 10 2 6", poly(-12, &[-1, 1, -1, 2, -1, 1])),
        ("6_1", "4 8 12 10 2 6", poly(-8, &[1, -1, 1, -2, 2, -1, 1])),
        (
            "8_19",
            "4 8 -12 2 -14 -16 -6 -10",
            poly(6, &[1, 0, 1, 0, 0, -1]),
        ),
    ] {
        let found = jones(code);
        assert!(same_up_to_mirror(&found, &expected), "{name}: {found}");
    }
    // All forms of a code give the same diagram.
    let trefoil = Diagram::from_dt(&[4, 6, 2]).unwrap();
    for text in ["bca", "cacbca", " cacbca\r\n", "[4, 6, 2]", "4 6 2"] {
        assert_eq!(Diagram::from_dt_text(text).unwrap(), trefoil, "{text}");
    }
    // Changing all signs exchanges the strands at every crossing, which gives the mirror image, and the
    // function chooses the same one of the two in both cases.
    assert_eq!(jones("BCA"), jones("bca"));
    // One crossing gives the unknot.
    assert_eq!(jones("a"), Jones::one());
    assert_eq!(jones("aaaA"), Jones::one());
}

#[test]
fn the_smallest_knot_for_5() {
    let signature = "rabcdefgahijklhmndckjnopeblimqgfpoqNOwUYc-l14-p";
    let diagram = Diagram::from_signature(signature).unwrap();
    let expected = Engine::new().jones(&diagram).unwrap();
    assert!(expected.is_one_mod(5).unwrap());
    let found = jones(KNOT_17);
    assert!(same_up_to_mirror(&found, &expected), "{found}");
    assert!(same_up_to_mirror(
        &jones(&format!("qaq{KNOT_17}")),
        &expected
    ));
}

/// Write diagrams of random braids as codes, from every starting point and in both directions, and read
/// them again. The polynomial must be that of the braid or of its mirror image.
#[test]
fn every_way_to_read_a_diagram_gives_the_same_polynomial() {
    let mut random = Random(5);
    let mut engine = Engine::new();
    let (mut read, mut refused) = (0, 0);
    while read < 400 {
        let strands = 2 + random.below(5) as usize;
        let length = 1 + random.below(40) as usize;
        let word = random.word(strands, length);
        let diagram = Diagram::from_braid(strands, &word).unwrap();
        if diagram.components() != 1 || diagram.crossings().is_empty() {
            continue;
        }
        let expected = engine.jones(&diagram).unwrap();
        // Whether the code determines the knot does not depend on the starting point.
        let accepted = Diagram::from_dt(&code_of(&diagram, 0, true)).is_ok();
        for start in 0..2 * length {
            for forwards in [true, false] {
                let code = code_of(&diagram, start, forwards);
                match Diagram::from_dt(&code) {
                    Ok(again) => {
                        let found = engine.jones(&again).unwrap();
                        assert!(accepted && same_up_to_mirror(&found, &expected), "{code:?}");
                        assert_eq!(again.writhe().abs(), diagram.writhe().abs(), "{code:?}");
                    }
                    Err(error) => {
                        assert!(!accepted && error.to_string().contains("does not determine"));
                    }
                }
            }
        }
        read += accepted as usize;
        refused += !accepted as usize;
    }
    assert!(refused > 10, "{refused}");
}

#[test]
fn large_codes() {
    // More crossings than the letters and the fixed scratch memory allow.
    let mut engine = Engine::new();
    for (p, q) in [(2, 33), (3, 20), (4, 15)] {
        let diagram = Diagram::from_braid(p as usize, &torus(p, q)).unwrap();
        let expected = engine.jones(&diagram).unwrap();
        let again = Diagram::from_dt(&code_of(&diagram, 0, true)).unwrap();
        assert!(same_up_to_mirror(&engine.jones(&again).unwrap(), &expected));
    }
    let long: Vec<i32> = (1..=2001).map(|k| 2 * k).collect();
    assert!(matches!(Diagram::from_dt(&long), Err(Error::TooLarge(_))));
    assert!(Diagram::from_dt(&long[..2000]).is_err());
}

#[test]
fn codes_that_are_refused() {
    for text in [
        "",
        " ",
        "[]",
        "4 6",
        "4 6 3",
        "4 6 0",
        "4 6 8",
        "4 6 6",
        "4 6 -6",
        "2 4 6 x",
        "4 6 2.0",
        "-2147483648",
        "bcb",
        "bc1",
        "bca!",
        "b ca",
        "bc\u{e9}",
        "cacbc",
        "cacbcaa",
        "dacbca",
        "cbcbca",
        "CACbca",
        "cacbcb",
        "cac",
        "DT[cacbca]",
        "zazabcdefghijklmnopqrstuvwxyza",
    ] {
        let result = Diagram::from_dt_text(text);
        assert!(matches!(result, Err(Error::BadDiagram(_))), "{text}");
    }
    let message = |code: &[i32]| Diagram::from_dt(code).unwrap_err().to_string();
    for code in [
        // The sum of two trefoils, or of a trefoil and its mirror image, from the documentation of SageMath.
        &[4, 6, 2, 10, 12, 8][..],
        // A trefoil with a loop, and two loops.
        &[4, 6, 2, 8],
        &[2, 4],
    ] {
        assert!(message(code).contains("does not determine"), "{code:?}");
    }
    // The walk is the one of a curve that needs further crossings in the plane.
    assert!(message(&[4, 10, 8, 2, 6]).contains("cannot be drawn in the plane"));
}

/// All codes with up to 6 crossings. Those with a diagram in the plane are found here by trying all ways
/// in which the strands can cross, without the rule that the library uses.
#[test]
fn all_small_codes() {
    let mut accepted = Vec::new();
    for n in 1..=6usize {
        let mut count = 0;
        let mut order: Vec<usize> = (0..n).collect();
        loop {
            let code: Vec<i32> = order.iter().map(|k| 2 * *k as i32 + 2).collect();
            let found = Diagram::from_dt(&code);
            // The odd number 2k + 1 is the upper strand, and the arc k arrives at the pass k + 1.
            let arcs = 2 * n as u32;
            let planar: Vec<Diagram> = (0..1u32 << n)
                .filter_map(|choice| {
                    let crossings: Vec<[u32; 4]> = (0..n)
                        .map(|k| {
                            let (upper, lower) = (2 * k as u32, code[k] as u32 - 1);
                            let (before, after) = (upper, (upper + 1) % arcs);
                            if choice >> k & 1 == 1 {
                                [lower, after, (lower + 1) % arcs, before]
                            } else {
                                [lower, before, (lower + 1) % arcs, after]
                            }
                        })
                        .collect();
                    Diagram::from_pd(&crossings).ok()
                })
                .collect();
            match found {
                // Exactly two diagrams are possible, mirror images of each other in the plane.
                Ok(diagram) => {
                    assert_eq!(planar.len(), 2, "{code:?}");
                    let signs = |d: &Diagram| d.signs().to_vec();
                    assert!(
                        planar.iter().any(|d| signs(d) == diagram.signs()),
                        "{code:?}"
                    );
                    count += 1;
                }
                Err(error) if error.to_string().contains("does not determine") => {
                    assert!(planar.is_empty() || planar.len() > 2, "{code:?}");
                }
                Err(_) => assert!(planar.is_empty(), "{code:?}"),
            }
            if !next_order(&mut order) {
                break;
            }
        }
        accepted.push(count);
    }
    // With 2 crossings every diagram of a knot has a crossing that can be removed.
    assert_eq!(accepted, [1, 0, 1, 2, 6, 30]);
}

/// Go to the next order of the numbers in the order of a dictionary.
fn next_order(order: &mut [usize]) -> bool {
    let Some(i) = (1..order.len()).rev().find(|&i| order[i - 1] < order[i]) else {
        return false;
    };
    let j = (i..order.len())
        .rev()
        .find(|&j| order[j] > order[i - 1])
        .unwrap();
    order.swap(i - 1, j);
    order[i..].reverse();
    true
}

/// Random changes of good codes, and random codes. Whatever is accepted must behave like a knot: V is 1
/// at t = 1, its derivative there is 0, and the value at e^(i pi/3) gives a power of 3.
#[test]
fn random_codes_never_give_nonsense() {
    let mut random = Random(20);
    let mut engine = Engine::new();
    let (mut accepted, mut refused) = (0, 0);
    let mut check = |diagram: Result<Diagram, Error>| match diagram {
        Ok(diagram) => {
            let jones = engine.jones(&diagram).unwrap();
            let c = jones.coefficients();
            assert_eq!(c.iter().sum::<i128>(), 1);
            let low = jones.twice_lowest_power() as i128 / 2;
            let derivative: i128 = (low..).zip(c).map(|(power, c)| power * c).sum();
            assert_eq!(derivative, 0);
            assert!(jones.lickorish_millett_d().is_some());
            accepted += 1;
        }
        Err(Error::BadDiagram(_)) => refused += 1,
        Err(error) => panic!("{error}"),
    };
    for _ in 0..40_000 {
        // Change the sign of some letters, and then exchange two letters or overwrite one.
        let mut text = KNOT_17.as_bytes().to_vec();
        for _ in 0..random.below(4) {
            text[random.below(17) as usize] ^= 32;
        }
        match random.below(3) {
            0 => text.swap(random.below(17) as usize, random.below(17) as usize),
            1 => text[random.below(17) as usize] = 33 + random.below(94) as u8,
            _ => {}
        }
        check(Diagram::from_dt_text(std::str::from_utf8(&text).unwrap()));
        let n = 1 + random.below(8) as usize;
        let mut code: Vec<i32> = (1..=n as i32).map(|k| 2 * k).collect();
        for i in (1..n).rev() {
            code.swap(i, random.below(i as u64 + 1) as usize);
        }
        for number in &mut code {
            *number *= 1 - 2 * random.below(2) as i32;
        }
        check(Diagram::from_dt(&code));
    }
    assert!(accepted > 5000 && refused > 5000, "{accepted} {refused}");
}
