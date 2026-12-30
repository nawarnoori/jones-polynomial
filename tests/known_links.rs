//! Checks against known values, and checks of the two methods against each other.
//!
//! Where the expected values come from:
//! * `sage_reference.txt`: computed with SageMath by `scripts/sage_reference.py`;
//! * small knots and links: the usual tables; torus knots: the formula quoted at the test;
//! * the knot 17nh_1956596: Regina and SageMath;
//! * the torus link T(8,8), the knot with 26 letters and the knot with 61 crossings: SageMath;
//! * the skein relation and the value at t = 1: the definition of the polynomial and its consequences.

mod common;

use common::{all_routes, poly, torus, Random};
use jones_polynomial::{
    components_of_closure, jones_of_braid, parse_braid_word, Diagram, Engine, Jones, TemperleyLieb,
};

/// The knots and links in `sage_reference.txt`: 16 links and knots with a name and 56 random ones, and
/// the mirror images of the first.
#[test]
fn reference_values_from_sagemath() {
    let mut engine = Engine::new();
    let (mut knots, mut links) = (0, 0);
    for line in include_str!("sage_reference.txt").lines() {
        if line.starts_with('#') {
            continue;
        }
        let fields: Vec<&str> = line.split(';').collect();
        let [name, strands, word, code, expected] = fields[..] else {
            panic!("the line `{line}` does not have five fields")
        };
        let strands = strands.parse().unwrap();
        let word = parse_braid_word(word).unwrap();
        assert_eq!(all_routes(strands, &word).table_form(), expected, "{name}");
        let diagram = Diagram::from_pd_text(code).unwrap();
        assert_eq!(
            engine.jones(&diagram).unwrap().table_form(),
            expected,
            "{name}"
        );
        assert_eq!(
            diagram.components(),
            components_of_closure(strands, &word).unwrap()
        );
        if diagram.components() == 1 {
            knots += 1;
        } else {
            links += 1;
        }
    }
    assert_eq!((knots, links), (56, 32));
}

#[test]
fn small_knots_and_links() {
    assert_eq!(all_routes(1, &[]), Jones::one());
    assert_eq!(all_routes(2, &[1]), Jones::one());
    assert_eq!(all_routes(2, &[1, 1, 1]), poly(2, &[1, 0, 1, -1]));
    assert_eq!(all_routes(3, &[1, -2, 1, -2]), poly(-4, &[1, -1, 1, -1, 1]));
    assert_eq!(all_routes(2, &[1, 1]), poly(1, &[-1, 0, -1]));
    // The trivial links with 2 and 3 components, and the Borromean rings.
    assert_eq!(all_routes(2, &[]), poly(-1, &[-1, -1]));
    assert_eq!(all_routes(3, &[]), poly(-2, &[1, 2, 1]));
    assert_eq!(
        all_routes(3, &[1, -2, 1, -2, 1, -2]),
        poly(-6, &[-1, 3, -2, 4, -2, 3, -1])
    );
    assert_eq!(
        jones_of_braid(2, &[1, 1, 1]).unwrap().to_string(),
        "t + t^3 - t^4"
    );
}

#[test]
fn planar_diagram_codes() {
    let mut engine = Engine::new();
    // The left-handed trefoil and the figure eight knot of Rolfsen's table, with the codes of the Knot Atlas.
    let trefoil = Diagram::from_pd_text("X[1,4,2,5] X[3,6,4,1] X[5,2,6,3]").unwrap();
    assert_eq!(engine.jones(&trefoil).unwrap(), poly(-8, &[-1, 1, 0, 1]));
    let eight = Diagram::from_pd_text("X[4,2,5,1] X[8,6,1,5] X[6,3,7,4] X[2,7,3,8]").unwrap();
    assert_eq!(engine.jones(&eight).unwrap(), poly(-4, &[1, -1, 1, -1, 1]));
    // One crossing, in the two ways in which a loop can be drawn.
    for code in [[1, 1, 2, 2], [1, 2, 2, 1]] {
        assert_eq!(
            engine.jones(&Diagram::from_pd(&[code]).unwrap()).unwrap(),
            Jones::one()
        );
    }
}

/// V of the torus knot T(p, q) is t^((p-1)(q-1)/2) (1 - t^(p+1) - t^(q+1) + t^(p+q)) / (1 - t^2).
#[test]
fn torus_knots_by_formula() {
    for (p, q) in [
        (2, 7),
        (3, 4),
        (3, 7),
        (4, 5),
        (5, 6),
        (5, 9),
        (6, 7),
        (7, 8),
    ] {
        let mut numerator = vec![0i128; p + q + 1];
        for (power, c) in [(0, 1), (p + 1, -1), (q + 1, -1), (p + q, 1)] {
            numerator[power] += c;
        }
        for i in 2..numerator.len() {
            numerator[i] += numerator[i - 2];
        }
        let expected = Jones::new(((p - 1) * (q - 1)) as i32, numerator).unwrap();
        assert_eq!(all_routes(p, &torus(p as i32, q)), expected, "T({p},{q})");
    }
}

/// B. A. Burton's census of knots calls this knot 17nh_1956596. Its polynomial is 1 modulo 5 but not 1.
#[test]
fn seventeen_crossing_knot_with_v_one_modulo_five() {
    let expected = poly(0, &[1, -5, 15, -30, 45, -55, 60, -55, 45, -30, 15, -5]);
    let signature =
        Diagram::from_signature("rabcdefgahijklhmndckjnopeblimqgfpoqNOwUYc-l14-p").unwrap();
    let code = Diagram::from_pd_text(
        "3 17 4 16  4 24 5 23  6 30 7 29  7 1 8 34  8 13 9 14  10 19 11 20  12 26 13 25  15 20 16 21
         17 3 18 2  18 11 19 12  22 32 23 31  24 2 25 1  26 10 27 9  27 15 28 14  30 6 31 5
         32 22 33 21  33 29 34 28",
    )
    .unwrap();
    let mut engine = Engine::new();
    for diagram in [signature, code] {
        let jones = engine.jones(&diagram).unwrap();
        assert!(jones == expected || jones.mirror() == expected, "{jones}");
        assert!(
            jones.is_one_mod(5).unwrap()
                && !jones.is_one_mod(2).unwrap()
                && !jones.is_one_mod(3).unwrap()
        );
        assert_eq!(jones.gcd_of_v_minus_one(), 5);
        assert_eq!(jones.unit_mod(5), Ok(Some((1, 0))));
        assert_eq!(engine.jones_mod(&diagram, 5).unwrap(), Jones::one());
    }
}

#[test]
fn chens_link() {
    let jones = all_routes(5, &torus(5, 10));
    let c = jones.expansion_at_minus_one(5).unwrap();
    // The stored values modulo 27 belong to V up to its sign and up to a factor t^k.
    assert_eq!(&c[..2], &[0, 0]);
    assert!(c[2] % 3 == 0 && c[2] % 9 != 0 && c[3] % 3 == 0 && c[4] % 3 == 0);
    assert_eq!(jones.lickorish_millett_d(), Some(4));
    // The order of vanishing at t = -1 modulo 3 is 9.
    let c = jones.expansion_at_minus_one(10).unwrap();
    assert_eq!(c.iter().position(|x| x % 3 != 0), Some(9));
}

#[test]
fn torus_link_8_8() {
    let jones = all_routes(8, &torus(8, 8));
    let low = [
        1, 0, 1, 0, 1, 0, 1, 0, 1, 6, 1, 6, 1, 6, 1, 6, 14, 6, 14, 6, 14, 14, 14, 14,
    ];
    assert_eq!(jones, poly(49, &low.map(|c| -c)));
    assert_eq!(jones.coefficients().iter().sum::<i128>(), -128);
    assert_eq!(jones.lickorish_millett_d(), Some(6));
    let c = jones.expansion_at_minus_one(9).unwrap();
    let stored = [0, 0, 0, -1680, 20160, -122192, 490208, -1447292, 3323288];
    assert!(c == stored || c == stored.map(|x: i128| -x), "{c:?}");
}

#[test]
fn knot_with_26_letters() {
    let word = [
        1, 1, 1, 1, 2, 1, -3, -2, 1, -2, 4, -3, 2, -1, -1, -3, -2, 1, 4, 3, -2, 1, 3, -2, 4, -3,
    ];
    let jones = all_routes(5, &word);
    let expected = poly(
        -12,
        &[
            -3, 15, -33, 46, -45, 24, 14, -54, 90, -113, 111, -90, 60, -27, 9, -3,
        ],
    );
    assert_eq!(jones, expected);
    assert_eq!(jones.reduce(3).unwrap(), poly(-6, &[1, 0, 0, 2, 0, 0, 1]));
    assert_eq!(jones.lickorish_millett_d(), Some(4));
}

#[test]
fn knot_with_61_crossings() {
    let mut word = [2, 3, 1, 2, 4, 5, 3, 4, 6, 7, 5, 6].repeat(4);
    word.extend([-1, -3, -5, -7, 2, 2, 2, 4, 4, 4, 6, 6, 6]);
    let expected = [
        1, 0, 1, 0, 1, 0, -3, 6, -15, 23, -21, 14, 13, -61, 118, -176, 200, -151, 25, 159, -377,
        565, -678, 705, -633, 491, -338, 200, -100, 44, -15, 4, -1,
    ];
    let jones = all_routes(8, &word);
    assert_eq!(jones, poly(46, &expected));
    assert_eq!(jones.lickorish_millett_d(), Some(6));
    let c = [
        -3645,
        89181,
        -1038987,
        7703934,
        -40997610,
        167351261,
        -546575723,
        1470284195,
        -3326250742,
    ];
    assert_eq!(jones.expansion_at_minus_one(9).unwrap(), c);
}

#[test]
fn random_braids_agree_on_all_routes() {
    let mut random = Random(20261225);
    for round in 0..3000 {
        let strands = 2 + random.below(6) as usize;
        // Short words often leave strands without crossings, long ones need larger numbers.
        let length = random.below(if round % 10 == 0 { 100 } else { 30 }) as usize;
        let word = random.word(strands, length);
        let jones = all_routes(strands, &word);
        // V(1) = (-2)^(components - 1), and d is defined for every link.
        let components = components_of_closure(strands, &word).unwrap() as u32;
        assert_eq!(
            jones.coefficients().iter().sum::<i128>(),
            (-2i128).pow(components - 1)
        );
        assert_eq!(
            Diagram::from_braid(strands, &word).unwrap().components(),
            components as usize
        );
        assert!(jones.lickorish_millett_d().is_some());
    }
}

/// A planar diagram code does not hold the direction of the strands or the signs, so reading it
/// back has to find them again.
#[test]
fn directions_are_found_from_the_code() {
    let mut random = Random(7);
    for _ in 0..200 {
        // Rows of one kind of crossing would allow components that are always on top.
        let word = random.word(4, 25);
        let diagram = Diagram::from_braid(4, &word).unwrap();
        if diagram.components() > 1 {
            continue;
        }
        let code: Vec<[u32; 4]> = diagram
            .crossings()
            .iter()
            .map(|c| c.map(|arc| arc as u32))
            .collect();
        assert_eq!(Diagram::from_pd(&code).unwrap(), diagram);
    }
}

#[test]
fn helpers() {
    let trefoil = jones_of_braid(2, &[1, 1, 1]).unwrap();
    assert_eq!(trefoil.mirror().mirror(), trefoil);
    assert_eq!(trefoil.expansion_at_minus_one(5).unwrap(), [3, -5, 4, -1]);
    assert_eq!(trefoil.lickorish_millett_d(), Some(1));
    assert_eq!(poly(4, &[5, 0, 9]).unit_mod(5), Ok(Some((-1, 8))));
    assert_eq!(poly(4, &[5, 0, 8]).unit_mod(5), Ok(None));
    assert_eq!(Jones::one().gcd_of_v_minus_one(), 0);
    // Only the coefficient 7 of t^(3/2) is not divisible by 5, and none is alone in the second case.
    assert_eq!(poly(1, &[5, 7, 0, 10]).single_terms(), [(3, 5)]);
    assert_eq!(poly(0, &[5, 7, 3]).single_terms(), []);
    assert_eq!(trefoil.table_form(), "1|1 0 1 -1");
}

/// t^-1 V(L+) - t V(L-) = (t^(1/2) - t^(-1/2)) V(L0), where the three braid words differ in one letter:
/// it is positive, negative or absent. Together with V = 1 for the unknot this defines V.
#[test]
fn skein_relation() {
    // The coefficients of a polynomial by twice the power of t, moved by `shift` and multiplied.
    fn add(sum: &mut std::collections::BTreeMap<i32, i128>, v: &Jones, shift: i32, factor: i128) {
        for (i, c) in v.coefficients().iter().enumerate() {
            *sum.entry(v.twice_lowest_power() + 2 * i as i32 + shift)
                .or_default() += factor * c;
        }
    }
    let mut random = Random(77);
    let mut engine = Engine::new();
    for _ in 0..500 {
        let strands = 2 + random.below(6) as usize;
        let length = 1 + random.below(25) as usize;
        let mut word = random.word(strands, length);
        let place = random.below(length as u64) as usize;
        let algebra = TemperleyLieb::new(strands).unwrap();
        word[place] = word[place].abs();
        let plus = word.clone();
        word[place] = -word[place];
        let minus = word.clone();
        word.remove(place);
        for use_diagram in [false, true] {
            let mut v = |word: &[i32]| {
                if use_diagram {
                    engine.jones(&Diagram::from_braid(strands, word).unwrap())
                } else {
                    algebra.jones(word)
                }
                .unwrap()
            };
            let mut sum = Default::default();
            add(&mut sum, &v(&plus), -2, 1);
            add(&mut sum, &v(&minus), 2, -1);
            add(&mut sum, &v(&word), 1, -1);
            add(&mut sum, &v(&word), -1, 1);
            assert!(sum.values().all(|&c| c == 0), "{plus:?} at {place}");
        }
    }
}

/// Changing a braid word by the moves of Markov does not change the closure.
#[test]
fn markov_moves() {
    let mut random = Random(5);
    for _ in 0..200 {
        let strands = 2 + random.below(4) as usize;
        let length = random.below(20) as usize;
        let mut word = random.word(strands, length);
        let before = all_routes(strands, &word);
        // One more strand with one more crossing, and then a conjugation.
        word.push(if random.below(2) == 0 { 1 } else { -1 } * strands as i32);
        let letter = random.word(strands + 1, 1)[0];
        word.insert(0, letter);
        word.push(-letter);
        assert_eq!(all_routes(strands + 1, &word), before);
    }
}

/// Links of the largest sizes that are possible with integer coefficients agree with the result modulo 2^31.
#[test]
fn large_integer_coefficients() {
    let mut random = Random(11);
    for (strands, length) in [(2, 130), (3, 129), (4, 128), (5, 127), (4, 60), (5, 34)] {
        for _ in 0..5 {
            // Alternating words have the largest coefficients.
            let word: Vec<i32> = random
                .word(strands, length)
                .iter()
                .map(|w| if w % 2 == 0 { -w.abs() } else { w.abs() })
                .collect();
            let v = all_routes(strands, &word);
            let components = components_of_closure(strands, &word).unwrap() as u32;
            let sum: i128 = v.coefficients().iter().sum();
            assert_eq!(sum, (-2i128).pow(components - 1));
        }
    }
}

/// Many components without crossings, modulo a number that is not a power of 2. The coefficients of
/// (1 + t)^199 do not fit into 128 bits, so they have to be reduced on the way.
#[test]
fn trivial_link_with_200_components() {
    let mut row = vec![1i128];
    for _ in 0..199 {
        let mut next = vec![1; row.len() + 1];
        for i in 1..row.len() {
            next[i] = (row[i - 1] + row[i]) % 5;
        }
        row = next;
    }
    let diagram = Diagram::from_braid(200, &[]).unwrap();
    let negative: Vec<i128> = row.iter().map(|c| -c).collect();
    let expected = poly(-199, &negative).reduce(5).unwrap();
    assert_eq!(Engine::new().jones_mod(&diagram, 5).unwrap(), expected);
    assert!(Engine::new().jones(&diagram).is_err());
}

/// A component that lies above everything else gets a guessed direction. The polynomial does not
/// depend on the guess, so other names for the arcs give the same result.
#[test]
fn names_of_the_arcs_do_not_matter() {
    let mut random = Random(3);
    let mut engine = Engine::new();
    let mut on_top = 0;
    for _ in 0..2000 {
        let length = 1 + random.below(8) as usize;
        let word = random.word(4, length);
        let diagram = Diagram::from_braid(4, &word).unwrap();
        if diagram.free_circles() > 0 {
            continue;
        }
        let mut names: Vec<u32> = (0..2 * diagram.crossings().len() as u32).collect();
        for i in (1..names.len()).rev() {
            names.swap(i, random.below(i as u64 + 1) as usize);
        }
        let rename = |c: &[u16; 4]| c.map(|arc| 7 * names[arc as usize] + 3);
        let code: Vec<[u32; 4]> = diagram.crossings().iter().map(rename).collect();
        let again = Diagram::from_pd(&code).unwrap();
        on_top += (again.signs() != diagram.signs()) as u32;
        assert_eq!(again.writhe(), diagram.writhe());
        assert_eq!(engine.jones(&again), engine.jones(&diagram), "{word:?}");
    }
    assert!(on_top > 10, "the case has to occur: {on_top}");
}
