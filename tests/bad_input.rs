//! Input that is wrong or too large must give an error, and never a panic or a wrong polynomial.

mod common;

use common::Random;
use jones_polynomial::{
    components_of_closure, jones_of_braid, parse_braid_word, Diagram, Engine, Error, Jones,
    TemperleyLieb, MAX_CROSSINGS,
};

fn bad_diagram(result: Result<Diagram, Error>) -> bool {
    matches!(result, Err(Error::BadDiagram(_)))
}

#[test]
fn braid_words() {
    for (strands, word) in [
        (0, vec![]),
        (1, vec![1]),
        (3, vec![1, 0]),
        (3, vec![3]),
        (3, vec![-3]),
        (3, vec![i32::MIN]),
    ] {
        let bad = |result: Result<(), Error>| matches!(result, Err(Error::BadBraid(_)));
        assert!(bad(jones_of_braid(strands, &word).map(|_| ())), "{word:?}");
        assert!(bad(Diagram::from_braid(strands, &word).map(|_| ())));
        assert!(bad(components_of_closure(strands, &word).map(|_| ())));
    }
    // The empty word is allowed: its closure is a trivial link.
    assert_eq!(jones_of_braid(1, &[]).unwrap(), Jones::one());
    assert_eq!(parse_braid_word("").unwrap(), []);
    assert_eq!(parse_braid_word("{1, -2,+3}").unwrap(), [1, -2, 3]);
    for text in ["s1", "1^2", "1.5", "1 - 2", "1-2", "abc", "99999999999"] {
        assert!(matches!(parse_braid_word(text), Err(Error::BadBraid(_))));
    }
}

#[test]
fn links_that_are_too_large() {
    let too_large = |result: Result<Jones, Error>| matches!(result, Err(Error::TooLarge(_)));
    assert!(matches!(TemperleyLieb::new(13), Err(Error::TooLarge(_))));
    let algebra = TemperleyLieb::new(2).unwrap();
    let mut engine = Engine::new();
    // Integer coefficients are possible for knots with up to 131 crossings.
    assert_eq!(algebra.jones(&[1; 131]).unwrap().coefficients()[0], 1);
    assert!(too_large(algebra.jones(&[1; 133])));
    let mut diagram = |word: &[i32], m| {
        let diagram = Diagram::from_braid(2, word)?;
        engine.jones_mod(&diagram, m)
    };
    // Modulo m up to 2000 crossings are possible.
    let long = vec![1; MAX_CROSSINGS];
    assert_eq!(diagram(&long, 5), algebra.jones_mod(&long, 5));
    assert!(diagram(&long, 5).is_ok());
    assert!(too_large(diagram(&[1; MAX_CROSSINGS + 1], 5)));
    assert!(too_large(algebra.jones_mod(&vec![1; 2100], 5)));
    assert!(too_large(algebra.jones_mod(&vec![1; 100_000], 5)));
    assert!(matches!(
        Diagram::from_braid(usize::MAX, &[]),
        Err(Error::TooLarge(_))
    ));
    // This braid leaves too many ends of strands open at the same time.
    let wide = Diagram::from_braid(40, &common::torus(40, 40)).unwrap();
    assert!(too_large(Engine::new().jones_mod(&wide, 5)));
}

#[test]
fn moduli() {
    let trefoil = jones_of_braid(2, &[1, 1, 1]).unwrap();
    let diagram = Diagram::from_braid(2, &[1, 1, 1]).unwrap();
    let algebra = TemperleyLieb::new(2).unwrap();
    for m in [0, 1, (1 << 31) + 1, u32::MAX] {
        assert_eq!(trefoil.reduce(m), Err(Error::BadModulus(m)));
        assert_eq!(trefoil.is_one_mod(m), Err(Error::BadModulus(m)));
        assert_eq!(trefoil.unit_mod(m), Err(Error::BadModulus(m)));
        assert_eq!(algebra.jones_mod(&[1], m), Err(Error::BadModulus(m)));
        assert_eq!(
            Engine::new().jones_mod(&diagram, m),
            Err(Error::BadModulus(m))
        );
    }
}

#[test]
fn polynomials() {
    let bad = |result| matches!(result, Err(Error::BadPolynomial(_)));
    assert!(bad(Jones::new(i32::MIN, vec![1])));
    assert!(bad(Jones::new(i32::MAX, vec![1])));
    assert!(bad(Jones::new(0, vec![i128::MIN])));
    let zero = Jones::new(4, vec![0, 0]).unwrap();
    assert_eq!((zero.to_string().as_str(), zero.span()), ("0", 0));
    assert_eq!(zero.expansion_at_minus_one(5), Some(vec![]));
    assert_eq!(zero.lickorish_millett_d(), None);
    assert_eq!(zero.mirror(), zero);
    let largest = Jones::new(0, vec![i128::MAX, -i128::MAX]).unwrap();
    assert_eq!(largest.expansion_at_minus_one(usize::MAX), None);
    assert_eq!(largest.lickorish_millett_d(), None);
    assert_eq!(largest.gcd_of_v_minus_one(), 1);
}

#[test]
fn planar_diagram_codes() {
    for text in [
        "",
        "X[]",
        "X[1,2,3]",
        "X[1,2,3,4]",
        "X[1,1,1,1]",
        "X[-1,4,2,5] X[3,6,4,1] X[5,2,6,3]",
        "X[1.0,4,2,5] X[3,6,4,1] X[5,2,6,3]",
        "X[1,4,2,5] X[3,6,4,1] X[5,2,6,3] and more",
        "X[99999999999,1,2,2]",
        // The directions of the lower strands contradict each other.
        "X[1,4,2,5] X[3,6,1,4] X[5,2,3,6]",
        // These codes describe curves on a torus and not in the plane.
        "X[1,2,1,2]",
        "X[1,3,2,4] X[2,4,3,1]",
        "X[1,2,2,3] X[3,4,1,4]",
        // One piece in the plane and one on a torus.
        "X[1,1,2,2] X[3,4,3,4]",
    ] {
        assert!(bad_diagram(Diagram::from_pd_text(text)), "{text}");
    }
    assert!(bad_diagram(Diagram::from_pd(&[])));
    let many: Vec<[u32; 4]> = (0..2001)
        .map(|i| [2 * i, 2 * i, 2 * i + 1, 2 * i + 1])
        .collect();
    assert!(matches!(Diagram::from_pd(&many), Err(Error::TooLarge(_))));
}

#[test]
fn knot_signatures() {
    let good = "rabcdefgahijklhmndckjnopeblimqgfpoqNOwUYc-l14-p";
    assert!(Diagram::from_signature(good).is_ok());
    let unknot = Diagram::from_signature("a").unwrap();
    assert_eq!(Engine::new().jones(&unknot).unwrap(), Jones::one());
    for text in [
        "",
        "b",
        "not a signature",
        "dabcabcv\u{e9}",
        " a",
        &good[1..],
        &good[..46],
    ] {
        assert!(bad_diagram(Diagram::from_signature(text)), "{text}");
    }
    assert!(bad_diagram(Diagram::from_signature(&"a".repeat(1000))));
}

/// Random changes of good codes, and random codes. Whatever is accepted must behave like a link:
/// V(1) = (-2)^(components - 1), and the value at e^(i pi/3) gives a power of 3.
#[test]
fn random_codes_never_give_nonsense() {
    let mut random = Random(99);
    let mut engine = Engine::new();
    let (mut accepted, mut refused) = (0, 0);
    let mut check = |diagram: Result<Diagram, Error>| match diagram {
        Ok(diagram) => {
            let jones = engine.jones(&diagram).unwrap();
            let sum: i128 = jones.coefficients().iter().sum();
            assert_eq!(sum, (-2i128).pow(diagram.components() as u32 - 1));
            assert!(jones.lickorish_millett_d().is_some());
            accepted += 1;
        }
        Err(_) => refused += 1,
    };
    for _ in 0..20_000 {
        // A random list of arcs, each used twice.
        let crossings = 1 + random.below(4) as usize;
        let mut arcs: Vec<u32> = (0..4 * crossings as u32).map(|i| i / 2).collect();
        for i in (1..arcs.len()).rev() {
            arcs.swap(i, random.below(i as u64 + 1) as usize);
        }
        let code: Vec<[u32; 4]> = arcs.chunks(4).map(|c| [c[0], c[1], c[2], c[3]]).collect();
        check(Diagram::from_pd(&code));
        // A good signature with one or two characters replaced.
        let mut text = b"rabcdefgahijklhmndckjnopeblimqgfpoqNOwUYc-l14-p".to_vec();
        for _ in 0..1 + random.below(2) {
            let place = random.below(text.len() as u64) as usize;
            text[place] = 33 + random.below(94) as u8;
        }
        check(Diagram::from_signature(std::str::from_utf8(&text).unwrap()));
    }
    assert!(accepted > 1000 && refused > 1000, "{accepted} {refused}");
}
