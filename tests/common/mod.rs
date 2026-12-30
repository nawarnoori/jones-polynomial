//! Helpers for several test files.
#![allow(dead_code)]

use jones_polynomial::{Diagram, Engine, Jones, TemperleyLieb};

pub fn poly(twice_lowest_power: i32, coefficients: &[i128]) -> Jones {
    Jones::new(twice_lowest_power, coefficients.to_vec()).unwrap()
}

/// The word (1 2 ... p-1)^q, whose closure is the torus link T(p, q).
pub fn torus(p: i32, q: usize) -> Vec<i32> {
    (0..q).flat_map(|_| 1..p).collect()
}

/// A repeatable source of random numbers.
pub struct Random(pub u64);

impl Random {
    pub fn below(&mut self, n: u64) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 20) % n
    }

    pub fn word(&mut self, strands: usize, length: usize) -> Vec<i32> {
        (0..length)
            .map(|_| {
                let letter = self.below(strands as u64 - 1) as i32 + 1;
                if self.below(2) == 0 {
                    letter
                } else {
                    -letter
                }
            })
            .collect()
    }
}

/// Compute by braid and by diagram, for the link and its mirror image, exactly and modulo several m,
/// and insist that all agree.
pub fn all_routes(strands: usize, word: &[i32]) -> Jones {
    let algebra = TemperleyLieb::new(strands).unwrap();
    let mut engine = Engine::new();
    let diagram = Diagram::from_braid(strands, word).unwrap();
    let exact = algebra.jones(word).unwrap();
    assert_eq!(exact, engine.jones(&diagram).unwrap(), "{word:?}");
    let mirror: Vec<i32> = word.iter().map(|letter| -letter).collect();
    assert_eq!(exact.mirror(), algebra.jones(&mirror).unwrap(), "{word:?}");
    assert_eq!(
        exact.mirror(),
        engine.jones(&diagram.mirror()).unwrap(),
        "{word:?}"
    );
    for m in [2, 3, 5, 9, 128, 1000, 1 << 31] {
        let reduced = exact.reduce(m).unwrap();
        assert_eq!(reduced, algebra.jones_mod(word, m).unwrap(), "{word:?}");
        assert_eq!(reduced, engine.jones_mod(&diagram, m).unwrap(), "{word:?}");
    }
    exact
}
