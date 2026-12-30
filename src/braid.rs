//! The Jones polynomial of a closed braid, computed in the Temperley-Lieb algebra.
//!
//! The algebra on n strands has a basis of non-crossing ways to join 2n points in pairs ("states").
//! A positive letter acts as A (1 + A^-2 U), a negative one as 1/A (1 + A^2 U), where U puts a cup
//! and a cap in two neighbouring places. Three observations make the action cheap:
//!
//! 1. The factors A and 1/A only shift everything, so they are left out and put back at the end.
//!    Then a letter changes only the states that have a cup in the place where it acts: 14 of the
//!    42 states for five strands. All other states stay where they are in memory.
//! 2. Written in t = A^-4, the powers in one state are all whole or all half-whole, so a weight
//!    needs one cell for each power of t and at most (number of letters + 1) cells in all.
//! 3. Every move is by at most one cell, so the loops have a fixed length and use vector
//!    instructions.

use crate::contract::{coefficient_bits, with_width};
use crate::diagram::MAX_CROSSINGS;
use crate::error::{check_modulus, grow, Error};
use crate::laurent::Jones;
use crate::ring::{Exact128, Exact32, Exact64, Mod32, Mod8, Ring};
use std::collections::HashMap;

/// The largest number of strands for [`TemperleyLieb`]. With 12 strands there are 208012 states.
pub const MAX_STRANDS: usize = 12;

/// Spare cells on each side while the braid is being closed. Closing moves by at most (n - 1) / 2.
pub(crate) const MARGIN: usize = 8;

/// Read whole numbers from text. White space, commas, semicolons and brackets separate the numbers,
/// and so do the letters in `also`. Everything else is an error.
pub(crate) fn parse_numbers<T: std::str::FromStr>(
    text: &str,
    also: &str,
) -> Result<Vec<T>, String> {
    text.split(|c: char| c.is_whitespace() || ",;()[]{}".contains(c) || also.contains(c))
        .filter(|w| !w.is_empty())
        .map(|w| {
            w.parse()
                .map_err(|_| format!("`{w}` cannot be read as one of the numbers of this code"))
        })
        .collect()
}

/// Read a braid word from text, for example `1 -2 1 -2` or `{1,-2,1,-2}`.
///
/// White space, commas, semicolons and brackets separate the letters. Every letter is a whole number.
/// Returns [`Error::BadBraid`] when anything else occurs, for example `s1^2`. A text without letters is
/// the empty word.
pub fn parse_braid_word(text: &str) -> Result<Vec<i32>, Error> {
    parse_numbers(text, "").map_err(Error::BadBraid)
}

/// Check that there is at least one strand and that a word uses only the generators of the braid
/// group on this number of strands.
pub(crate) fn check_word(strands: usize, word: &[i32]) -> Result<(), Error> {
    if strands == 0 {
        return Err(Error::BadBraid("a braid needs at least one strand".into()));
    }
    if strands > MAX_CROSSINGS {
        return Err(Error::TooLarge(format!(
            "a braid may have at most {MAX_CROSSINGS} strands"
        )));
    }
    match word
        .iter()
        .find(|&&w| w == 0 || w.unsigned_abs() as usize >= strands)
    {
        Some(w) => Err(Error::BadBraid(format!(
            "the letter {w} is not a generator of the braid group on {strands} strands"
        ))),
        None => Ok(()),
    }
}

/// The number of components of the closure of a braid word.
///
/// Returns the same errors for a bad word as [`TemperleyLieb::jones`].
pub fn components_of_closure(strands: usize, word: &[i32]) -> Result<usize, Error> {
    check_word(strands, word)?;
    Ok(count_components(strands, word))
}

fn count_components(strands: usize, word: &[i32]) -> usize {
    let mut place: Vec<usize> = (0..strands).collect();
    for &w in word {
        let i = w.unsigned_abs() as usize;
        place.swap(i - 1, i);
    }
    let mut circles = 0;
    for start in 0..strands {
        let mut at = start;
        circles += (place[at] != usize::MAX) as usize;
        while place[at] != usize::MAX {
            at = std::mem::replace(&mut place[at], usize::MAX);
        }
    }
    circles
}

/// Computes the Jones polynomials of closed braids on a fixed number of strands.
///
/// The value holds tables for the Temperley-Lieb algebra on this number of strands. Making them takes
/// a moment for 10 or more strands, so make one value and use it for many words. It can be shared
/// between threads. On at most 5 strands this is the quickest way; on more strands
/// [`Engine`](crate::Engine) with [`Diagram::from_braid`](crate::Diagram::from_braid) is quicker.
pub struct TemperleyLieb {
    strands: usize,
    states: usize,
    /// Whether the powers of t in this state are half-whole.
    half: Vec<bool>,
    /// For every generator: each state with a cup there, followed by the states that U sends to it.
    cups: Vec<Vec<(u32, Vec<u32>)>>,
    /// For the closure itself (entry 0) and for the closure after U_i (entry i + 1): the number of
    /// circles besides the first that each state gives. A state with a cup counts one more.
    pub(crate) circles: Vec<Vec<u8>>,
}

impl TemperleyLieb {
    /// Make the tables for a number of strands.
    ///
    /// Returns [`Error::BadBraid`] for 0 strands and [`Error::TooLarge`] for more than
    /// [`MAX_STRANDS`].
    pub fn new(strands: usize) -> Result<TemperleyLieb, Error> {
        check_word(strands, &[])?;
        if strands > MAX_STRANDS {
            return Err(Error::TooLarge(format!(
                "the algebra is available for at most {MAX_STRANDS} strands"
            )));
        }
        let n = strands;
        // Points 0 to n - 1 are at the bottom, points n to 2n - 1 on top. State 0 is the identity.
        let identity: Vec<u8> = (n..2 * n).chain(0..n).map(|p| p as u8).collect();
        let mut number: HashMap<Vec<u8>, u32> = HashMap::from([(identity.clone(), 0)]);
        let mut states = vec![identity];
        let mut image: Vec<Vec<(u32, bool)>> = vec![Vec::new(); n - 1];
        let mut s = 0;
        while s < states.len() {
            for (i, image) in image.iter_mut().enumerate() {
                let (left, right) = (n + i, n + i + 1);
                let mut joined = states[s].clone();
                let (x, y) = (joined[left] as usize, joined[right] as usize);
                if x == right {
                    image.push((s as u32, true));
                    continue;
                }
                (joined[x], joined[y]) = (y as u8, x as u8);
                (joined[left], joined[right]) = (right as u8, left as u8);
                let next = states.len() as u32;
                let to = *number.entry(joined.clone()).or_insert(next);
                if to == next {
                    states.push(joined);
                }
                image.push((to, false));
            }
            s += 1;
        }
        let closing: Vec<u8> = states
            .iter()
            .map(|state| {
                let mut seen = vec![false; 2 * n];
                let mut circles = 0;
                for start in 0..2 * n {
                    circles += !seen[start] as u8;
                    let mut p = start;
                    while !seen[p] {
                        seen[p] = true;
                        let q = state[p] as usize;
                        seen[q] = true;
                        p = (q + n) % (2 * n);
                    }
                }
                circles
            })
            .collect();
        let mut circles = vec![closing.iter().map(|c| c - 1).collect::<Vec<u8>>()];
        let mut cups = Vec::new();
        for image in &image {
            circles.push(
                image
                    .iter()
                    .map(|&(to, cup)| closing[to as usize] - 1 + cup as u8)
                    .collect(),
            );
            let mut list: Vec<(u32, Vec<u32>)> = (0..states.len())
                .filter(|&s| image[s].1)
                .map(|s| (s as u32, Vec::new()))
                .collect();
            for (s, &(to, cup)) in image.iter().enumerate() {
                if !cup {
                    let place = list.binary_search_by_key(&to, |entry| entry.0).unwrap();
                    list[place].1.push(s as u32);
                }
            }
            cups.push(list);
        }
        let half = closing.iter().map(|&c| (n - c as usize) % 2 == 1).collect();
        Ok(TemperleyLieb {
            strands,
            states: states.len(),
            half,
            cups,
            circles,
        })
    }

    /// The number of strands.
    pub fn strands(&self) -> usize {
        self.strands
    }

    /// Room for one vector: a weight of W cells for every state, and W spare cells at either end.
    pub(crate) fn cells<R: Ring, const W: usize>(&self) -> usize {
        (self.states + 2) * W
    }

    /// Apply one letter without its factor A or 1/A. `generator` counts from 0.
    ///
    /// The first and last cell of every weight have to be zero before and after, because reading a
    /// weight one place to the side touches the end cell of its neighbour.
    #[inline(always)]
    pub(crate) fn apply<R: Ring, const W: usize>(
        &self,
        ring: R,
        cells: &mut [R::E],
        generator: usize,
        positive: bool,
    ) {
        for (cup, sources) in &self.cups[generator] {
            let here = (*cup as usize + 1) * W;
            // The circle that closes in a state with a cup turns 1 + t^(1/2) U into -t.
            let side = if positive { here - 1 } else { here + 1 };
            let old: &[R::E; W] = cells[side..side + W].try_into().unwrap();
            let mut sum = [R::E::default(); W];
            for i in 0..W {
                sum[i] = ring.sub(R::E::default(), old[i]);
            }
            // A step by t^(1/2) stays in the same cell or not, depending on the kind of the state.
            let moved = self.half[*cup as usize] != positive;
            for &source in sources {
                let from = (source as usize + 1) * W;
                let from = if !moved {
                    from
                } else if positive {
                    from - 1
                } else {
                    from + 1
                };
                let values: &[R::E; W] = cells[from..from + W].try_into().unwrap();
                for i in 0..W {
                    sum[i] = ring.add(sum[i], values[i]);
                }
            }
            cells[here..here + W].copy_from_slice(&sum);
        }
    }

    /// Close the braid. `circles` is one of the lists in `self.circles`. The result has W + 2 MARGIN
    /// cells and starts MARGIN powers lower than the weights. `work` is scratch memory.
    #[inline(always)]
    pub(crate) fn close<R: Ring, const W: usize>(
        &self,
        ring: R,
        cells: &[R::E],
        circles: &[u8],
        work: &mut Vec<R::E>,
        out: &mut [R::E],
    ) {
        let n = self.strands;
        let long = W + 2 * MARGIN;
        // Add up the states with the same number of circles, then use Horner's rule.
        work.clear();
        work.resize((n + 1) * long, R::E::default());
        let mut half = [false; MAX_STRANDS + 1];
        for (s, &count) in circles.iter().enumerate() {
            let at = count as usize * long + MARGIN;
            let sum: &mut [R::E; W] = (&mut work[at..at + W]).try_into().unwrap();
            let values: &[R::E; W] = cells[(s + 1) * W..(s + 2) * W].try_into().unwrap();
            for i in 0..W {
                sum[i] = ring.add(sum[i], values[i]);
            }
            half[count as usize] = self.half[s];
        }
        for count in (1..=n).rev() {
            // Multiply by -(t^(1/2) + t^(-1/2)) and add the next sum.
            let (lower, upper) = work.split_at_mut(count * long);
            let next = &mut lower[(count - 1) * long..];
            let sum = &upper[..long];
            // The kinds alternate with the number of circles; the last sum tells where to begin.
            let is_half = half[0] != (count % 2 == 1);
            let (a, b) = if is_half {
                (&sum[1..long - 1], &sum[..long - 2])
            } else {
                (&sum[1..long - 1], &sum[2..long])
            };
            for ((cell, &x), &y) in next[1..long - 1].iter_mut().zip(a).zip(b) {
                *cell = ring.sub(ring.sub(*cell, x), y);
            }
        }
        out[..long].copy_from_slice(&work[..long]);
    }

    /// Whether the powers in the closed braid are half-whole before the factors A are put back.
    pub(crate) fn closed_is_half(&self) -> bool {
        self.strands % 2 == 0
    }

    /// The Jones polynomial of the closure of a word, with integer coefficients.
    ///
    /// The coefficients are computed in as many bits as are proved to be enough. Returns
    /// [`Error::BadBraid`] when a letter is 0 or does not belong to the braid group on this number of
    /// strands. Returns [`Error::TooLarge`] when 128 bits are not proved to be enough, which happens
    /// from 132 letters on for a knot and a little earlier for a link with many components.
    pub fn jones(&self, word: &[i32]) -> Result<Jones, Error> {
        check_word(self.strands, word)?;
        match coefficient_bits(word.len(), count_components(self.strands, word)) {
            0..=32 => self.evaluate(Exact32, word),
            33..=64 => self.evaluate(Exact64, word),
            65..=128 => self.evaluate(Exact128, word),
            _ => Err(Error::TooLarge(
                "the braid word is too long for integer coefficients; ask for a result modulo m"
                    .into(),
            )),
        }
    }

    /// The Jones polynomial of the closure of a word, with every coefficient replaced by its remainder
    /// modulo m, a number from 0 to m - 1. All computations are done modulo m.
    ///
    /// Returns [`Error::BadModulus`] when m is not from 2 to 2^31, [`Error::BadBraid`] for a bad letter,
    /// and [`Error::TooLarge`] for more than 2045 letters or when there is not enough memory.
    pub fn jones_mod(&self, word: &[i32], m: u32) -> Result<Jones, Error> {
        check_word(self.strands, word)?;
        check_modulus(m)?;
        if m <= Mod8::LARGEST {
            self.evaluate(Mod8::new(m), word)
        } else {
            self.evaluate(Mod32::new(m), word)
        }
    }

    fn evaluate<R: Ring>(&self, ring: R, word: &[i32]) -> Result<Jones, Error> {
        let negative = word.iter().filter(|&&w| w < 0).count();
        with_width!(word.len() + 3, W => {
            let mut cells = Vec::new();
            grow(&mut cells, self.cells::<R, W>())?;
            let offset = negative + 1;
            cells[W + offset] = ring.one();
            for &w in word {
                self.apply::<R, W>(ring, &mut cells, w.unsigned_abs() as usize - 1, w > 0);
            }
            let mut out = vec![R::E::default(); W + 2 * MARGIN];
            self.close::<R, W>(ring, &cells, &self.circles[0], &mut Vec::new(), &mut out);
            let writhe: i32 = word.iter().map(|w| w.signum()).sum();
            Ok(self.finish(ring, &out, offset, writhe))
        })
    }

    /// Put the factors A and the correction for the writhe back: together they are
    /// (-1)^writhe * t^(writhe / 2).
    pub(crate) fn finish<R: Ring>(
        &self,
        ring: R,
        closed: &[R::E],
        offset: usize,
        writhe: i32,
    ) -> Jones {
        let sign = if writhe % 2 == 0 { 1 } else { -1 };
        let lowest2 = -2 * (offset + MARGIN) as i32 + self.closed_is_half() as i32 + writhe;
        let tidy = |c: i128| ring.modulus().map_or(c, |m| c.rem_euclid(m as i128));
        Jones::trimmed(
            lowest2,
            closed.iter().map(|&c| tidy(sign * ring.lift(c))).collect(),
        )
    }
}

/// The Jones polynomial of the closure of one braid word, with integer coefficients.
///
/// It chooses the quicker of the two methods of this library: [`TemperleyLieb`] on at most 5 strands
/// and [`Engine`](crate::Engine) on more. Returns the errors of these two and of
/// [`Diagram::from_braid`](crate::Diagram::from_braid) for bad words and for links that are too large.
pub fn jones_of_braid(strands: usize, word: &[i32]) -> Result<Jones, Error> {
    if strands <= 5 {
        TemperleyLieb::new(strands)?.jones(word)
    } else {
        crate::Engine::new().jones(&crate::Diagram::from_braid(strands, word)?)
    }
}
