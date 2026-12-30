//! Restrict a braid search to words that act trivially on the 3-colourings of the strands.
//!
//! The braid group on at most five strands, divided by the cubes of its generators, is a finite
//! group (H. S. M. Coxeter), with 155520 elements for five strands. An element is given by its action
//! on 3-colourings together with its exponent sum modulo 3.

use crate::error::Error;
use std::collections::HashMap;

/// The braid words that act trivially on the 3-colourings of the strands, in two classes.
///
/// A 3-move replaces three equal letters in a row by nothing, or the other way round. It keeps the
/// class of a word.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Class {
    /// Trivial action and exponent sum divisible by 3. The closures can be changed into a trivial link
    /// by 3-moves.
    Trivial,
    /// Trivial action and exponent sum not divisible by 3. Such words exist only on five strands, among
    /// the numbers of strands from 2 to 5. They are the class of a link found by Q. Chen, the closure
    /// of (1 2 3 4)^10, and of its mirror image.
    Chen,
}

#[derive(Clone, Debug)]
/// A table that tells for every element how many letters are needed to get into the class.
pub(crate) struct ThreeMoves {
    /// The element after one more letter, and in the upper 8 bits how many letters that element is
    /// away from the class. Letters are numbered as in `search.rs`.
    pub(crate) next: Vec<[u32; 8]>,
    pub(crate) start: u32,
}

/// The images of the n basis colourings, each a vector of n digits in base 3, and the exponent sum.
type Element = ([u8; 5], u8);

fn step(&(mut images, sum): &Element, letter: usize) -> Element {
    // The third colour at a crossing of the colours x and y is 2x + 2y modulo 3.
    let third = |mut x: u8, mut y: u8| {
        let (mut out, mut place) = (0u32, 1u32);
        for _ in 0..5 {
            out += place * ((2 * (x % 3) + 2 * (y % 3)) % 3) as u32;
            (x, y, place) = (x / 3, y / 3, place * 3);
        }
        out as u8
    };
    let i = letter / 2;
    let (x, y) = (images[i], images[i + 1]);
    if letter % 2 == 0 {
        (images[i], images[i + 1]) = (third(x, y), x);
        (images, (sum + 1) % 3)
    } else {
        (images[i], images[i + 1]) = (y, third(x, y));
        (images, (sum + 2) % 3)
    }
}

impl ThreeMoves {
    pub(crate) fn new(strands: usize, class: Class) -> Result<ThreeMoves, Error> {
        if !(2..=5).contains(&strands) {
            return Err(Error::BadSearch(
                "the restriction to a 3-move class needs from 2 to 5 strands".into(),
            ));
        }
        let letters = 2 * (strands - 1);
        let identity = [1, 3, 9, 27, 81];
        let targets: &[u8] = if class == Class::Trivial {
            &[0]
        } else {
            &[1, 2]
        };
        let mut queue: Vec<Element> = targets.iter().map(|&sum| (identity, sum)).collect();
        let mut distance = vec![0u8; queue.len()];
        let mut number: HashMap<Element, u32> = queue.iter().copied().zip(0..).collect();
        let mut next = Vec::new();
        while next.len() < queue.len() {
            let element = queue[next.len()];
            let mut row = [0u32; 8];
            for (letter, entry) in row[..letters].iter_mut().enumerate() {
                let image = step(&element, letter);
                *entry = *number.entry(image).or_insert_with(|| {
                    queue.push(image);
                    distance.push(distance[next.len()] + 1);
                    queue.len() as u32 - 1
                });
            }
            next.push(row);
        }
        for entry in next.iter_mut().flat_map(|row| &mut row[..letters]) {
            *entry |= (distance[*entry as usize] as u32) << 24;
        }
        // On fewer than five strands the action determines the exponent sum modulo 3.
        let Some(&start) = number.get(&(identity, 0)) else {
            return Err(Error::BadSearch(format!(
                "on {strands} strands every word that acts trivially on 3-colourings has an exponent sum divisible by 3"
            )));
        };
        Ok(ThreeMoves { next, start })
    }

    pub(crate) fn element(entry: u32) -> u32 {
        entry & 0xff_ffff
    }

    pub(crate) fn distance(entry: u32) -> usize {
        (entry >> 24) as usize
    }

    /// The number of elements of the finite group.
    #[cfg(test)]
    fn order(&self) -> usize {
        self.next.len()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The finite groups of Coxeter have 24, 648 and 155520 elements.
    #[test]
    fn orders_of_the_finite_groups() {
        for (strands, order) in [(2, 3), (3, 24), (4, 648), (5, 155520)] {
            assert_eq!(
                ThreeMoves::new(strands, Class::Trivial).unwrap().order(),
                order
            );
            assert_eq!(ThreeMoves::new(strands, Class::Chen).is_ok(), strands == 5);
        }
    }

    /// The word (1 2 3 4)^10 acts trivially, and its exponent sum 40 is not divisible by 3.
    #[test]
    fn the_word_of_chens_link_is_in_its_class() {
        for (class, inside) in [(Class::Chen, true), (Class::Trivial, false)] {
            let table = ThreeMoves::new(5, class).unwrap();
            let mut entry = table.start;
            for letter in [0, 2, 4, 6].repeat(10) {
                entry = table.next[ThreeMoves::element(entry) as usize][letter];
            }
            assert_eq!(ThreeMoves::distance(entry) == 0, inside);
        }
    }
}
