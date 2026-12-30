//! Searches through all braid words of a given length, up to the obvious symmetries.
//!
//! These changes of a word do not change the closure, apart from its direction and mirror image:
//! rotating the word, exchanging neighbouring letters that commute, reading the word backwards,
//! turning the braid over (generator i becomes generator n - i), and the mirror image (every letter
//! becomes its inverse). The search visits only words that can still be the alphabetically smallest
//! among all words obtained in these ways, and leaves out words in which a letter stands next to its
//! inverse. The first conditions are necessary for being the smallest, not sufficient. So every class
//! in which no word has a letter next to its inverse is visited at least once, and some are visited
//! more than once. The other classes may be missed: they have the closure of a word that is two
//! letters shorter. To cover all closed braids up to a length, search the shorter lengths as well.
//!
//! ```
//! use jones_polynomial::search::{Coefficients, Search};
//!
//! // Among the closed braids on 3 strands with 4 letters, find the knots whose polynomial has 5 terms.
//! let search = Search::new(3, 4)?;
//! let mut found = Vec::new();
//! search.run(Coefficients::Integers, 0, |leaf| {
//!     if leaf.terms() == 5 {
//!         found.push((leaf.word(), leaf.jones().to_string()));
//!     }
//! })?;
//! assert_eq!(found, [(vec![1, -2, 1, -2], "t^-2 - t^-1 + 1 - t + t^2".to_string())]);
//! # Ok::<(), jones_polynomial::Error>(())
//! ```

// Letters are numbered 0, 1, 2, 3, ... for the braid letters 1, -1, 2, -2, ...

use crate::braid::{TemperleyLieb, MARGIN};
use crate::contract::{coefficient_bits, with_width};
use crate::error::{check_modulus, grow, Error};
use crate::laurent::Jones;
use crate::ring::{Exact128, Exact64, Mod32, Mod8, Ring};
use crate::three_moves::ThreeMoves;

pub use crate::three_moves::Class;

/// The largest number of letters of the words of a search.
pub const MAX_LENGTH: usize = 64;

/// The kind of coefficients that a search computes with.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Coefficients {
    /// Whole numbers without any reduction.
    Integers,
    /// Remainders modulo a number from 2 to 2^31. This is quicker, most of all up to 128.
    Modulo(u32),
}

/// A search through the braid words with a fixed number of strands and letters.
///
/// A new search visits only words whose closure is a knot, has no restriction to a class, and has one
/// part. A search can be shared between threads, which then work on different parts.
pub struct Search {
    algebra: TemperleyLieb,
    length: usize,
    knots_only: bool,
    class: Option<ThreeMoves>,
    parts: usize,
}

/// How many words a part of a search has seen.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Counts {
    /// The number of words that satisfy the conditions on words. It includes words whose closure is
    /// not a knot, even when only knots are visited.
    pub words: u64,
    /// The number of visited words. For each of them the polynomial was computed.
    pub visited: u64,
}

/// What a visited word can be asked, whatever the kind of its coefficients.
trait LeafData {
    fn word(&self) -> Vec<i32>;
    fn jones(&self) -> Jones;
    fn terms(&self) -> usize;
    fn span(&self) -> usize;
}

/// A visited braid word with the Jones polynomial of its closure.
pub struct Leaf<'a>(&'a dyn LeafData);

impl Leaf<'_> {
    /// The braid word.
    pub fn word(&self) -> Vec<i32> {
        self.0.word()
    }

    /// The Jones polynomial of the closure. In a search modulo m the coefficients are remainders from
    /// 0 to m - 1.
    pub fn jones(&self) -> Jones {
        self.0.jones()
    }

    /// The number of coefficients of the polynomial that are not zero. This is quicker than building
    /// the polynomial with [`Leaf::jones`].
    pub fn terms(&self) -> usize {
        self.0.terms()
    }

    /// The highest power of t minus the lowest power. This is quicker than building the polynomial with
    /// [`Leaf::jones`].
    pub fn span(&self) -> usize {
        self.0.span()
    }
}

/// A visited word with its polynomial, in the form in which the search holds it.
struct Cells<'a, R: Ring> {
    ring: R,
    algebra: &'a TemperleyLieb,
    letters: &'a [u8],
    cells: &'a [R::E],
    offset: usize,
    writhe: i32,
}

impl<R: Ring> LeafData for Cells<'_, R> {
    fn word(&self) -> Vec<i32> {
        self.letters
            .iter()
            .map(|&l| {
                if l % 2 == 0 {
                    l as i32 / 2 + 1
                } else {
                    -(l as i32 / 2) - 1
                }
            })
            .collect()
    }

    fn jones(&self) -> Jones {
        self.algebra
            .finish(self.ring, self.cells, self.offset, self.writhe)
    }

    fn terms(&self) -> usize {
        self.cells
            .iter()
            .map(|&c| (c != R::E::default()) as usize)
            .sum()
    }

    fn span(&self) -> usize {
        let used = |c: &R::E| *c != R::E::default();
        match (
            self.cells.iter().position(used),
            self.cells.iter().rposition(used),
        ) {
            (Some(first), Some(last)) => last - first,
            _ => 0,
        }
    }
}

/// The ways to read a letter: as its mirror image, with the braid turned over, both, and plainly.
/// Reading forwards uses only the first three, because plain rotations are dealt with separately.
const READINGS: usize = 4;
const FORWARD: u8 = 0b0111;

struct Walk<'a, 'v, R: Ring, const W: usize> {
    search: &'a Search,
    ring: R,
    visit: &'v mut dyn FnMut(&Leaf<'_>),
    part: usize,
    depth: usize,
    prefixes: usize,
    counts: Counts,
    letters: Vec<u8>,
    writhe: Vec<i32>,
    /// Where each strand has gone, after every prefix.
    places: Vec<[u8; 16]>,
    element: Vec<u32>,
    /// Bit j says that the reading that starts with letter j agrees so far with the word itself.
    ties: Vec<[u64; READINGS]>,
    read_as: [[u8; 32]; READINGS],
    /// Bit r says that reading r turns the letter into letter 0, with which every visited word begins.
    /// In all other readings a word that starts with this letter is larger than the word itself.
    reads_as_first: [u8; 32],
    /// The Temperley-Lieb vectors of the prefixes, up to `valid` letters.
    vectors: Vec<Vec<R::E>>,
    offsets: Vec<usize>,
    valid: usize,
    /// The closures needed for the last letter: entry 0 without it, entry i + 1 after U_i.
    closures: Vec<Vec<R::E>>,
    closure_known: u32,
    work: Vec<R::E>,
    leaf: Vec<R::E>,
}

impl Search {
    /// Prepare a search through all words with this number of strands and letters.
    ///
    /// Returns [`Error::BadSearch`] when there are fewer than 2 strands or when the number of letters is
    /// not from 2 to [`MAX_LENGTH`], and [`Error::TooLarge`] for more than
    /// [`MAX_STRANDS`](crate::MAX_STRANDS) strands. In practice the number of words sets a much lower
    /// limit, because every further letter multiplies it by nearly 2 (strands - 1).
    pub fn new(strands: usize, length: usize) -> Result<Search, Error> {
        if strands < 2 {
            return Err(Error::BadSearch("a search needs at least 2 strands".into()));
        }
        if !(2..=MAX_LENGTH).contains(&length) {
            return Err(Error::BadSearch(format!(
                "the number of letters must be from 2 to {MAX_LENGTH}"
            )));
        }
        Ok(Search {
            algebra: TemperleyLieb::new(strands)?,
            length,
            knots_only: true,
            class: None,
            parts: 1,
        })
    }

    /// Visit all words, not only those whose closure is a knot.
    pub fn all_links(mut self) -> Search {
        self.knots_only = false;
        self
    }

    /// Visit only words of one class of 3-moves.
    ///
    /// Returns [`Error::BadSearch`] when the number of strands is not from 2 to 5, or when there is no
    /// word of this class on this number of strands.
    pub fn class(mut self, class: Class) -> Result<Search, Error> {
        self.class = Some(ThreeMoves::new(self.algebra.strands(), class)?);
        Ok(self)
    }

    /// Cut the search into parts that can be done in any order and on different computers. The parts
    /// are not equally large. The same number of parts always gives the same division.
    ///
    /// Returns [`Error::BadSearch`] when the number of parts is 0.
    pub fn parts(mut self, parts: usize) -> Result<Search, Error> {
        if parts == 0 {
            return Err(Error::BadSearch("a search needs at least one part".into()));
        }
        self.parts = parts;
        Ok(self)
    }

    /// Do one part of the search and call `visit` for every visited word. The parts are numbered from 0.
    ///
    /// Returns [`Error::BadSearch`] when there is no part with this number, [`Error::BadModulus`] when
    /// the modulus is not from 2 to 2^31, and [`Error::TooLarge`] when integer coefficients of words of
    /// this length might not fit into 128 bits or when there is not enough memory.
    pub fn run(
        &self,
        coefficients: Coefficients,
        part: usize,
        mut visit: impl FnMut(&Leaf<'_>),
    ) -> Result<Counts, Error> {
        if part >= self.parts {
            return Err(Error::BadSearch(format!(
                "there is no part {part}: the parts are 0 to {}",
                self.parts - 1
            )));
        }
        match coefficients {
            Coefficients::Integers => match coefficient_bits(self.length, self.algebra.strands()) {
                0..=64 => self.run_ring(Exact64, part, &mut visit),
                65..=128 => self.run_ring(Exact128, part, &mut visit),
                _ => Err(Error::TooLarge(
                    "the words are too long for integer coefficients".into(),
                )),
            },
            Coefficients::Modulo(m) => {
                check_modulus(m)?;
                if m <= Mod8::LARGEST {
                    self.run_ring(Mod8::new(m), part, &mut visit)
                } else {
                    self.run_ring(Mod32::new(m), part, &mut visit)
                }
            }
        }
    }

    fn run_ring<R: Ring>(
        &self,
        ring: R,
        part: usize,
        visit: &mut dyn FnMut(&Leaf<'_>),
    ) -> Result<Counts, Error> {
        let n = self.algebra.strands();
        // A closed braid can be a knot only if length and strands - 1 are both even or both odd.
        if self.knots_only && (self.length + n).is_multiple_of(2) {
            return Ok(Counts::default());
        }
        with_width!(self.length + 3, W => {
            let size = self.algebra.cells::<R, W>();
            let long = W + 2 * MARGIN;
            let zero = R::E::default();
            let mut read_as = [[0u8; 32]; READINGS];
            let mut reads_as_first = [0u8; 32];
            for letter in 0..2 * (n as u8 - 1) {
                let turned = 2 * (n as u8 - 2 - letter / 2) + letter % 2;
                for (row, value) in read_as.iter_mut().zip([letter ^ 1, turned, turned ^ 1, letter]) {
                    row[letter as usize] = value;
                }
                for (r, row) in read_as.iter().enumerate() {
                    reads_as_first[letter as usize] |= ((row[letter as usize] == 0) as u8) << r;
                }
            }
            let mut places = [0u8; 16];
            for (i, place) in places.iter_mut().enumerate() {
                *place = i as u8;
            }
            let mut vectors = vec![Vec::new(); self.length];
            for vector in &mut vectors {
                grow(vector, size)?;
            }
            let mut walk = Walk::<R, W> {
                search: self,
                ring,
                visit,
                part,
                depth: (self.length / 2).min(9),
                prefixes: 0,
                counts: Counts::default(),
                letters: vec![0; self.length + 1],
                writhe: vec![0; self.length + 1],
                places: vec![places; self.length + 1],
                element: vec![self.class.as_ref().map_or(0, |c| c.start); self.length + 1],
                ties: vec![[0; READINGS]; self.length + 1],
                read_as,
                reads_as_first,
                vectors,
                offsets: vec![W / 2; self.length],
                valid: 0,
                closures: vec![vec![zero; long]; n],
                closure_known: 0,
                work: Vec::new(),
                leaf: vec![zero; long],
            };
            walk.vectors[0][W + W / 2] = ring.one();
            walk.extend(1, 1);
            Ok(walk.counts)
        })
    }
}

impl<R: Ring, const W: usize> Walk<'_, '_, R, W> {
    /// Choose letter t. `period` is the length of the longest prefix that is smaller than all its
    /// own rotations; this is the usual way to list words that are the smallest of their rotations.
    fn extend(&mut self, t: usize, period: usize) {
        let lowest = self.letters[t - period];
        // Commuting neighbours stand in increasing order, so the letter belongs to a generator that is
        // at most one place below that of the letter before.
        let first = if t == 1 {
            0
        } else {
            (self.letters[t - 1] / 2).saturating_sub(1) * 2
        };
        for letter in lowest.max(first)..2 * (self.search.algebra.strands() as u8 - 1) {
            if !self.place(t, letter) {
                continue;
            }
            let period = if letter == lowest { period } else { t };
            if t < self.search.length {
                self.extend(t + 1, period);
            } else if t.is_multiple_of(period) {
                self.finish_word();
            }
            // The smallest of the mirror images starts with the letter 1.
            if t == 1 {
                break;
            }
        }
    }

    /// Put a letter in place t. Returns false if no word that begins like this has to be visited.
    #[inline(always)]
    fn place(&mut self, t: usize, letter: u8) -> bool {
        let length = self.search.length;
        if t >= 2 && letter == self.letters[t - 1] ^ 1 {
            return false;
        }
        self.letters[t] = letter;
        if let Some(class) = &self.search.class {
            let entry = class.next[self.element[t - 1] as usize][letter as usize];
            if t + ThreeMoves::distance(entry) > length {
                return false;
            }
            self.element[t] = ThreeMoves::element(entry);
        }
        // Compare the other readings of the word with the word itself, as far as they are known.
        // Forwards: the readings that were equal so far, and the one that starts with this letter.
        let as_first = self.reads_as_first[letter as usize];
        let mut ties = self.ties[t - 1];
        for (r, ties) in ties.iter_mut().enumerate().take(READINGS - 1) {
            let mut open = *ties;
            if open != 0 {
                let read = self.read_as[r][letter as usize];
                while open != 0 {
                    let start = open.trailing_zeros() as usize;
                    open &= open - 1;
                    let own = self.letters[t - start];
                    if read < own {
                        return false;
                    }
                    if read > own {
                        *ties &= !(1 << start);
                    }
                }
            }
            *ties |= ((as_first & FORWARD) as u64 >> r & 1) << (t - 1);
        }
        self.ties[t] = ties;
        // Backwards from this letter, in all four readings.
        let mut readings = as_first;
        while readings != 0 {
            let read_as = &self.read_as[readings.trailing_zeros() as usize];
            readings &= readings - 1;
            for i in 1..t {
                let (read, own) = (read_as[self.letters[t - i] as usize], self.letters[i + 1]);
                if read < own {
                    return false;
                }
                if read > own {
                    break;
                }
            }
        }
        if t == self.depth {
            let mine = self.prefixes % self.search.parts == self.part;
            self.prefixes += 1;
            if !mine {
                return false;
            }
        }
        if t < length {
            self.valid = self.valid.min(t - 1);
        }
        let mut places = self.places[t - 1];
        places.swap(letter as usize / 2, letter as usize / 2 + 1);
        self.places[t] = places;
        self.writhe[t] = self.writhe[t - 1] + if letter % 2 == 0 { 1 } else { -1 };
        true
    }

    fn is_knot(&self) -> bool {
        let places = &self.places[self.search.length];
        let (mut at, mut steps) = (places[0], 1);
        while at != 0 {
            at = places[at as usize & 15];
            steps += 1;
        }
        steps == self.search.algebra.strands()
    }

    fn finish_word(&mut self) {
        let length = self.search.length;
        let last = self.letters[length];
        if last == self.letters[1] ^ 1 {
            return;
        }
        self.counts.words += 1;
        if self.search.knots_only && !self.is_knot() {
            return;
        }
        self.counts.visited += 1;
        let algebra = &self.search.algebra;
        if self.valid < length - 1 {
            for t in self.valid + 1..length {
                self.step_vector(t);
            }
            self.valid = length - 1;
            self.closure_known = 0;
        }
        // The last letter is 1 + t^(+-1/2) U_i, so the closure is a sum of two closures of the word
        // without its last letter. Both are shared by all words with the same beginning.
        let generator = last as usize / 2;
        for which in [0, generator + 1] {
            if self.closure_known >> which & 1 == 0 {
                self.closure_known |= 1 << which;
                algebra.close::<R, W>(
                    self.ring,
                    &self.vectors[length - 1],
                    &algebra.circles[which],
                    &mut self.work,
                    &mut self.closures[which],
                );
            }
        }
        let long = W + 2 * MARGIN;
        let positive = last % 2 == 0;
        let half = !algebra.closed_is_half();
        let shift = match (positive, half) {
            (true, false) | (false, true) => 1,
            (true, true) => 0,
            (false, false) => 2,
        };
        let plain = &self.closures[0][1..long - 1];
        let after = &self.closures[generator + 1][shift..shift + long - 2];
        for ((cell, &x), &y) in self.leaf[1..long - 1].iter_mut().zip(plain).zip(after) {
            *cell = self.ring.add(x, y);
        }
        let leaf = Cells {
            ring: self.ring,
            algebra,
            letters: &self.letters[1..],
            cells: &self.leaf,
            offset: self.offsets[length - 1],
            writhe: self.writhe[length],
        };
        (self.visit)(&Leaf(&leaf));
    }

    /// Compute the vector of the first t letters from that of the first t - 1.
    fn step_vector(&mut self, t: usize) {
        let letter = self.letters[t];
        let (before, rest) = self.vectors.split_at_mut(t);
        let (old, new) = (&before[t - 1], &mut rest[0]);
        // With N negative and P positive letters the powers lie between -N and P. Keep them away
        // from the first and the last cell, and move everything to the middle when they come close.
        let (length, writhe) = (t as i32, self.writhe[t]);
        let (negative, positive) = (
            ((length - writhe) / 2) as usize,
            ((length + writhe) / 2) as usize,
        );
        let offset = self.offsets[t - 1];
        if offset > negative && offset + positive < W - 1 {
            new.copy_from_slice(old);
            self.offsets[t] = offset;
        } else {
            let middle = negative + (W - t) / 2;
            for (from, to) in old
                .as_chunks::<W>()
                .0
                .iter()
                .zip(new.as_chunks_mut::<W>().0)
            {
                to.fill(R::E::default());
                if middle > offset {
                    to[middle - offset..].copy_from_slice(&from[..W - (middle - offset)]);
                } else {
                    to[..W - (offset - middle)].copy_from_slice(&from[offset - middle..]);
                }
            }
            self.offsets[t] = middle;
        }
        self.search
            .algebra
            .apply::<R, W>(self.ring, new, letter as usize / 2, letter % 2 == 0);
    }
}
