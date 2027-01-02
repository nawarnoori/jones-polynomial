use crate::braid::{check_word, parse_numbers};
use crate::error::Error;

/// The largest number of crossings of a diagram.
pub const MAX_CROSSINGS: usize = 2000;

/// The diagram of an oriented link in the plane.
///
/// A diagram is made with [`Diagram::from_pd`], [`Diagram::from_pd_text`],
/// [`Diagram::from_signature`], [`Diagram::from_dt`], [`Diagram::from_dt_text`] or
/// [`Diagram::from_braid`]. Each of them checks its input, so a value
/// of this type always describes a link.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Diagram {
    crossings: Vec<[u16; 4]>,
    signs: Vec<i8>,
    free_circles: usize,
    components: usize,
}

/// The value of one character of a knot signature: a-z, A-Z, 0-9, + and - stand for 0 to 63.
fn character_value(character: u8) -> Option<usize> {
    match character {
        b'a'..=b'z' => Some((character - b'a') as usize),
        b'A'..=b'Z' => Some((character - b'A') as usize + 26),
        b'0'..=b'9' => Some((character - b'0') as usize + 52),
        b'+' => Some(62),
        b'-' => Some(63),
        _ => None,
    }
}

impl Diagram {
    /// The crossings. Each lists its four arcs anticlockwise, starting with the arc that arrives on the
    /// lower strand. With n crossings the arcs have the numbers 0 to 2n - 1, and each occurs twice.
    pub fn crossings(&self) -> &[[u16; 4]] {
        &self.crossings
    }

    /// The signs of the crossings, in the same order: 1 for a right-handed (positive) crossing and -1
    /// for a left-handed (negative) one.
    ///
    /// A planar diagram code does not say in which direction a component runs that lies above
    /// everything it meets. For such a component the direction is a guess, and so are the signs of
    /// its crossings. The writhe and the Jones polynomial do not depend on the guess.
    pub fn signs(&self) -> &[i8] {
        &self.signs
    }

    /// The number of components that pass through no crossing.
    pub fn free_circles(&self) -> usize {
        self.free_circles
    }

    /// The number of components of the link, including those that pass through no crossing.
    pub fn components(&self) -> usize {
        self.components
    }

    /// The writhe, which is the sum of the signs of the crossings.
    pub fn writhe(&self) -> i32 {
        self.signs.iter().map(|&s| s as i32).sum()
    }

    /// Read a knot signature, the compact text code that Regina and Burton's census of knots use.
    ///
    /// Knots with at most 63 crossings can be written in this way. The signature `a` is the unknot
    /// without crossings. Returns [`Error::BadDiagram`] when the text is not such a signature or does
    /// not describe a diagram in the plane.
    pub fn from_signature(signature: &str) -> Result<Diagram, Error> {
        // The signature holds the number of crossings n, then the crossing met at each of the 2n
        // steps of a walk along the knot, then one bit for each step that says whether the walk is on
        // the upper strand there, then one bit for each step that says whether that crossing is
        // right-handed. Each character carries six bits, lowest first.
        let bad = || Error::BadDiagram(format!("`{signature}` is not a knot signature"));
        if signature == "a" {
            return Ok(Diagram {
                crossings: Vec::new(),
                signs: Vec::new(),
                free_circles: 1,
                components: 1,
            });
        }
        let mut values = [0u8; 256];
        let length = signature.len();
        if length == 0 || length > values.len() {
            return Err(bad());
        }
        for (value, character) in values.iter_mut().zip(signature.bytes()) {
            *value = character_value(character).ok_or_else(bad)? as u8;
        }
        let n = values[0] as usize;
        let steps = 2 * n;
        let bit_characters = steps.div_ceil(6);
        if n == 0 || n > 63 || length != 1 + steps + 2 * bit_characters {
            return Err(bad());
        }
        let bit = |array: usize, step: usize| {
            (values[1 + steps + array * bit_characters + step / 6] >> (step % 6)) & 1 == 1
        };
        // The step at which each crossing is passed on the lower and on the upper strand.
        const UNSEEN: u16 = u16::MAX;
        let mut step_of = [[UNSEEN; 2]; 64];
        for step in 0..steps {
            let crossing = values[1 + step] as usize;
            if crossing >= n {
                return Err(bad());
            }
            let slot = &mut step_of[crossing][bit(0, step) as usize];
            if *slot != UNSEEN {
                return Err(bad());
            }
            *slot = step as u16;
        }
        for &[lower, upper] in &step_of[..n] {
            if upper == UNSEEN
                || lower == UNSEEN
                || bit(1, upper as usize) != bit(1, lower as usize)
            {
                return Err(bad());
            }
        }
        Diagram::from_walk(n, |c| {
            let [lower, upper] = step_of[c];
            (lower, upper, bit(1, upper as usize))
        })
    }

    /// Build the diagram of a knot with n crossings from a walk along it in 2n steps, each of which
    /// passes a crossing. For every crossing, `passes` gives the step on the lower strand, the step on
    /// the upper strand, and whether the crossing is right-handed. The caller makes sure that every
    /// step from 0 to 2n - 1 is given once. Returns an error when the diagram does not fit in the plane.
    pub(crate) fn from_walk(
        n: usize,
        passes: impl Fn(usize) -> (u16, u16, bool),
    ) -> Result<Diagram, Error> {
        // Arc k runs from step k to step k + 1, so the walk arrives at step k on arc k - 1.
        let arriving = |step: u16| {
            if step == 0 {
                2 * n as u16 - 1
            } else {
                step - 1
            }
        };
        let mut crossings = Vec::with_capacity(n);
        let mut signs = Vec::with_capacity(n);
        for c in 0..n {
            let (lower, upper, right_handed) = passes(c);
            let (second, fourth) = if right_handed {
                (upper, arriving(upper))
            } else {
                (arriving(upper), upper)
            };
            crossings.push([arriving(lower), second, lower, fourth]);
            signs.push(if right_handed { 1 } else { -1 });
        }
        // The diagram of a knot is connected.
        check_planar(&crossings, 1)?;
        Ok(Diagram {
            crossings,
            signs,
            free_circles: 0,
            components: 1,
        })
    }

    /// Read a planar diagram code. It has four arc numbers for every crossing, anticlockwise, starting
    /// with the arc that arrives on the lower strand. KnotTheory, KnotInfo, Regina and SageMath use
    /// the same convention. A code that lists the arcs clockwise gives the mirror image.
    ///
    /// Any whole numbers can be used as names of arcs, as long as each occurs exactly twice. A
    /// component without crossings cannot be written in such a code.
    ///
    /// Returns [`Error::BadDiagram`] when there is no crossing, when an arc number does not occur
    /// exactly twice, when the directions of the strands contradict each other, or when the
    /// code cannot be drawn in the plane without further crossings. Returns [`Error::TooLarge`]
    /// for more than [`MAX_CROSSINGS`] crossings.
    pub fn from_pd(code: &[[u32; 4]]) -> Result<Diagram, Error> {
        // The directions of the strands are worked out from the lower strands. A component that runs
        // above everything it meets gets its direction from the numbering: arcs are taken to be
        // numbered upwards along it. The choice does not change the polynomial: such a component can
        // be lifted off, so its linking numbers with the others are 0 and its crossings add 0 to the
        // writhe in both directions.
        let n = code.len();
        if n == 0 {
            return Err(Error::BadDiagram(
                "a planar diagram code needs at least one crossing".into(),
            ));
        }
        if n > MAX_CROSSINGS {
            return Err(Error::TooLarge(format!(
                "a diagram may have at most {MAX_CROSSINGS} crossings, not {n}"
            )));
        }
        // Give the arcs the numbers 0, 1, 2, ... in increasing order of their old numbers.
        let mut names: Vec<u32> = code.iter().flatten().copied().collect();
        names.sort_unstable();
        if names
            .chunks(2)
            .any(|pair| pair.len() < 2 || pair[0] != pair[1])
            || names.windows(3).any(|three| three[0] == three[2])
        {
            return Err(Error::BadDiagram(
                "every arc number has to occur exactly twice".into(),
            ));
        }
        names.dedup();
        let crossings: Vec<[u16; 4]> = code
            .iter()
            .map(|c| c.map(|arc| names.binary_search(&arc).unwrap() as u16))
            .collect();
        let mut ends: Vec<Vec<(usize, usize)>> = vec![Vec::new(); 2 * n];
        for (c, crossing) in crossings.iter().enumerate() {
            for (place, &arc) in crossing.iter().enumerate() {
                ends[arc as usize].push((c, place));
            }
        }
        let other_end = |c: usize, place: usize| {
            let pair = &ends[crossings[c][place] as usize];
            if pair[0] == (c, place) {
                pair[1]
            } else {
                pair[0]
            }
        };
        check_planar(&crossings, count_pieces(&crossings))?;
        // arrives[c][place]: does the strand arrive at the crossing on the arc in this place?
        let mut arrives: Vec<[Option<bool>; 4]> = vec![[Some(true), None, Some(false), None]; n];
        let mut waiting: Vec<(usize, usize)> = (0..n).flat_map(|c| [(c, 0), (c, 2)]).collect();
        let mut next_unknown = 0;
        loop {
            while let Some((c, place)) = waiting.pop() {
                let here = arrives[c][place].unwrap();
                let (c2, place2) = other_end(c, place);
                match arrives[c2][place2] {
                    Some(there) if there == here => {
                        return Err(Error::BadDiagram(
                            "the directions of the strands contradict each other".into(),
                        ))
                    }
                    Some(_) => {}
                    None => {
                        arrives[c2][place2] = Some(!here);
                        arrives[c2][place2 ^ 2] = Some(here);
                        waiting.push((c2, place2 ^ 2));
                    }
                }
            }
            while next_unknown < n && arrives[next_unknown][1].is_some() {
                next_unknown += 1;
            }
            if next_unknown == n {
                break;
            }
            let (second, fourth) = (crossings[next_unknown][1], crossings[next_unknown][3]);
            // Along a strand the number goes up by one, except where the numbering starts again.
            let upwards = second.abs_diff(fourth) == 1;
            arrives[next_unknown][1] = Some((second < fourth) == upwards);
            arrives[next_unknown][3] = Some((second < fourth) != upwards);
            waiting.extend([(next_unknown, 1), (next_unknown, 3)]);
        }
        let signs = arrives
            .iter()
            .map(|a| if a[3] == Some(true) { 1 } else { -1 })
            .collect();
        let components = count_components(&crossings);
        Ok(Diagram {
            crossings,
            signs,
            free_circles: 0,
            components,
        })
    }

    /// Read a planar diagram code from text, for example `X[1,4,2,5] X[3,6,4,1] X[5,2,6,3]`,
    /// `[[1,4,2,5],[3,6,4,1],[5,2,6,3]]` or the plain numbers. The numbers are taken in order, four for
    /// each crossing.
    ///
    /// Only digits, white space, commas, semicolons, brackets and the letters P, D and X may occur.
    /// Returns [`Error::BadDiagram`] for any other character, when the number of numbers is not a
    /// multiple of four, and in the cases listed at [`Diagram::from_pd`].
    pub fn from_pd_text(text: &str) -> Result<Diagram, Error> {
        let numbers: Vec<u32> = parse_numbers(text, "PDX").map_err(Error::BadDiagram)?;
        if numbers.is_empty() || !numbers.len().is_multiple_of(4) {
            return Err(Error::BadDiagram(
                "a planar diagram code needs four numbers for every crossing".into(),
            ));
        }
        Diagram::from_pd(
            &numbers
                .chunks(4)
                .map(|c| [c[0], c[1], c[2], c[3]])
                .collect::<Vec<_>>(),
        )
    }

    /// The closure of a braid word, in which i stands for the i-th generator and -i for its inverse.
    /// The crossing of a positive letter is right-handed. An empty word gives a trivial link with one
    /// component for each strand.
    ///
    /// Returns [`Error::BadBraid`] when there is no strand or when a letter is 0 or does not belong to
    /// the braid group on this number of strands. Returns [`Error::TooLarge`] for more than
    /// [`MAX_CROSSINGS`] letters or strands.
    pub fn from_braid(strands: usize, word: &[i32]) -> Result<Diagram, Error> {
        check_word(strands, word)?;
        if word.len() > MAX_CROSSINGS {
            return Err(Error::TooLarge(format!(
                "a diagram may have at most {MAX_CROSSINGS} crossings"
            )));
        }
        // All strands run upwards. A positive crossing has its lower strand going from the bottom
        // right to the top left.
        let mut current: Vec<u16> = (0..strands as u16).collect();
        let mut next = strands as u16;
        let mut crossings = Vec::with_capacity(word.len());
        for &letter in word {
            let i = letter.unsigned_abs() as usize - 1;
            let (bottom_left, bottom_right, top_left, top_right) =
                (current[i], current[i + 1], next, next + 1);
            next += 2;
            crossings.push(if letter > 0 {
                [bottom_right, top_right, top_left, bottom_left]
            } else {
                [bottom_left, bottom_right, top_right, top_left]
            });
            current[i] = top_left;
            current[i + 1] = top_right;
        }
        // Close the braid: the arc that ends on top in place i is the arc that starts there.
        let mut free_circles = 0;
        for (i, &top) in current.iter().enumerate() {
            if top == i as u16 {
                free_circles += 1;
                continue;
            }
            for arc in crossings.iter_mut().flatten() {
                if *arc == top {
                    *arc = i as u16;
                }
            }
        }
        // Renumber so that the arc numbers are 0 to 2n - 1.
        let mut used: Vec<u16> = crossings.iter().flatten().copied().collect();
        used.sort_unstable();
        used.dedup();
        for arc in crossings.iter_mut().flatten() {
            *arc = used.binary_search(arc).unwrap() as u16;
        }
        let signs = word
            .iter()
            .map(|&letter| if letter > 0 { 1 } else { -1 })
            .collect();
        let components = count_components(&crossings) + free_circles;
        Ok(Diagram {
            crossings,
            signs,
            free_circles,
            components,
        })
    }

    /// The mirror image: at every crossing the upper and the lower strand are exchanged.
    pub fn mirror(&self) -> Diagram {
        let exchange = |(&[a, b, c, d], &sign): (&[u16; 4], &i8)| {
            if sign > 0 {
                [d, a, b, c]
            } else {
                [b, c, d, a]
            }
        };
        Diagram {
            crossings: self
                .crossings
                .iter()
                .zip(&self.signs)
                .map(exchange)
                .collect(),
            signs: self.signs.iter().map(|s| -s).collect(),
            ..*self
        }
    }

    /// The circles that appear when every crossing is opened in one and the same way. With `first`
    /// true, places 0 and 3 are joined and places 1 and 2; otherwise 0 and 1, and 2 and 3.
    pub(crate) fn state_circles(&self, first: bool) -> usize {
        let partner = if first { [3, 2, 1, 0] } else { [1, 0, 3, 2] };
        count_cycles(&self.crossings, partner)
    }
}

/// Check that the crossings can be drawn in the plane with the arcs in the given order around each of
/// them. Without this check, the method of `contract.rs` would give a wrong polynomial for a code
/// that needs further crossings, because it relies on properties of curves in the plane. `pieces` is the
/// number of connected pieces.
fn check_planar(crossings: &[[u16; 4]], pieces: usize) -> Result<(), Error> {
    // By Euler's formula a piece with k crossings and 2k arcs has k + 2 regions in the plane, and fewer
    // on any other surface.
    let n = crossings.len();
    let regions = if n <= 64 {
        count_regions(crossings, &mut [0; 256], &mut [0; 256])
    } else {
        count_regions(crossings, &mut vec![0; 4 * n], &mut vec![0; 4 * n])
    };
    if regions == n + 2 * pieces {
        Ok(())
    } else {
        Err(Error::BadDiagram(
            "the code cannot be drawn in the plane without further crossings".into(),
        ))
    }
}

/// Count the regions into which a diagram divides the surface on which it can be drawn. Both lists
/// are scratch memory with four zeros for every crossing.
fn count_regions(crossings: &[[u16; 4]], first_end: &mut [u16], next: &mut [u16]) -> usize {
    // An end of an arc has the number 4 * crossing + place. The entry next[end] is the end that is met
    // after it on a walk around a region: along the arc, and then the next arc at the crossing.
    let turn = |end: u16| end / 4 * 4 + (end + 1) % 4;
    for (end, &arc) in crossings.as_flattened().iter().enumerate() {
        let end = end as u16;
        let first = &mut first_end[arc as usize];
        if *first == 0 {
            // One more than the number, so that 0 can mean that the arc was not met before.
            *first = end + 1;
        } else {
            next[end as usize] = turn(*first - 1);
            next[*first as usize - 1] = turn(end);
        }
    }
    const DONE: u16 = u16::MAX;
    let mut regions = 0;
    for start in 0..4 * crossings.len() {
        regions += (next[start] != DONE) as usize;
        let mut end = start;
        while next[end] != DONE {
            end = std::mem::replace(&mut next[end], DONE) as usize;
        }
    }
    regions
}

/// Count the connected pieces of a diagram.
fn count_pieces(crossings: &[[u16; 4]]) -> usize {
    let mut meets = vec![Vec::new(); 2 * crossings.len()];
    for (c, crossing) in crossings.iter().enumerate() {
        for &arc in crossing {
            meets[arc as usize].push(c);
        }
    }
    let mut reached = vec![false; crossings.len()];
    let mut waiting = Vec::new();
    let mut pieces = 0;
    for start in 0..crossings.len() {
        if reached[start] {
            continue;
        }
        pieces += 1;
        reached[start] = true;
        waiting.push(start);
        while let Some(c) = waiting.pop() {
            for &next in crossings[c].iter().flat_map(|&arc| &meets[arc as usize]) {
                if !reached[next] {
                    reached[next] = true;
                    waiting.push(next);
                }
            }
        }
    }
    pieces
}

fn count_components(crossings: &[[u16; 4]]) -> usize {
    count_cycles(crossings, [2, 3, 0, 1])
}

/// Join the arcs in place p and place partner[p] at every crossing and count the closed curves.
fn count_cycles(crossings: &[[u16; 4]], partner: [usize; 4]) -> usize {
    // ends[arc] holds the two places where the arc ends, as 4 * crossing + place.
    const UNSEEN: u32 = u32::MAX;
    let mut small = [[UNSEEN; 2]; 128];
    let mut large;
    let ends: &mut [[u32; 2]] = if crossings.len() <= 64 {
        &mut small
    } else {
        large = vec![[UNSEEN; 2]; 2 * crossings.len()];
        &mut large
    };
    for (c, crossing) in crossings.iter().enumerate() {
        for (place, &arc) in crossing.iter().enumerate() {
            let pair = &mut ends[arc as usize];
            pair[(pair[0] != UNSEEN) as usize] = (4 * c + place) as u32;
        }
    }
    let mut circles = 0;
    for start in 0..2 * crossings.len() {
        if ends[start][0] == UNSEEN {
            continue;
        }
        circles += 1;
        let mut arc = start;
        let mut end = ends[arc][0];
        loop {
            let far = if ends[arc][0] == end {
                ends[arc][1]
            } else {
                ends[arc][0]
            };
            ends[arc][0] = UNSEEN;
            let leave = far as usize / 4 * 4 + partner[far as usize % 4];
            arc = crossings[leave / 4][leave % 4] as usize;
            end = leave as u32;
            if ends[arc][0] == UNSEEN {
                break;
            }
        }
    }
    circles
}
