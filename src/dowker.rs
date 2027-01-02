//! Reading Dowker-Thistlethwaite codes.
//!
//! Such a code says which crossings a walk along the knot meets, and where the walk is on the upper
//! strand. It does not say from which side the other strand comes at a crossing. This has to be
//! worked out from the fact that the diagram lies in the plane.

use crate::braid::parse_numbers;
use crate::diagram::{Diagram, MAX_CROSSINGS};
use crate::error::Error;

/// Up to this number of crossings the scratch memory has a fixed size, which saves time.
const SMALL: usize = 32;

/// The largest number of crossings that can be written with the letters a to z.
const LETTERS: usize = 26;

fn bad(text: &str) -> Error {
    Error::BadDiagram(text.into())
}

impl Diagram {
    /// Read the Dowker-Thistlethwaite code of a knot, a list of even numbers.
    ///
    /// Walk along the knot and number the passes through crossings 1, 2, 3, ... Every crossing then
    /// gets one odd and one even number. The code lists the even numbers that belong to 1, 3, 5, ...,
    /// and an even number has a minus sign when that pass is on the upper strand. The code of an
    /// alternating diagram therefore has no minus sign, or only minus signs.
    ///
    /// **Mirror images.** The code of a knot is also a code of its mirror image, so it cannot say
    /// which of the two is meant. This function always returns the diagram in which the crossing
    /// with the number 1 is left-handed (negative), which is also the choice of Regina 7.4. The
    /// knot that the author of a table had in mind can be the mirror image of this one, whose
    /// polynomial has t replaced by 1/t. Properties that a knot shares with its mirror image are
    /// not affected, for example whether V is 1 modulo m.
    ///
    /// Returns [`Error::BadDiagram`]
    /// - when the list is empty or does not hold each of the numbers 2, 4, ..., 2n once, up to sign,
    /// - when no diagram in the plane has this code,
    /// - when the diagram is a connected sum of two diagrams with crossings. The code then does not
    ///   determine the knot, not even up to its mirror image. This includes every diagram of two or
    ///   more crossings with a crossing that can be removed by turning over a part of the diagram.
    ///
    /// Returns [`Error::TooLarge`] for more than [`MAX_CROSSINGS`] crossings.
    ///
    /// ```
    /// use jones_polynomial::{Diagram, Engine};
    /// let trefoil = Diagram::from_dt(&[4, 6, 2])?;
    /// assert_eq!(Engine::new().jones(&trefoil)?.to_string(), "-t^-4 + t^-3 + t^-1");
    /// # Ok::<(), jones_polynomial::Error>(())
    /// ```
    pub fn from_dt(code: &[i32]) -> Result<Diagram, Error> {
        let n = code.len();
        if n == 0 {
            return Err(bad(
                "a Dowker-Thistlethwaite code needs at least one crossing",
            ));
        }
        if n > MAX_CROSSINGS {
            return Err(Error::TooLarge(format!(
                "a diagram may have at most {MAX_CROSSINGS} crossings, not {n}"
            )));
        }
        if n <= SMALL {
            read(
                code,
                &mut [NONE; 2 * SMALL],
                &mut [Side::Unknown; SMALL],
                &mut [0; SMALL],
                &mut [false; 2 * SMALL],
            )
        } else {
            read(
                code,
                &mut vec![NONE; 2 * n],
                &mut vec![Side::Unknown; n],
                &mut vec![0; n],
                &mut vec![false; 2 * n],
            )
        }
    }

    /// Read the Dowker-Thistlethwaite code of a knot from text. See [`Diagram::from_dt`] for the
    /// meaning of the code and for the mirror image that is returned.
    ///
    /// Three forms are accepted:
    /// - the numbers, for example `4 6 2` or `[4, 6, 2]`;
    /// - one letter for each number, for example `bca`: the letters a, b, c, ... stand for 2, 4, 6, ...,
    ///   and the capital letters A, B, C, ... for -2, -4, -6, ... Regina and Burton's census use this;
    /// - the same letters after three more letters, for example `cacbca`. These stand for the number of
    ///   crossings, the number of components, which has to be `a` for 1, and the number of crossings
    ///   of this component. SnapPy and the tables of M. Thistlethwaite use this.
    ///
    /// The two forms with letters cannot be confused: with the three letters in front, the first and
    /// the third letter are equal, and without them no letter occurs twice. They can describe at most
    /// 26 crossings.
    ///
    /// Returns [`Error::BadDiagram`] for any other text, and the errors of [`Diagram::from_dt`].
    pub fn from_dt_text(text: &str) -> Result<Diagram, Error> {
        let text = text.trim();
        let letters = text.as_bytes();
        if !letters.first().is_some_and(u8::is_ascii_alphabetic) {
            let numbers: Vec<i32> = parse_numbers(text, "").map_err(Error::BadDiagram)?;
            return Diagram::from_dt(&numbers);
        }
        let body = if letters.len() > 3 && letters[0] == letters[2] {
            let crossings = letters.len() - 3;
            if letters[1] != b'a' {
                return Err(bad(
                    "only codes of knots can be read, so the second letter has to be `a`",
                ));
            }
            if letters[0] as usize != b'a' as usize + crossings - 1 {
                return Err(bad(
                    "the first letter does not fit the number of letters that follow",
                ));
            }
            &letters[3..]
        } else {
            letters
        };
        if body.len() > LETTERS {
            return Err(bad("a code of letters has at most 26 crossings"));
        }
        let mut code = [0; LETTERS];
        for (number, &letter) in code.iter_mut().zip(body) {
            *number = match letter {
                b'a'..=b'z' => 2 * (letter - b'a' + 1) as i32,
                b'A'..=b'Z' => -2 * (letter - b'A' + 1) as i32,
                _ => {
                    return Err(bad(
                        "a Dowker-Thistlethwaite code of letters may hold no other characters",
                    ))
                }
            };
        }
        Diagram::from_dt(&code[..body.len()])
    }
}

/// Marks a step whose crossing is not known yet.
const NONE: u16 = u16::MAX;

/// On which side of the strand of the earlier step the strand of the later step leaves a crossing.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Side {
    Unknown,
    Left,
    Right,
}

impl Side {
    fn opposite(self) -> Side {
        match self {
            Side::Left => Side::Right,
            Side::Right => Side::Left,
            Side::Unknown => Side::Unknown,
        }
    }
}

/// Do the work of [`Diagram::from_dt`]. The other arguments are scratch memory with at least 2n, n, n
/// and 2n entries, filled with `NONE`, `Side::Unknown`, 0 and `false`.
///
/// Step s, counted from 0, is the pass with the number s + 1, and crossing k is the one with the odd
/// number 2k + 1.
fn read(
    code: &[i32],
    partner: &mut [u16],
    sides: &mut [Side],
    waiting: &mut [u16],
    flipped: &mut [bool],
) -> Result<Diagram, Error> {
    let n = code.len();
    let steps = 2 * n;
    for (k, &number) in code.iter().enumerate() {
        let size = number.unsigned_abs() as usize;
        if size == 0 || size % 2 == 1 || size > steps || partner[size - 1] != NONE {
            return Err(bad(
                "a Dowker-Thistlethwaite code has to hold each of the numbers 2, 4, ..., 2n once, up to sign",
            ));
        }
        partner[size - 1] = 2 * k as u16;
        partner[2 * k] = size as u16 - 1;
    }
    // By the choice of the mirror image the crossing of step 0 is left-handed.
    sides[0] = if code[0] > 0 { Side::Right } else { Side::Left };
    find_sides(&partner[..steps], sides, waiting, flipped)?;
    Diagram::from_walk(n, |k| {
        let (odd, even) = (2 * k as u16, partner[2 * k]);
        let (lower, upper) = if code[k] > 0 {
            (even, odd)
        } else {
            (odd, even)
        };
        // A crossing is right-handed when the lower strand leaves it on the left of the upper one.
        let later_on_the_left = sides[k] == Side::Left;
        (lower, upper, later_on_the_left == (upper < lower))
    })
}

/// Work out the sides of all crossings from the side of crossing 0.
///
/// Take a crossing c that is passed at the steps i < j. Cut the knot open at c and join the ends the
/// other way, so that the directions are kept. This gives two closed curves: the loop L with the steps
/// between i and j, and the rest R with the other steps. Colour the regions of the plane black and
/// white so that the colour changes exactly when a walk crosses L. Two rules follow.
/// - Along L, the region on the left changes its colour exactly when L crosses itself.
/// - Along R, the region in which the walk is changes its colour exactly when R crosses L.
///
/// So where R crosses L, counting the earlier crossings of both kinds tells whether R comes from the
/// left or from the right of L. The count starts at c itself: R leaves c on the left of L exactly when
/// the later strand leaves c on the left of the earlier one. This gives the sides of all crossings
/// that are passed once by L and once by R, and the same is then done from each of them.
///
/// For a diagram in the plane the sides found are therefore right. For a code without such a diagram
/// they have no meaning, and the check of Euler's formula in `Diagram::from_walk` refuses it.
///
/// Crossings that are never reached exist exactly when a part of the walk, neither empty nor the
/// whole, meets only crossings that it passes twice. That part can be turned over without a change
/// of the code, so the code does not determine the knot.
fn find_sides(
    partner: &[u16],
    sides: &mut [Side],
    waiting: &mut [u16],
    flipped: &mut [bool],
) -> Result<(), Error> {
    let steps = partner.len();
    let n = steps / 2;
    // The first `found` entries of `waiting` are the crossings with a known side.
    waiting[0] = 0;
    let (mut found, mut next) = (1, 0);
    while found < n {
        if next == found {
            return Err(bad(
                "this code does not determine a knot up to its mirror image: its diagram is a connected sum or has a crossing that can be removed",
            ));
        }
        let c = waiting[next] as usize;
        next += 1;
        let one = 2 * c;
        let other = partner[one] as usize;
        let (i, j) = (one.min(other), one.max(other));
        let in_loop = |step: usize| i < step && step < j;
        // flipped[s] tells whether L has crossed itself an odd number of times between i and s.
        let mut odd = false;
        for step in i + 1..j {
            flipped[step] = odd;
            odd ^= in_loop(partner[step] as usize);
        }
        // Now `odd` tells whether R has crossed L an odd number of times since it left c.
        odd = false;
        for step in (j + 1..steps).chain(0..i) {
            let on_loop = partner[step] as usize;
            if !in_loop(on_loop) {
                continue;
            }
            let even_step = if step % 2 == 0 { step } else { on_loop };
            let x = even_step / 2;
            if sides[x] == Side::Unknown {
                // If all counts are even and the later strand leaves c on the left, then R comes from the
                // left of L at x and leaves on the right. When R has the earlier step at x, the
                // question at x is asked the other way round, which exchanges left and right.
                let same = odd ^ flipped[on_loop] ^ (step < i);
                sides[x] = if same { sides[c] } else { sides[c].opposite() };
                waiting[found] = x as u16;
                found += 1;
            }
            odd = !odd;
        }
    }
    Ok(())
}
