//! The Jones polynomial of a link diagram, one crossing at a time.
//!
//! The method is the Kauffman bracket. Every crossing can be opened in two ways; summing over all
//! ways of opening all crossings gives the polynomial. The crossings are handled one after another.
//! After each one the program keeps, for every way in which the strand ends that still wait for
//! their other crossing can be joined up, the total weight of the openings that lead to it.
//!
//! Three things make it fast:
//!
//! 1. The waiting ends are numbered by slots, so a way of joining them fits into one machine word.
//! 2. All powers of A in the weight of one joining leave the same remainder modulo 4. (Opening one
//!    crossing the other way changes the power by 2 and the number of circles by one, and each
//!    circle carries A^2 or A^-2.) So only every fourth power is stored, and a weight takes 32
//!    cells for a diagram with up to 29 crossings.
//! 3. Both openings are divided by the weight of the first one. The first opening then moves
//!    nothing, and the others move the cells by at most one place, so the loops over the cells have
//!    a fixed length and compile to a few vector instructions.

use crate::diagram::Diagram;
use crate::error::{check_modulus, grow, Error};
use crate::laurent::Jones;
use crate::ring::{Exact128, Exact16, Exact32, Exact64, Mod32, Mod8, Ring};

/// How the strand ends are joined up: for every slot the slot at the other end. Unused slots hold 0.
trait Key: Copy + Eq {
    const SLOTS: usize;
    const EMPTY: Self;
    fn get(self, slot: u8) -> u8;
    /// Store a value in a slot that holds 0.
    fn put(self, slot: u8, value: u8) -> Self;
    fn clear(self, slot: u8) -> Self;
    fn hash(self) -> u64;
}

impl Key for u64 {
    const SLOTS: usize = 16;
    const EMPTY: u64 = 0;
    #[inline(always)]
    fn get(self, slot: u8) -> u8 {
        (self >> (4 * slot as u32)) as u8 & 15
    }
    #[inline(always)]
    fn put(self, slot: u8, value: u8) -> u64 {
        self | (value as u64) << (4 * slot as u32)
    }
    #[inline(always)]
    fn clear(self, slot: u8) -> u64 {
        self & !(15 << (4 * slot as u32))
    }
    #[inline(always)]
    fn hash(self) -> u64 {
        let h = self.wrapping_mul(0x9e3779b97f4a7c15);
        h ^ h >> 32
    }
}

impl Key for u128 {
    const SLOTS: usize = 25;
    const EMPTY: u128 = 0;
    #[inline(always)]
    fn get(self, slot: u8) -> u8 {
        (self >> (5 * slot as u32)) as u8 & 31
    }
    #[inline(always)]
    fn put(self, slot: u8, value: u8) -> u128 {
        self | (value as u128) << (5 * slot as u32)
    }
    #[inline(always)]
    fn clear(self, slot: u8) -> u128 {
        self & !(31 << (5 * slot as u32))
    }
    #[inline(always)]
    fn hash(self) -> u64 {
        let h =
            (self as u64 ^ ((self >> 64) as u64).rotate_left(29)).wrapping_mul(0x9e3779b97f4a7c15);
        h ^ h >> 32
    }
}

/// One of the four ends of a crossing at the moment when the crossing is handled.
#[derive(Clone, Copy, Default)]
struct End {
    /// The slot where the end waits, or the slot it will wait in.
    slot: u8,
    /// Whether the arc already has a waiting end.
    open: bool,
    /// For an arc that starts and ends at this crossing: the place of its other end. Otherwise 4.
    kink: u8,
}

struct Plan {
    steps: Vec<[End; 4]>,
    slots: usize,
}

/// A set of crossings, one bit each.
type Set<const L: usize> = [u64; L];

/// Choose an order of the crossings by a simple rule: begin with `start`, and take next one of the
/// crossings with the most arcs already waiting, so that few ends are open at any time.
///
/// Returns the estimated work, or None as soon as it is not below `limit`. `once` holds for every
/// crossing the set of its neighbours, `twice` and `thrice` those joined to it by at least two and
/// at least three arcs. `kinks` counts the arcs from a crossing to itself.
fn greedy<const L: usize>(
    once: &[Set<L>],
    twice: &[Set<L>],
    thrice: &[Set<L>],
    kinks: &[u8],
    start: usize,
    limit: u64,
    order: &mut Vec<u16>,
) -> Option<u64> {
    let n = once.len();
    order.clear();
    let mut left: Set<L> = std::array::from_fn(|w| match n.saturating_sub(64 * w) {
        0 => 0,
        rest if rest >= 64 => u64::MAX,
        rest => (1 << rest) - 1,
    });
    // levels[k] holds the crossings that have at least k + 1 waiting arcs.
    let mut levels: [Set<L>; 4] = [[0; L]; 4];
    let (mut open, mut work) = (0usize, 0u64);
    let (mut c, mut waiting) = (start, 0);
    loop {
        order.push(c as u16);
        left[c / 64] &= !(1 << (c % 64));
        if order.len() == n {
            return Some(work);
        }
        open = open + 4 - 2 * (waiting + kinks[c] as usize);
        work += WORK[(open / 2).min(WORK.len() - 1)];
        if work + WORK[1] * (n - 1 - order.len()) as u64 >= limit {
            return None;
        }
        for more in [&once[c], &twice[c], &thrice[c]] {
            for w in 0..L {
                levels[3][w] |= levels[2][w] & more[w];
                levels[2][w] |= levels[1][w] & more[w];
                levels[1][w] |= levels[0][w] & more[w];
                levels[0][w] |= more[w];
            }
        }
        waiting = 4;
        c = loop {
            let found = (0..L).find_map(|w| {
                let set = left[w]
                    & if waiting > 0 {
                        levels[waiting - 1][w]
                    } else {
                        u64::MAX
                    };
                (set != 0).then(|| 64 * w + set.trailing_zeros() as usize)
            });
            match found {
                Some(c) => break c,
                None => waiting -= 1,
            }
        };
    }
}

/// The work of a step with 2k open ends, for k = 0, 1, 2, ...: a constant for the step itself and the
/// number of ways to join the ends without crossings.
const WORK: [u64; 14] = [
    2, 3, 4, 7, 16, 44, 134, 431, 1432, 4864, 16798, 58788, 208014, 742902,
];

/// What one call of [`greedy`] costs, in the unit of [`WORK`], found by trying several values.
const TRIAL: u64 = 32;

fn best_order<const L: usize>(crossings: &[[u16; 4]], order: &mut Vec<u16>) {
    let n = crossings.len();
    let mut meets = vec![[u16::MAX; 2]; 2 * n];
    for (c, crossing) in crossings.iter().enumerate() {
        for &arc in crossing {
            let pair = &mut meets[arc as usize];
            pair[(pair[0] != u16::MAX) as usize] = c as u16;
        }
    }
    let mut near = vec![[[0u64; L]; 3]; n];
    let mut kinks = vec![0u8; n];
    for &[x, y] in &meets {
        if x == y {
            kinks[x as usize] += 1;
            continue;
        }
        for (from, to) in [(x as usize, y as usize), (y as usize, x as usize)] {
            let bit = 1u64 << (to % 64);
            for set in &mut near[from] {
                if set[to / 64] & bit == 0 {
                    set[to / 64] |= bit;
                    break;
                }
            }
        }
    }
    let [once, twice, thrice] =
        [0, 1, 2].map(|k| near.iter().map(|sets| sets[k]).collect::<Vec<_>>());
    let mut trial = Vec::with_capacity(n);
    let mut limit = u64::MAX;
    for tried in 0..n as u64 {
        // Looking for a better order has to pay for itself.
        if tried * TRIAL >= limit {
            break;
        }
        // Take the starts in a spread-out order. The factor is a prime number, so none is repeated.
        let start = (tried * 7919 % n as u64) as usize;
        if let Some(work) = greedy(&once, &twice, &thrice, &kinks, start, limit, &mut trial) {
            limit = work;
            std::mem::swap(order, &mut trial);
        }
    }
}

/// Choose the order of the crossings and hand out the slots.
fn plan(crossings: &[[u16; 4]], plan: &mut Plan) {
    let n = crossings.len();
    let mut order = Vec::with_capacity(n);
    match n {
        0..=64 => best_order::<1>(crossings, &mut order),
        65..=128 => best_order::<2>(crossings, &mut order),
        _ => best_order::<32>(crossings, &mut order),
    }
    plan.steps.clear();
    plan.slots = 0;
    let mut slot_of = vec![u8::MAX; 2 * n];
    let mut used: u128 = 0;
    for &c in &order {
        let crossing = &crossings[c as usize];
        let mut ends = [End {
            slot: 0,
            open: false,
            kink: 4,
        }; 4];
        // First free the slots of the arcs that end here, then give slots to the new arcs.
        for (end, &arc) in ends.iter_mut().zip(crossing) {
            let slot = slot_of[arc as usize];
            if slot != u8::MAX {
                *end = End {
                    slot,
                    open: true,
                    kink: 4,
                };
                used &= !(1 << slot);
            }
        }
        for place in 0..4 {
            let arc = crossing[place];
            if ends[place].open {
                continue;
            }
            if let Some(other) = (0..4).find(|&p| p != place && crossing[p] == arc) {
                ends[place].kink = other as u8;
                continue;
            }
            let slot = (!used).trailing_zeros().min(127) as u8;
            used |= 1 << slot;
            plan.slots = plan.slots.max(slot as usize + 1);
            slot_of[arc as usize] = slot;
            ends[place].slot = slot;
        }
        plan.steps.push(ends);
    }
}

/// What one opening does to one pattern of joins among the four ends of a crossing: how many
/// circles close, and which ends that lead away from the crossing become joined.
#[derive(Clone, Copy, Default)]
struct Effect {
    circles: u8,
    pairs: u8,
    joined: [(u8, u8); 2],
}

/// The effects for all patterns, looked up by 25 * l0 + 5 * l1 + l2. Here l_i is the end that end i
/// is joined to from outside, or 4 when it leads away. The last end follows from the others.
struct Effects([[Effect; 2]; 125]);

impl Effects {
    fn new() -> Effects {
        let mut table = [[Effect::default(); 2]; 125];
        for (code, entry) in table.iter_mut().enumerate() {
            let mut outside = [code as u8 / 25, code as u8 / 5 % 5, code as u8 % 5, 4];
            if let Some(i) = (0..3).find(|&i| outside[i] == 3) {
                outside[3] = i as u8;
            }
            let valid = (0..4).all(|i| {
                outside[i] == 4
                    || (outside[i] != i as u8 && outside[outside[i] as usize] == i as u8)
            });
            if !valid {
                continue;
            }
            for (inside, effect) in [[3usize, 2, 1, 0], [1, 0, 3, 2]].iter().zip(entry) {
                let mut seen = [false; 4];
                // Paths that begin at an end leading away, then the circles among the rest.
                for start in 0..4 {
                    if outside[start] != 4 || seen[start] {
                        continue;
                    }
                    let mut end = start;
                    loop {
                        seen[end] = true;
                        end = inside[end];
                        seen[end] = true;
                        if outside[end] == 4 {
                            break;
                        }
                        end = outside[end] as usize;
                    }
                    effect.joined[effect.pairs as usize] = (start as u8, end as u8);
                    effect.pairs += 1;
                }
                for start in 0..4 {
                    if seen[start] {
                        continue;
                    }
                    effect.circles += 1;
                    let mut end = start;
                    while !seen[end] {
                        seen[end] = true;
                        end = inside[end];
                        seen[end] = true;
                        end = outside[end] as usize;
                    }
                }
            }
        }
        Effects(table)
    }
}

/// The lists of joinings and weights, kept between diagrams so that memory is asked for only once.
///
/// Weight k takes the cells from (k + 1) * W on. The first and the last cell of every weight stay
/// zero, so a weight can be read one place to the left or right without looking at its neighbour.
struct Buffers<E> {
    width: usize,
    now: Vec<E>,
    next: Vec<E>,
}

impl<E: Copy + Default> Buffers<E> {
    const fn new() -> Self {
        Buffers {
            width: 0,
            now: Vec::new(),
            next: Vec::new(),
        }
    }
    fn prepare(&mut self, width: usize) -> Result<(), Error> {
        if self.width != width {
            self.width = width;
            self.now.fill(E::default());
            self.next.fill(E::default());
        }
        for cells in [&mut self.now, &mut self.next] {
            grow(cells, 3 * width)?;
        }
        Ok(())
    }
}

struct KeyLists<K> {
    now: Vec<(K, u8)>,
    next: Vec<(K, u8)>,
}

/// A hash table from joinings to their numbers. Each entry holds the number of the step that wrote
/// it, so the table does not have to be cleared between steps.
#[derive(Default)]
struct Index {
    entries: Vec<u64>,
    step: u32,
}

impl Index {
    fn begin_step(&mut self, expected: usize) {
        let size = (4 * expected).next_power_of_two().max(64);
        if self.entries.len() < size || self.step == u32::MAX {
            self.entries = vec![0; size.max(self.entries.len())];
            self.step = 0;
        }
        self.step += 1;
    }
    /// The number of `key` in `list`, and whether it was added just now.
    #[inline(always)]
    fn find<K: Key>(&mut self, key: K, half: u8, list: &mut Vec<(K, u8)>) -> (usize, bool) {
        let mask = self.entries.len() - 1;
        let mut place = key.hash() as usize & mask;
        loop {
            let entry = self.entries[place];
            if (entry >> 32) as u32 != self.step {
                self.entries[place] = (self.step as u64) << 32 | list.len() as u64;
                list.push((key, half));
                return (list.len() - 1, true);
            }
            let number = entry as u32 as usize;
            if list[number].0 == key {
                debug_assert!(list[number].1 == half);
                return (number, false);
            }
            place = (place + 1) & mask;
        }
    }
}

/// How many bits a signed integer needs to hold every coefficient of V of a link.
///
/// By Thistlethwaite's expansion, V of a connected diagram with n crossings is a sum of one term
/// +-t^k for each spanning tree of a graph with n edges. A spanning tree is a set of edges of a fixed
/// size, so there are at most as many as the middle binomial coefficient of n. Each further piece
/// of the diagram multiplies V by -(t^(1/2) + t^(-1/2)), which at most doubles the sum S of the
/// absolute values, so S <= binomial * 2^(components - 1). The coefficients themselves add up to
/// V(1) = +-2^(components - 1), so the positive and the negative ones each have a sum of at most
/// (S + 2^(components - 1)) / 2. That is a bound for every single coefficient.
pub(crate) fn coefficient_bits(crossings: usize, components: usize) -> u32 {
    if crossings + components > 140 {
        return 200;
    }
    let mut binomial = 1.0f64;
    for i in 1..=crossings / 2 {
        binomial *= (crossings - i + 1) as f64 / i as f64;
    }
    // The factor in front covers the rounding errors.
    let bound = 1.000001 * (binomial + 1.0) / 2.0 * 2f64.powi(components.max(1) as i32 - 1);
    // One bit for the sign, and bound < 2^bits for the size.
    2 + bound.log2().floor() as u32
}

/// Computes the Jones polynomials of diagrams.
///
/// An engine keeps its working memory between diagrams, so use one engine for many diagrams. For
/// work in several threads give each thread its own engine.
///
/// The time and the memory depend mostly on how many ends of strands wait at the same time while the
/// crossings are handled one after another. Diagrams with more than 25 such ends are refused. Close to
/// that limit a computation can need several gigabytes.
pub struct Engine {
    effects: Effects,
    plan: Plan,
    index: Index,
    narrow: KeyLists<u64>,
    wide: KeyLists<u128>,
    exact16: Buffers<i16>,
    exact32: Buffers<i32>,
    exact64: Buffers<i64>,
    exact128: Buffers<i128>,
    mod8: Buffers<u8>,
    mod32: Buffers<u32>,
}

impl Default for Engine {
    fn default() -> Self {
        Engine::new()
    }
}

/// Run a function with the smallest fixed number of cells that is at least $need.
macro_rules! with_width {
    ($need:expr, $W:ident => $run:expr) => {{
        let need = $need;
        if need <= 32 {
            const $W: usize = 32;
            $run
        } else if need <= 64 {
            const $W: usize = 64;
            $run
        } else if need <= 128 {
            const $W: usize = 128;
            $run
        } else if need <= 256 {
            const $W: usize = 256;
            $run
        } else if need <= 512 {
            const $W: usize = 512;
            $run
        } else if need <= 1024 {
            const $W: usize = 1024;
            $run
        } else if need <= 2048 {
            const $W: usize = 2048;
            $run
        } else {
            return Err($crate::error::Error::TooLarge(
                "the link has too many crossings, about 2000 are possible".into(),
            ));
        }
    }};
}
pub(crate) use with_width;

impl Engine {
    /// Make an engine. It takes memory only when it is used.
    pub fn new() -> Engine {
        Engine {
            effects: Effects::new(),
            plan: Plan {
                steps: Vec::new(),
                slots: 0,
            },
            index: Index::default(),
            narrow: KeyLists {
                now: Vec::new(),
                next: Vec::new(),
            },
            wide: KeyLists {
                now: Vec::new(),
                next: Vec::new(),
            },
            exact16: Buffers::new(),
            exact32: Buffers::new(),
            exact64: Buffers::new(),
            exact128: Buffers::new(),
            mod8: Buffers::new(),
            mod32: Buffers::new(),
        }
    }

    /// The Jones polynomial with integer coefficients.
    ///
    /// The coefficients are computed in as many bits as are proved to be enough, so they are never
    /// wrong because of their size. Returns [`Error::TooLarge`] when 128 bits are not proved to be
    /// enough, which happens from 132 crossings on for a knot and a little earlier for a link with many
    /// components. It also returns [`Error::TooLarge`] when more than 25 ends of strands wait at the
    /// same time, or when there is not enough memory.
    pub fn jones(&mut self, diagram: &Diagram) -> Result<Jones, Error> {
        match coefficient_bits(diagram.crossings().len(), diagram.components()) {
            0..=16 => run_ring(self, |e| &mut e.exact16, Exact16, diagram),
            17..=32 => run_ring(self, |e| &mut e.exact32, Exact32, diagram),
            33..=64 => run_ring(self, |e| &mut e.exact64, Exact64, diagram),
            65..=128 => run_ring(self, |e| &mut e.exact128, Exact128, diagram),
            _ => Err(Error::TooLarge(
                "the diagram is too large for integer coefficients; ask for a result modulo m"
                    .into(),
            )),
        }
    }

    /// The Jones polynomial with every coefficient replaced by its remainder modulo m, a number from 0
    /// to m - 1. All computations are done modulo m.
    ///
    /// Returns [`Error::BadModulus`] when m is not from 2 to 2^31. Returns [`Error::TooLarge`] when more
    /// than 25 ends of strands wait at the same time, or when there is not enough memory.
    pub fn jones_mod(&mut self, diagram: &Diagram, m: u32) -> Result<Jones, Error> {
        check_modulus(m)?;
        if m <= Mod8::LARGEST {
            run_ring(self, |e| &mut e.mod8, Mod8::new(m), diagram)
        } else {
            run_ring(self, |e| &mut e.mod32, Mod32::new(m), diagram)
        }
    }
}

fn run_ring<R: Ring>(
    engine: &mut Engine,
    buffers: impl Fn(&mut Engine) -> &mut Buffers<R::E>,
    ring: R,
    diagram: &Diagram,
) -> Result<Jones, Error> {
    let n = diagram.crossings().len();
    if n == 0 {
        return Ok(finish(ring, &[ring.one()], 0, 0, diagram));
    }
    plan(diagram.crossings(), &mut engine.plan);
    let mut cells = std::mem::replace(buffers(engine), Buffers::new());
    let (first, second) = (diagram.state_circles(true), diagram.state_circles(false));
    // Opening everything the first way gives the lowest possible power of the half unit, which is
    // -(first - 1), and opening everything the second way the highest, n + second - 1.
    let lowest = first as i32 - 1;
    let need = (lowest as usize + n + second - 1) / 2 + 4;
    let result = (|| {
        with_width!(need, W => {
            cells.prepare(W)?;
            let offset = lowest as usize / 2 + 2;
            let Engine { effects, plan, index, narrow, wide, .. } = engine;
            let half = if plan.slots <= u64::SLOTS {
                contract::<R, u64, W>(ring, plan, effects, index, narrow, &mut cells, offset)?
            } else if plan.slots <= u128::SLOTS {
                contract::<R, u128, W>(ring, plan, effects, index, wide, &mut cells, offset)?
            } else {
                return Err(Error::TooLarge("the diagram is too wide: more than 25 ends of strands wait at the same time".into()));
            };
            Ok(finish(ring, &cells.now[W..2 * W], offset, half as i32, diagram))
        })
    })();
    *buffers(engine) = cells;
    result
}

/// Turn the divided bracket into V. Cell i holds the coefficient of u^(2 (i - offset) + half), where
/// u is A^-2 in the convention in which the first opening has weight A and t is A^4.
fn finish<R: Ring>(ring: R, values: &[R::E], offset: usize, half: i32, diagram: &Diagram) -> Jones {
    let (n, writhe) = (diagram.crossings().len() as i32, diagram.writhe());
    let sign = if writhe % 2 == 0 { 1 } else { -1 };
    // Without this reduction the numbers would grow with every further circle until they overflow.
    let tidy = |c: i128| ring.modulus().map_or(c, |m| c.rem_euclid(m as i128));
    let highest2 = (n + 3 * writhe) / 2 - (half - 2 * offset as i32);
    let coefficients = values
        .iter()
        .rev()
        .map(|&c| tidy(sign * ring.lift(c)))
        .collect();
    let mut jones = Jones::trimmed(highest2 - 2 * (values.len() as i32 - 1), coefficients);
    // Every component without crossings multiplies V by -(t^(1/2) + t^(-1/2)). When there is no
    // crossing at all, the first one is the unknot itself.
    let factors = if n == 0 {
        diagram.free_circles() - 1
    } else {
        diagram.free_circles()
    };
    for _ in 0..factors {
        let c = jones.coefficients();
        let at = |i: usize| c.get(i).copied().unwrap_or(0);
        let product = (0..=c.len())
            .map(|i| tidy(-at(i) - if i > 0 { at(i - 1) } else { 0 }))
            .collect();
        jones = Jones::trimmed(jones.twice_lowest_power() - 1, product);
    }
    jones
}

/// Handle all crossings. The result is left in the first weight of `cells.now`; the return value
/// says whether its powers are odd.
#[inline(never)]
fn contract<R: Ring, K: Key, const W: usize>(
    ring: R,
    plan: &Plan,
    effects: &Effects,
    index: &mut Index,
    keys: &mut KeyLists<K>,
    cells: &mut Buffers<R::E>,
    offset: usize,
) -> Result<u8, Error> {
    keys.now.clear();
    keys.now.push((K::EMPTY, 0));
    cells.now[W..2 * W].fill(R::E::default());
    cells.now[W + offset] = ring.one();
    let last_step = plan.steps.len() - 1;
    let mut end_in_slot = [4u8; 32];

    for (step, ends) in plan.steps.iter().enumerate() {
        keys.next.clear();
        index.begin_step(2 * keys.now.len());
        let enough = (2 * keys.now.len() + 2) * W;
        grow(&mut cells.next, enough)?;
        let source: &[R::E] = &cells.now;
        let target: &mut [R::E] = &mut cells.next;
        for (place, end) in ends.iter().enumerate() {
            if end.open {
                end_in_slot[end.slot as usize] = place as u8;
            }
        }
        for (number, &(key, half)) in keys.now.iter().enumerate() {
            // Where does each of the four ends lead: to another end of this crossing, or away?
            let mut outside = [4u8; 4];
            let mut away = [0u8; 4];
            let mut cleared = key;
            for (place, end) in ends.iter().enumerate() {
                if end.open {
                    let partner = key.get(end.slot);
                    outside[place] = end_in_slot[partner as usize];
                    away[place] = partner;
                    cleared = cleared.clear(end.slot);
                    if outside[place] == 4 {
                        cleared = cleared.clear(partner);
                    }
                } else {
                    outside[place] = end.kink;
                    away[place] = end.slot;
                }
            }
            let pattern = 25 * outside[0] as usize + 5 * outside[1] as usize + outside[2] as usize;
            let from = (number + 1) * W;
            for (opening, effect) in effects.0[pattern].iter().enumerate() {
                let mut joined = cleared;
                for &(x, y) in &effect.joined[..effect.pairs as usize] {
                    let (x, y) = (away[x as usize], away[y as usize]);
                    joined = joined.put(x, y).put(y, x);
                }
                // The circle that the last crossing closes is left out, so the unknot has V = 1.
                let circles = effect.circles - (step == last_step) as u8;
                let new_half = (half + opening as u8 + circles) % 2;
                let (to, fresh) = index.find(joined, new_half, &mut keys.next);
                let to = (to + 1) * W;
                let out: &mut [R::E; W] = (&mut target[to..to + W]).try_into().unwrap();
                match (circles, opening as u8 + half) {
                    (0, 0 | 1) if opening == 0 || half == 0 => {
                        add_moved::<R, W>(ring, out, source, from, fresh)
                    }
                    (0, _) => add_moved::<R, W>(ring, out, source, from - 1, fresh),
                    // One circle: the powers u^(+1) and u^(-1), both with a minus sign.
                    (1, 0) => subtract_two::<R, W>(ring, out, source, from, from + 1, fresh),
                    (1, _) => subtract_two::<R, W>(ring, out, source, from, from - 1, fresh),
                    _ => {
                        if fresh {
                            out.fill(R::E::default());
                        }
                        let start = half as i32 + opening as i32;
                        for power in [start + 2, start, start, start - 2] {
                            let places = (power - new_half as i32) / 2;
                            for i in 0..W as i32 {
                                if (0..W as i32).contains(&(i - places)) {
                                    let value = source[(from as i32 + i - places) as usize];
                                    out[i as usize] = ring.add(out[i as usize], value);
                                }
                            }
                        }
                    }
                }
            }
        }
        for end in ends {
            end_in_slot[end.slot as usize] = 4;
        }
        std::mem::swap(&mut keys.now, &mut keys.next);
        std::mem::swap(&mut cells.now, &mut cells.next);
    }
    debug_assert!(keys.now.len() == 1);
    Ok(keys.now[0].1)
}

#[inline(always)]
fn add_moved<R: Ring, const W: usize>(
    ring: R,
    out: &mut [R::E; W],
    source: &[R::E],
    at: usize,
    fresh: bool,
) {
    let values: &[R::E; W] = source[at..at + W].try_into().unwrap();
    if fresh {
        *out = *values;
    } else {
        for i in 0..W {
            out[i] = ring.add(out[i], values[i]);
        }
    }
}

#[inline(always)]
fn subtract_two<R: Ring, const W: usize>(
    ring: R,
    out: &mut [R::E; W],
    source: &[R::E],
    at: usize,
    at2: usize,
    fresh: bool,
) {
    let one: &[R::E; W] = source[at..at + W].try_into().unwrap();
    let two: &[R::E; W] = source[at2..at2 + W].try_into().unwrap();
    if fresh {
        for i in 0..W {
            out[i] = ring.sub(ring.sub(R::E::default(), one[i]), two[i]);
        }
    } else {
        for i in 0..W {
            out[i] = ring.sub(ring.sub(out[i], one[i]), two[i]);
        }
    }
}
