//! The kinds of numbers that the polynomial coefficients can be.
//!
//! The exact kinds are machine integers that wrap around. Wrapping in the middle of a computation
//! does no harm, because addition and subtraction stay correct modulo 2^16, 2^32, 2^64 or 2^128;
//! only the final coefficients have to fit. The callers choose a kind that is large enough by the
//! bound explained at `coefficient_bits` in `contract.rs`.

/// A small set of numbers with addition and subtraction. The value of the type itself carries the
/// modulus when there is one.
pub trait Ring: Copy + Send + Sync {
    /// How one number is stored. The default value must be zero.
    type E: Copy + Default + PartialEq + Send + Sync;
    fn one(self) -> Self::E;
    fn add(self, a: Self::E, b: Self::E) -> Self::E;
    fn sub(self, a: Self::E, b: Self::E) -> Self::E;
    /// The number as an integer: with its sign for the exact kinds, from 0 to m - 1 modulo m.
    fn lift(self, a: Self::E) -> i128;
    /// The modulus, or `None` for the exact kinds.
    fn modulus(self) -> Option<u32>;
}

macro_rules! exact {
    ($name:ident, $int:ty) => {
        /// Exact integers, stored in a machine integer of the size in the name.
        #[derive(Clone, Copy)]
        pub struct $name;
        impl Ring for $name {
            type E = $int;
            #[inline(always)]
            fn one(self) -> $int {
                1
            }
            #[inline(always)]
            fn add(self, a: $int, b: $int) -> $int {
                a.wrapping_add(b)
            }
            #[inline(always)]
            fn sub(self, a: $int, b: $int) -> $int {
                a.wrapping_sub(b)
            }
            #[inline(always)]
            fn lift(self, a: $int) -> i128 {
                a as i128
            }
            fn modulus(self) -> Option<u32> {
                None
            }
        }
    };
}
exact!(Exact16, i16);
exact!(Exact32, i32);
exact!(Exact64, i64);
exact!(Exact128, i128);

macro_rules! modular {
    ($name:ident, $int:ty, $largest:expr) => {
        /// Integers modulo m, always kept between 0 and m - 1.
        #[derive(Clone, Copy)]
        pub struct $name($int);
        impl $name {
            /// The largest modulus this kind can hold.
            pub const LARGEST: u32 = $largest;
            /// The callers check the modulus before.
            pub fn new(m: u32) -> Self {
                debug_assert!((2..=Self::LARGEST).contains(&m));
                $name(m as $int)
            }
        }
        // Each result is off by at most one m. Of the two candidates the wrong one has wrapped
        // around or is too large by m, so the smaller one is right. This needs no branch.
        impl Ring for $name {
            type E = $int;
            #[inline(always)]
            fn one(self) -> $int {
                1
            }
            #[inline(always)]
            fn add(self, a: $int, b: $int) -> $int {
                let sum = a.wrapping_add(b);
                sum.min(sum.wrapping_sub(self.0))
            }
            #[inline(always)]
            fn sub(self, a: $int, b: $int) -> $int {
                let difference = a.wrapping_sub(b);
                difference.min(difference.wrapping_add(self.0))
            }
            #[inline(always)]
            fn lift(self, a: $int) -> i128 {
                a as i128
            }
            fn modulus(self) -> Option<u32> {
                Some(self.0 as u32)
            }
        }
    };
}
modular!(Mod8, u8, 128);
modular!(Mod32, u32, 1 << 31);
