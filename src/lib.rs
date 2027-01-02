//! Jones polynomials of closed braids and of link diagrams, over the integers and modulo m.
//!
//! There are two methods. [`Engine`] takes a [`Diagram`], which is read from a planar diagram code,
//! from a knot signature or from a Dowker-Thistlethwaite code, or built from a braid word.
//! [`TemperleyLieb`] takes braid words directly and is quicker on at most 5 strands. Both give
//! a [`Jones`], the polynomial with a few helpers. The module [`search`] goes
//! through all braid words of a given length.
//!
//! # Example
//!
//! ```
//! use jones_polynomial::{jones_of_braid, Diagram, Engine};
//!
//! // The closure of the braid word 1 1 1 on two strands is the right-handed trefoil.
//! let trefoil = jones_of_braid(2, &[1, 1, 1])?;
//! assert_eq!(trefoil.to_string(), "t + t^3 - t^4");
//!
//! // This planar diagram code describes the left-handed trefoil, the mirror image.
//! let diagram = Diagram::from_pd_text("X[1,4,2,5] X[3,6,4,1] X[5,2,6,3]")?;
//! let mut engine = Engine::new();
//! assert_eq!(engine.jones(&diagram)?, trefoil.mirror());
//!
//! // Modulo 2 the coefficients are 0 and 1.
//! assert_eq!(engine.jones_mod(&diagram, 2)?.to_string(), "t^-4 + t^-3 + t^-1");
//!
//! // Bad input gives an error: the letter 5 needs at least 6 strands.
//! assert!(jones_of_braid(2, &[5]).is_err());
//! # Ok::<(), jones_polynomial::Error>(())
//! ```
//!
//! # Conventions
//!
//! The polynomial V is fixed by two rules. The unknot has V = 1. When three oriented links differ only
//! at one place, where L+ has a right-handed (positive) crossing, L- a left-handed one and L0 none,
//! then t^-1 V(L+) - t V(L-) = (t^(1/2) - t^(-1/2)) V(L0).
//!
//! A positive letter of a braid word gives a right-handed crossing. A link with an even number of
//! components has half powers of t. The trivial link with n components has
//! V = (-t^(1/2) - t^(-1/2))^(n-1).
//!
//! # Errors
//!
//! Every function that takes input which can be wrong or too large returns an [`Error`]. The library
//! does not check whether two links are the same, and it does not recognise knots.

#![warn(missing_docs)]
#![forbid(unsafe_code)]

mod braid;
mod contract;
mod diagram;
mod dowker;
mod error;
mod laurent;
#[doc(hidden)]
pub mod programs;
mod ring;
pub mod search;
mod three_moves;

pub use braid::{
    components_of_closure, jones_of_braid, parse_braid_word, TemperleyLieb, MAX_STRANDS,
};
pub use contract::Engine;
pub use diagram::{Diagram, MAX_CROSSINGS};
pub use error::Error;
pub use laurent::Jones;

/// The largest modulus, 2^31.
pub const LARGEST_MODULUS: u32 = 1 << 31;
