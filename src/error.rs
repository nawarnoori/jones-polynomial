use std::fmt;

/// The reason why a computation was refused.
///
/// Every variant carries a sentence that can be shown to a user.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Error {
    /// The braid word is not a word on the given number of strands, or cannot be read.
    BadBraid(String),
    /// The planar diagram code or knot signature does not describe a link diagram in the plane.
    BadDiagram(String),
    /// The modulus is not a whole number from 2 to [`LARGEST_MODULUS`](crate::LARGEST_MODULUS).
    BadModulus(u32),
    /// The coefficients or the lowest power given for a polynomial are outside the allowed range.
    BadPolynomial(String),
    /// The settings of a search do not fit together.
    BadSearch(String),
    /// The link is larger than this library can handle, or there is not enough memory.
    TooLarge(String),
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Error::BadModulus(m) => {
                write!(f, "the modulus must be from 2 to 2147483648, not {m}")
            }
            Error::BadBraid(text)
            | Error::BadDiagram(text)
            | Error::BadPolynomial(text)
            | Error::BadSearch(text)
            | Error::TooLarge(text) => f.write_str(text),
        }
    }
}

impl std::error::Error for Error {}

/// Accept a modulus from 2 to 2^31.
pub(crate) fn check_modulus(m: u32) -> Result<(), Error> {
    if (2..=crate::LARGEST_MODULUS).contains(&m) {
        Ok(())
    } else {
        Err(Error::BadModulus(m))
    }
}

/// Lengthen a list with zeros, and return an error when the system refuses the memory.
pub(crate) fn grow<E: Copy + Default>(cells: &mut Vec<E>, length: usize) -> Result<(), Error> {
    if cells.len() < length {
        cells
            .try_reserve_exact(length - cells.len())
            .map_err(|_| Error::TooLarge("there is not enough memory for this link".into()))?;
        cells.resize(length, E::default());
    }
    Ok(())
}
