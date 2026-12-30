use crate::error::{check_modulus, Error};
use std::fmt;

/// A Jones polynomial: a polynomial in t and 1/t, times t^(1/2) when the link has an even number of
/// components.
///
/// The coefficient of t^(L/2 + i) is `coefficients()[i]`, where L is `twice_lowest_power()`. The
/// first and the last coefficient are not zero. The zero polynomial, which occurs only after
/// reduction modulo m, has no coefficients.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Jones {
    low2: i32,
    coefficients: Vec<i128>,
}

/// The largest absolute value that [`Jones::new`] accepts for twice the lowest power, and the
/// largest number of coefficients.
const LARGEST_POWER: i32 = 1 << 24;

fn gcd(a: u128, b: u128) -> u128 {
    let (mut a, mut b) = (a, b);
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}

impl Jones {
    /// Build a polynomial from twice its lowest power of t and its coefficients, in the order of
    /// rising powers. Zeros at both ends are dropped.
    ///
    /// This is meant for comparing results with known values; it does not check that a link with
    /// this polynomial exists. It returns [`Error::BadPolynomial`] when twice the lowest power or the
    /// number of coefficients is larger than 2^24 in size, or when a coefficient is -2^127, which
    /// has no negative among the numbers that can be stored.
    pub fn new(twice_lowest_power: i32, coefficients: Vec<i128>) -> Result<Jones, Error> {
        if twice_lowest_power.unsigned_abs() > LARGEST_POWER as u32
            || coefficients.len() > LARGEST_POWER as usize
        {
            return Err(Error::BadPolynomial("the powers of t are too large".into()));
        }
        if coefficients.contains(&i128::MIN) {
            return Err(Error::BadPolynomial("a coefficient is too large".into()));
        }
        Ok(Jones::trimmed(twice_lowest_power, coefficients))
    }

    /// Build a polynomial and drop the zeros at both ends, for values that are known to be small.
    pub(crate) fn trimmed(low2: i32, coefficients: Vec<i128>) -> Jones {
        let first = coefficients.iter().position(|&c| c != 0);
        let last = coefficients.iter().rposition(|&c| c != 0);
        match (first, last) {
            (Some(first), Some(last)) => Jones {
                low2: low2 + 2 * first as i32,
                coefficients: coefficients[first..=last].to_vec(),
            },
            _ => Jones {
                low2: 0,
                coefficients: Vec::new(),
            },
        }
    }

    /// The polynomial 1, which is the Jones polynomial of the unknot.
    pub fn one() -> Jones {
        Jones {
            low2: 0,
            coefficients: vec![1],
        }
    }

    /// Twice the lowest power of t. It is doubled so that half powers can be written as whole numbers.
    /// For the zero polynomial it is 0.
    pub fn twice_lowest_power(&self) -> i32 {
        self.low2
    }

    /// The coefficients in the order of rising powers of t. The list is empty for the zero polynomial.
    pub fn coefficients(&self) -> &[i128] {
        &self.coefficients
    }

    /// The highest power of t minus the lowest power. It is 0 for the zero polynomial.
    pub fn span(&self) -> usize {
        self.coefficients.len().saturating_sub(1)
    }

    /// Replace every coefficient by its remainder modulo m, a number from 0 to m - 1.
    ///
    /// Returns [`Error::BadModulus`] when m is not from 2 to 2^31.
    pub fn reduce(&self, m: u32) -> Result<Jones, Error> {
        check_modulus(m)?;
        let remainders = self
            .coefficients
            .iter()
            .map(|c| c.rem_euclid(m as i128))
            .collect();
        Ok(Jones::trimmed(self.low2, remainders))
    }

    /// Tell whether V is 1 modulo m, that is, whether m divides every coefficient of V - 1.
    ///
    /// Returns [`Error::BadModulus`] when m is not from 2 to 2^31.
    pub fn is_one_mod(&self, m: u32) -> Result<bool, Error> {
        check_modulus(m)?;
        Ok(self.gcd_of_v_minus_one().is_multiple_of(m as u128))
    }

    /// The largest number that divides every coefficient of V - 1. It is 0 when V = 1.
    ///
    /// So V is 1 modulo m exactly when m divides this number. The answer has this meaning only for a
    /// polynomial over the integers, not for one that was reduced modulo m.
    pub fn gcd_of_v_minus_one(&self) -> u128 {
        let mut g = 0;
        let mut has_constant = false;
        for (i, &c) in self.coefficients.iter().enumerate() {
            let constant = self.low2 + 2 * i as i32 == 0;
            has_constant |= constant;
            g = gcd(g, (if constant { c - 1 } else { c }).unsigned_abs());
        }
        // Without a constant term, the constant term of V - 1 is -1.
        if has_constant {
            g
        } else {
            1
        }
    }

    /// Tell whether V is t^k or -t^k modulo m. The answer is the sign, 1 or -1, and twice k, or
    /// `None` when V has another form. For m = 2 both signs are the same and the answer has sign 1.
    ///
    /// Returns [`Error::BadModulus`] when m is not from 2 to 2^31.
    pub fn unit_mod(&self, m: u32) -> Result<Option<(i32, i32)>, Error> {
        let r = self.reduce(m)?;
        Ok(match r.coefficients[..] {
            [1] => Some((1, r.low2)),
            [c] if c == m as i128 - 1 => Some((-1, r.low2)),
            _ => None,
        })
    }

    /// Find the powers of t whose coefficient is the only one that is not divisible by some number of
    /// 2 or more. The answer lists twice the power, and the largest such number.
    ///
    /// The power 0 is included. The list is empty when V itself has only one term.
    pub fn single_terms(&self) -> Vec<(i32, u128)> {
        let c = &self.coefficients;
        // after[i] is the largest number that divides all coefficients from place i on.
        let mut after = vec![0; c.len() + 1];
        for i in (0..c.len()).rev() {
            after[i] = gcd(after[i + 1], c[i].unsigned_abs());
        }
        let mut before = 0;
        let mut found = Vec::new();
        for i in 0..c.len() {
            let others = gcd(before, after[i + 1]);
            if others >= 2 && !c[i].unsigned_abs().is_multiple_of(others) {
                found.push((self.low2 + 2 * i as i32, others));
            }
            before = gcd(before, c[i].unsigned_abs());
        }
        found
    }

    /// The polynomial of the mirror image: t is replaced by 1/t.
    pub fn mirror(&self) -> Jones {
        let high2 = self.low2 + 2 * self.span() as i32;
        Jones {
            low2: -high2,
            coefficients: self.coefficients.iter().rev().copied().collect(),
        }
    }

    /// The numbers c_0, c_1, ... in V = t^(L/2) (c_0 + c_1 x + c_2 x^2 + ...), where x = t + 1 and
    /// L/2 is the lowest power of V.
    ///
    /// At most `count` numbers are returned, and no more than V has coefficients; all later numbers
    /// are zero. The size of c_0 is the determinant of the link. The answer is `None` when a number
    /// does not fit into 128 bits.
    pub fn expansion_at_minus_one(&self, count: usize) -> Option<Vec<i128>> {
        // Dividing by x again and again leaves the remainders c_0, c_1, ...
        let mut rest = self.coefficients.clone();
        let count = count.min(rest.len());
        for start in 0..count {
            for i in (start..rest.len() - 1).rev() {
                rest[i] = rest[i].checked_sub(rest[i + 1])?;
            }
        }
        rest.truncate(count);
        Some(rest)
    }

    /// The number d for which the square of the absolute value of V at t = e^(i pi/3) is 3^d.
    ///
    /// By a theorem of Lickorish and Millett, d is the dimension of the first homology with
    /// coefficients modulo 3 of the double branched cover of the link. The answer is `None` when the
    /// value is not a power of 3, so that this is not the Jones polynomial of a link over the
    /// integers, or when it does not fit into 128 bits.
    pub fn lickorish_millett_d(&self) -> Option<u32> {
        // Write the value as a + b z with z = e^(i pi/3) and z^2 = z - 1.
        let (mut a, mut b) = (0i128, 0i128);
        for &c in self.coefficients.iter().rev() {
            (a, b) = (c.checked_sub(b)?, a.checked_add(b)?);
        }
        let mut size = a
            .checked_mul(a)?
            .checked_add(a.checked_mul(b)?)?
            .checked_add(b.checked_mul(b)?)?;
        let mut d = 0;
        while size > 0 && size % 3 == 0 {
            size /= 3;
            d += 1;
        }
        (size == 1).then_some(d)
    }

    /// The short form used in lists: the lowest power of t, a bar, and the coefficients. For example
    /// `1|1 0 1 -1` is t + t^3 - t^4, and `1/2|-1 0 -1` is -t^(1/2) - t^(5/2).
    pub fn table_form(&self) -> String {
        let list: Vec<String> = self.coefficients.iter().map(|c| c.to_string()).collect();
        format!("{}|{}", half_as_text(self.low2), list.join(" "))
    }
}

/// Write half of a whole number, for example `3` or `5/2`.
#[doc(hidden)]
pub fn half_as_text(twice: i32) -> String {
    if twice % 2 == 0 {
        (twice / 2).to_string()
    } else {
        format!("{twice}/2")
    }
}

/// Writes the polynomial in the usual way, for example `t + t^3 - t^4`.
impl fmt::Display for Jones {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let mut first = true;
        for (i, &c) in self.coefficients.iter().enumerate() {
            if c == 0 {
                continue;
            }
            let sign = match (first, c < 0) {
                (true, true) => "-",
                (true, false) => "",
                (false, true) => " - ",
                (false, false) => " + ",
            };
            first = false;
            let power2 = self.low2 + 2 * i as i32;
            let power = match (power2, power2 % 2 == 0) {
                (0, _) => String::new(),
                (2, _) => "t".into(),
                (p, true) => format!("t^{}", p / 2),
                (p, false) => format!("t^({}/2)", p),
            };
            let size = c.unsigned_abs();
            match (size, power.is_empty()) {
                (_, true) => write!(f, "{sign}{size}")?,
                (1, false) => write!(f, "{sign}{power}")?,
                (_, false) => write!(f, "{sign}{size}{power}")?,
            }
        }
        if first {
            write!(f, "0")
        } else {
            Ok(())
        }
    }
}
