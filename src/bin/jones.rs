//! Print the Jones polynomial of a closed braid or of a link diagram. `jones --help` explains it.

use jones_polynomial::programs::options::{stop, stop_writing, Options};
use jones_polynomial::{
    components_of_closure, parse_braid_word, Diagram, Engine, Error, Jones, TemperleyLieb,
};
use std::collections::hash_map::{Entry, HashMap};
use std::io::{self, BufRead, Write};

const USAGE: &str = "\
Print the Jones polynomial of a link.

  jones --braid \"1 -2 1 -2\" [--strands N]    the closure of a braid word
  jones --pd \"X[1,4,2,5] X[3,6,4,1] ...\"     a planar diagram code
  jones --sig SIGNATURE                       a knot signature, as used by Regina
  jones --dt \"4 6 2\"                          the Dowker-Thistlethwaite code of a knot, as numbers or
                                              as letters (bca or cacbca); of the knot and its mirror
                                              image, the one whose first crossing is negative is taken
  jones --lines braid|pd|sig|dt               many links from standard input, one per line:
                                              `NAME N LETTERS...`, `NAME,CODE`, `NAME,SIGNATURE,...`
                                              or `NAME,CODE`
Options:
  --mod M       compute modulo M (from 2 to 2147483648) instead of over the integers
  --more        also print the number of components, the largest m with V = 1 modulo m, the numbers
                c_0, c_1, ... of the expansion in x = t + 1 (after the lowest power is divided out),
                and d, where |V(e^(i pi/3))|^2 = 3^d; d and m need integer coefficients
  --diagram     compute a braid closure from its diagram; on up to 5 strands the default is the quicker
                Temperley-Lieb algebra

The unknot has V = 1, and the braid word 1 1 1 gives the right-handed trefoil, t + t^3 - t^4.
Without --strands a braid has as few strands as its letters allow.
With --lines every output line is `NAME,LOWEST POWER|COEFFICIENTS`. A line that cannot be read or is too
large gives a message, and the program then ends with the exit code 1. Empty lines and lines that begin
with # or with `name,` are left out.
";

struct Calculator {
    engine: Engine,
    algebras: HashMap<usize, TemperleyLieb>,
    modulus: Option<u32>,
    use_diagram: bool,
}

impl Calculator {
    fn diagram(&mut self, diagram: &Diagram) -> Result<(Jones, usize), Error> {
        let jones = match self.modulus {
            Some(m) => self.engine.jones_mod(diagram, m)?,
            None => self.engine.jones(diagram)?,
        };
        Ok((jones, diagram.components()))
    }

    fn braid(&mut self, strands: Option<usize>, word: &[i32]) -> Result<(Jones, usize), Error> {
        let least = word.iter().map(|w| w.unsigned_abs() as usize + 1).max();
        let strands = strands.or(least).unwrap_or(1);
        // On up to 5 strands the algebra is quicker, on 6 or more the diagram.
        if self.use_diagram || strands > 5 {
            return self.diagram(&Diagram::from_braid(strands, word)?);
        }
        let components = components_of_closure(strands, word)?;
        let algebra = match self.algebras.entry(strands) {
            Entry::Occupied(entry) => entry.into_mut(),
            Entry::Vacant(entry) => entry.insert(TemperleyLieb::new(strands)?),
        };
        let jones = match self.modulus {
            Some(m) => algebra.jones_mod(word, m)?,
            None => algebra.jones(word)?,
        };
        Ok((jones, components))
    }

    fn line(&mut self, kind: &str, line: &str) -> Result<(String, Jones), String> {
        let text = |e: Error| e.to_string();
        if kind == "braid" {
            let mut words = line.split_whitespace();
            let name = words.next().unwrap_or("").to_string();
            let strands = words
                .next()
                .and_then(|w| w.parse().ok())
                .ok_or("the number of strands is missing")?;
            let word = parse_braid_word(&words.collect::<Vec<_>>().join(" ")).map_err(text)?;
            return Ok((name, self.braid(Some(strands), &word).map_err(text)?.0));
        }
        let (name, code) = line.split_once(',').ok_or("the line has no comma")?;
        let diagram = match kind {
            "pd" => Diagram::from_pd_text(code),
            "dt" => Diagram::from_dt_text(code),
            _ => Diagram::from_signature(code.split(',').next().unwrap_or("").trim()),
        };
        let jones = diagram.and_then(|d| self.diagram(&d)).map_err(text)?.0;
        Ok((name.to_string(), jones))
    }

    /// Compute all links of standard input. The answer tells whether every line could be used.
    fn lines(&mut self, kind: &str) -> io::Result<bool> {
        let mut out = io::BufWriter::new(io::stdout().lock());
        let mut all_good = true;
        for line in io::stdin().lock().split(b'\n') {
            let line = line.unwrap_or_else(|e| stop(&format!("cannot read the input: {e}")));
            let line = String::from_utf8_lossy(&line);
            if line.trim().is_empty() || line.starts_with('#') || line.starts_with("name,") {
                continue;
            }
            match self.line(kind, &line) {
                Ok((name, jones)) => writeln!(out, "{name},{}", jones.table_form())?,
                Err(message) => {
                    all_good = false;
                    let start: String = line.trim_end().chars().take(100).collect();
                    eprintln!("error in the line that begins with `{start}`: {message}");
                }
            }
        }
        out.flush()?;
        Ok(all_good)
    }
}

/// The text for the option --more.
fn more_text(jones: &Jones, components: usize, modulus: Option<u32>) -> String {
    let mut text = format!("components: {components}\n");
    text += &match (jones.expansion_at_minus_one(8), modulus) {
        (Some(c), None) => format!("expansion at t = -1: {c:?}\n"),
        (Some(c), Some(m)) => {
            let c: Vec<i128> = c.iter().map(|x| x.rem_euclid(m as i128)).collect();
            format!("expansion at t = -1: {c:?}\n")
        }
        (None, _) => "expansion at t = -1: the numbers are too large\n".into(),
    };
    if modulus.is_some() {
        return text;
    }
    text += &match jones.gcd_of_v_minus_one() {
        0 => "V = 1\n".to_string(),
        1 => "V is not 1 modulo any m of 2 or more\n".to_string(),
        g => format!("V = 1 modulo {g} and its divisors, and modulo nothing else\n"),
    };
    text += &match jones.lickorish_millett_d() {
        Some(d) => format!("d: {d}\n"),
        None => "d: not known, the numbers are too large\n".to_string(),
    };
    text
}

fn main() {
    let mut options = Options::from_command_line(USAGE);
    let modulus = options.number("--mod", 2, jones_polynomial::LARGEST_MODULUS as usize);
    let modulus = modulus.map(|m| m as u32);
    let braid = options.value("--braid");
    let pd = options.value("--pd");
    let sig = options.value("--sig");
    let dt = options.value("--dt");
    let lines = options.value("--lines");
    // These options are taken only where they have an effect. Anywhere else `finish` refuses them.
    let kind = lines.as_deref();
    let strands = match braid {
        Some(_) => options.number("--strands", 1, jones_polynomial::MAX_CROSSINGS),
        None => None,
    };
    let use_diagram = (braid.is_some() || kind == Some("braid")) && options.flag("--diagram");
    let more = kind.is_none() && options.flag("--more");
    if [&braid, &pd, &sig, &dt, &lines]
        .into_iter()
        .flatten()
        .count()
        != 1
    {
        options.fail("give exactly one of --braid, --pd, --sig, --dt and --lines");
    }
    options.finish();
    let mut calculator = Calculator {
        engine: Engine::new(),
        algebras: HashMap::new(),
        modulus,
        use_diagram,
    };

    if let Some(kind) = kind {
        if !["braid", "pd", "sig", "dt"].contains(&kind) {
            options.fail("--lines needs one of the words braid, pd, sig and dt");
        }
        match calculator.lines(kind) {
            Ok(all_good) => std::process::exit(!all_good as i32),
            Err(error) => stop_writing(&error),
        }
    }

    let result = if let Some(text) = &braid {
        parse_braid_word(text).and_then(|word| calculator.braid(strands, &word))
    } else if let Some(text) = &pd {
        Diagram::from_pd_text(text).and_then(|d| calculator.diagram(&d))
    } else if let Some(text) = &dt {
        Diagram::from_dt_text(text).and_then(|d| calculator.diagram(&d))
    } else {
        let signature = sig.as_deref().unwrap_or("").trim();
        Diagram::from_signature(signature).and_then(|d| calculator.diagram(&d))
    };
    let (jones, components) = result.unwrap_or_else(|error| options.fail(&error.to_string()));
    let mut text = format!("{jones}\n");
    if more {
        text += &more_text(&jones, components, modulus);
    }
    if let Err(error) = io::stdout().write_all(text.as_bytes()) {
        stop_writing(&error);
    }
}
