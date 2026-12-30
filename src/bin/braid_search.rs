//! Go through all braid words of a given length and print those whose closure has a property.
//! `braid-search --help` explains it.

use jones_polynomial::programs::options::{stop, stop_writing, Options};
use jones_polynomial::programs::table::{Block, Output};
use jones_polynomial::search::{Class, Coefficients, Counts, Leaf, Search};
use jones_polynomial::{Error, Jones, TemperleyLieb, LARGEST_MODULUS};
use std::collections::HashMap;
use std::sync::Mutex;

const USAGE: &str = "\
Go through all braid words with a given number of letters, up to rotation, exchange of commuting
neighbours, reading backwards, turning the braid over, and mirror image, and print the closures whose
Jones polynomial V has a property.

  braid-search --strands N --length L --property PROPERTY [options]

Properties:
  one:M         V = 1 modulo M, but V is not 1
  unit:M        V = t^k or -t^k modulo M, but V is not t^k or -t^k
  span:S:M      V modulo M has highest power minus lowest power at most S
  all           every word, with V over the integers; at most 60 letters and strands together
Options:
  --links           visit all closures, not only knots
  --class CLASS     visit only words that act trivially on 3-colourings, on 2 to 5 strands:
                    `trivial` (exponent sum divisible by 3) or `chen` (not divisible by 3)
  --threads N       the number of worker threads (default 1)
  --parts P         cut the search into P parts (default 256)
  --only FIRST/STEP do only the parts FIRST, FIRST + STEP, ..., to share a search among computers;
                    FIRST is from 0 to STEP - 1
  --out FILE        write to FILE instead of standard output. If the run is stopped, start it again
                    with the same arguments, and it goes on where it was
Every output line is `COUNT,LOWEST POWER|COEFFICIENTS,WORD`. Within one part, words with the same
polynomial share a line with one of the words and the number of words. For span the polynomial is
the one modulo M, otherwise it is the one over the integers.
A class of words that differ only by the changes above may be visited more than once. It may be missed
when one of its words has a letter next to its inverse, because a word that is two letters shorter then
has the same closure. To cover all closed braids up to a length, search the shorter lengths as well.
";

#[derive(Clone, Copy)]
enum Property {
    One(u32),
    Unit(u32),
    Span(usize, u32),
    All,
}

fn parse_property(text: &str) -> Option<Property> {
    let fields: Vec<&str> = text.split(':').collect();
    let modulus = |m: &str| m.parse().ok().filter(|m| (2..=LARGEST_MODULUS).contains(m));
    Some(match fields[..] {
        ["one", m] => Property::One(modulus(m)?),
        ["unit", m] => Property::Unit(modulus(m)?),
        ["span", s, m] => Property::Span(s.parse().ok()?, modulus(m)?),
        ["all"] => Property::All,
        _ => return None,
    })
}

type Found = HashMap<Jones, (u64, Vec<i32>)>;

/// Search one part and collect the polynomials with the property.
fn search_part(
    search: &Search,
    algebra: &TemperleyLieb,
    part: usize,
    property: Property,
) -> Result<(Counts, Found), Error> {
    let mut found = Found::new();
    let mut failure = None;
    let coefficients = match property {
        Property::One(m) | Property::Unit(m) | Property::Span(_, m) => Coefficients::Modulo(m),
        Property::All => Coefficients::Integers,
    };
    // The polynomial to report for a visited word, if the word has the property.
    let wanted = |leaf: &Leaf| -> Result<Option<Jones>, Error> {
        let keep = match property {
            Property::One(m) => leaf.terms() == 1 && leaf.jones().is_one_mod(m)?,
            Property::Unit(m) => leaf.terms() == 1 && leaf.jones().unit_mod(m)?.is_some(),
            Property::Span(largest, _) => leaf.span() <= largest,
            Property::All => true,
        };
        if !keep {
            return Ok(None);
        }
        Ok(match property {
            Property::Span(..) | Property::All => Some(leaf.jones()),
            Property::One(_) => Some(algebra.jones(&leaf.word())?).filter(|v| *v != Jones::one()),
            Property::Unit(_) => Some(algebra.jones(&leaf.word())?).filter(|v| v.span() > 0),
        })
    };
    let counts = search.run(coefficients, part, |leaf| match wanted(leaf) {
        Ok(Some(jones)) => found.entry(jones).or_insert_with(|| (0, leaf.word())).0 += 1,
        Ok(None) => {}
        Err(error) => failure = Some(error),
    })?;
    failure.map_or(Ok((counts, found)), Err)
}

fn main() {
    let mut options = Options::from_command_line(USAGE);
    let strands = options.number("--strands", 2, 10);
    let length = options.number("--length", 2, 58);
    let (Some(strands), Some(length)) = (strands, length) else {
        options.fail("--strands and --length are needed")
    };
    if length + strands > 60 {
        options.fail("the number of letters and the number of strands may be at most 60 together");
    }
    let Some(property_text) = options.value("--property") else {
        options.fail("--property is missing")
    };
    let Some(property) = parse_property(&property_text) else {
        options.fail(&format!("the property `{property_text}` is not known"))
    };
    let links = options.flag("--links");
    let class_text = options.value("--class");
    let threads = options.number("--threads", 1, 1024).unwrap_or(1);
    let parts = options.number("--parts", 1, 1_000_000).unwrap_or(256);
    let (first, step) = match options.value("--only") {
        None => (0, 1),
        Some(text) => match text.split_once('/').map(|(a, b)| (a.parse(), b.parse())) {
            Some((Ok(first), Ok(step))) if first < step => (first, step),
            _ => options
                .fail("--only needs two numbers such as 0/28, the first smaller than the second"),
        },
    };
    let out = options.value("--out");
    options.finish();
    let prepare = || -> Result<Search, Error> {
        let mut search = Search::new(strands, length)?.parts(parts)?;
        if links {
            search = search.all_links();
        }
        match class_text.as_deref() {
            None => Ok(search),
            Some("trivial") => search.class(Class::Trivial),
            Some("chen") => search.class(Class::Chen),
            Some(_) => options.fail("--class must be trivial or chen"),
        }
    };
    let search = prepare().unwrap_or_else(|error| options.fail(&error.to_string()));
    let algebra =
        TemperleyLieb::new(strands).unwrap_or_else(|error| options.fail(&error.to_string()));
    let output = match out {
        None => Output::standard(),
        Some(path) => {
            let task = format!(
                "braid-search strands {strands} length {length} {property_text} class {} links {links} parts {parts}",
                class_text.as_deref().unwrap_or("none")
            );
            Output::file(&path, &task).unwrap_or_else(|message| stop(&message))
        }
    };
    if output.finished_blocks() > 0 {
        eprintln!(
            "continuing: {} parts are finished already",
            output.finished_blocks()
        );
    }

    let totals = Mutex::new(Counts::default());
    let started = std::time::Instant::now();
    let work = |_: &mut (), part: usize, _: (), out: &mut Vec<u8>| {
        let (counts, found) = search_part(&search, &algebra, part, property)
            .unwrap_or_else(|error| stop(&error.to_string()));
        let mut lines: Vec<_> = found.into_iter().collect();
        lines.sort_by(|a, b| a.1 .1.cmp(&b.1 .1));
        for (jones, (count, word)) in lines {
            let word: Vec<String> = word.iter().map(|w| w.to_string()).collect();
            let line = format!("{count},{},{}\n", jones.table_form(), word.join(" "));
            out.extend_from_slice(line.as_bytes());
        }
        let mut totals = totals.lock().expect("no worker fails while it adds up");
        totals.words += counts.words;
        totals.visited += counts.visited;
        format!("words {} visited {}", counts.words, counts.visited)
    };
    let blocks = (first..parts).step_by(step).map(|number| Block {
        number,
        checksum: None,
        input: (),
    });
    if let Err(error) = output.run(threads, blocks, || (), work) {
        stop_writing(&error);
    }
    let totals = totals.into_inner().expect("all workers have ended well");
    eprintln!(
        "finished: {} words in this run, {} polynomials computed, {:.1} seconds",
        totals.words,
        totals.visited,
        started.elapsed().as_secs_f64()
    );
}
