//! Go through a table of knots and print those whose Jones polynomial has a requested property.
//! `scan --help` explains it.

use jones_polynomial::programs::half_as_text;
use jones_polynomial::programs::options::{stop, stop_writing, Options};
use jones_polynomial::programs::table::{checksum, Block, Output};
use jones_polynomial::{Diagram, Engine, Error, Jones, LARGEST_MODULUS};
use std::cell::RefCell;
use std::io::{BufRead, Write};
use std::sync::Mutex;

const USAGE: &str = "\
Read a table of knots or links from standard input and print those with a requested property.

  bzcat TABLE.csv.bz2 | scan --property PROPERTY [options]
  zcat CODES.gz | scan --format dt --property PROPERTY [options]

Every input line is `NAME,CODE,...`. With --format dt it can also be a code alone, which then serves
as the name too. Properties:
  one:M         V = 1 modulo M
  one:any       V = 1 modulo some m of 2 or more, but V is not 1
  unit:M        V = t^k or -t^k modulo M
  special       the records of one:any, and those where V has only one coefficient that is not
                divisible by some m of 2 or more
  all           every knot, with its polynomial
Options:
  --format FORMAT   sig: the code is a knot signature (this is the default); pd: a planar diagram code;
                    dt: the Dowker-Thistlethwaite code of a knot in letters, for example cacbca or bca
  --threads N       the number of worker threads (default 1)
  --out FILE        write to FILE instead of standard output. If the run is stopped, start it again
                    with the same input and arguments, and it goes on where it was
  --block N         the number of lines in one block of work (default 20000)
Output lines:
  one:M, unit:M and all: NAME,LOWEST POWER|COEFFICIENTS
  one:any and special:   NAME,CODE,KIND,M,POWER,LOWEST POWER|COEFFICIENTS
Lines that cannot be read or whose links are too large are counted and reported at the end, with the
first of them as an example. Empty lines and lines that begin with # or with `name,` are left out.
With --out, blocks are separated by lines that begin with #. The results of a block come in the order
of the input, but the blocks come in the order in which they are finished.
";

#[derive(Clone, Copy)]
enum Property {
    One(u32),
    Unit(u32),
    OneAny,
    Special,
    All,
}

fn parse_property(text: &str) -> Option<Property> {
    let modulus = |m: &str| m.parse().ok().filter(|m| (2..=LARGEST_MODULUS).contains(m));
    Some(match text.split_once(':') {
        Some(("one", "any")) => Property::OneAny,
        Some(("one", m)) => Property::One(modulus(m)?),
        Some(("unit", m)) => Property::Unit(modulus(m)?),
        None if text == "special" => Property::Special,
        None if text == "all" => Property::All,
        _ => return None,
    })
}

/// The ways in which the knots can be written.
#[derive(Clone, Copy, PartialEq)]
enum Format {
    Signature,
    PlanarDiagram,
    DowkerThistlethwaite,
}

/// The output lines for one knot.
fn records(property: Property, name: &str, code: &str, jones: &Jones) -> Result<String, Error> {
    let form = || jones.table_form();
    let plain = |wanted: bool| {
        if wanted {
            format!("{name},{}\n", form())
        } else {
            String::new()
        }
    };
    Ok(match property {
        Property::One(m) => plain(jones.is_one_mod(m)?),
        Property::Unit(m) => plain(jones.unit_mod(m)?.is_some()),
        Property::All => plain(true),
        Property::OneAny | Property::Special => {
            let mut text = String::new();
            // The number 0 means V = 1, which is not a finding.
            let g = jones.gcd_of_v_minus_one();
            if g >= 2 {
                text += &format!("{name},{code},one,{g},0,{}\n", form());
            }
            if let Property::Special = property {
                for (twice_power, m) in jones.single_terms() {
                    // The constant term of a polynomial that is 1 modulo m is already reported.
                    if twice_power != 0 || g < 2 {
                        let power = half_as_text(twice_power);
                        text += &format!("{name},{code},single term,{m},{power},{}\n", form());
                    }
                }
            }
            text
        }
    })
}

/// Read one line and give the records for it.
fn handle(
    engine: &mut Engine,
    property: Property,
    format: Format,
    line: &[u8],
) -> Result<String, String> {
    let line = std::str::from_utf8(line).map_err(|e| e.to_string())?;
    let (name, rest) = match line.split_once(',') {
        Some(parts) => parts,
        // A Dowker-Thistlethwaite code without a name is its own name.
        None if format == Format::DowkerThistlethwaite => (line.trim(), line),
        None => return Err("the line has no comma".into()),
    };
    let code = if format == Format::PlanarDiagram {
        rest.trim()
    } else {
        rest.split(',').next().unwrap_or("").trim()
    };
    let diagram = match format {
        Format::Signature => Diagram::from_signature(code),
        Format::PlanarDiagram => Diagram::from_pd_text(code),
        // A code of numbers can have commas inside, and then only a part of it would be read.
        Format::DowkerThistlethwaite if !code.starts_with(|c: char| c.is_ascii_alphabetic()) => {
            return Err("the code has to be written in letters".into())
        }
        Format::DowkerThistlethwaite => Diagram::from_dt_text(code),
    };
    diagram
        .and_then(|d| engine.jones(&d))
        .and_then(|jones| records(property, name, code, &jones))
        .map_err(|e| e.to_string())
}

#[derive(Default)]
struct Totals {
    lines: u64,
    unreadable: u64,
    example: Option<String>,
}

fn main() {
    let mut options = Options::from_command_line(USAGE);
    let Some(property_text) = options.value("--property") else {
        options.fail("--property is missing")
    };
    let Some(property) = parse_property(&property_text) else {
        options.fail(&format!("the property `{property_text}` is not known"))
    };
    let format_text = options.value("--format").unwrap_or("sig".into());
    let format = match format_text.as_str() {
        "sig" => Format::Signature,
        "pd" => Format::PlanarDiagram,
        "dt" => Format::DowkerThistlethwaite,
        _ => options.fail("--format must be sig, pd or dt"),
    };
    let threads = options.number("--threads", 1, 1024).unwrap_or(1);
    let block_lines = options.number("--block", 1, 100_000_000).unwrap_or(20_000);
    let out = options.value("--out");
    options.finish();
    let output = match out {
        None => Output::standard(),
        Some(path) => Output::file(
            &path,
            &format!("scan {property_text} {format_text} blocks of {block_lines} lines"),
        )
        .unwrap_or_else(|message| stop(&message)),
    };
    if output.finished_blocks() > 0 {
        eprintln!(
            "continuing: {} blocks are finished already",
            output.finished_blocks()
        );
    }

    // The input is cut into blocks of whole lines, kept as one piece of text each.
    let mut input = std::io::stdin().lock();
    let read_error = RefCell::new(None);
    let mut next_number = 0;
    let blocks = std::iter::from_fn(|| {
        let mut text = Vec::new();
        for _ in 0..block_lines {
            match input.read_until(b'\n', &mut text) {
                Ok(0) => break,
                Ok(_) => {}
                Err(error) => {
                    // The block is incomplete, so it is not handed out.
                    *read_error.borrow_mut() = Some(error);
                    return None;
                }
            }
        }
        if text.is_empty() {
            return None;
        }
        let number = next_number;
        next_number += 1;
        Some(Block {
            number,
            checksum: Some(checksum(&text)),
            input: text,
        })
    })
    .fuse();

    let totals = Mutex::new(Totals::default());
    let started = std::time::Instant::now();
    let work = |engine: &mut Engine, _: usize, text: Vec<u8>, out: &mut Vec<u8>| {
        let mut here = Totals::default();
        for line in text.split(|&b| b == b'\n') {
            if line.trim_ascii().is_empty() || line.starts_with(b"name,") || line.starts_with(b"#")
            {
                continue;
            }
            here.lines += 1;
            match handle(engine, property, format, line) {
                Ok(text) => out.extend_from_slice(text.as_bytes()),
                Err(message) => {
                    here.unreadable += 1;
                    here.example.get_or_insert_with(|| {
                        let line = String::from_utf8_lossy(line);
                        let start: String = line.trim_end().chars().take(100).collect();
                        format!("`{start}`: {message}")
                    });
                }
            }
        }
        let summary = format!("knots {} unreadable {}", here.lines, here.unreadable);
        let mut totals = totals.lock().expect("no worker fails while it adds up");
        totals.lines += here.lines;
        totals.unreadable += here.unreadable;
        totals.example = totals.example.take().or(here.example);
        summary
    };
    let result = output.run(threads, blocks, Engine::new, work);
    if let Some(error) = read_error.take() {
        stop(&format!("cannot read the input: {error}"));
    }
    if let Err(error) = result {
        stop_writing(&error);
    }
    let totals = totals.into_inner().expect("all workers have ended well");
    let mut report = std::io::stderr();
    let _ = writeln!(
        report,
        "finished: {} lines read in this run, {} of them not usable, {:.1} seconds",
        totals.lines,
        totals.unreadable,
        started.elapsed().as_secs_f64()
    );
    if let Some(example) = totals.example {
        let _ = writeln!(report, "an example of a line that is not usable: {example}");
    }
}
