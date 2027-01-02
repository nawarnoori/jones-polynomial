//! Checks of the three programs: their output, their messages, and stopped runs that go on.

use std::io::Write;
use std::path::PathBuf;
use std::process::{Command, Output, Stdio};

const JONES: &str = env!("CARGO_BIN_EXE_jones");
const SCAN: &str = env!("CARGO_BIN_EXE_scan");
const SEARCH: &str = env!("CARGO_BIN_EXE_braid-search");

/// The knot 17nh_1956596 of B. A. Burton's census.
const KNOT_17: &str = "rabcdefgahijklhmndckjnopeblimqgfpoqNOwUYc-l14-p";

/// The Dowker-Thistlethwaite code of the same knot.
const CODE_17: &str = "nJFAgoBMPCdQHkIeL";

fn run(program: &str, arguments: &[&str], input: &str) -> Output {
    let mut child = Command::new(program)
        .args(arguments)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    // A program that refuses its arguments does not read its input, so a failure here is no error.
    let _ = child.stdin.take().unwrap().write_all(input.as_bytes());
    child.wait_with_output().unwrap()
}

/// Run a program that has to succeed, and give its output.
fn output(program: &str, arguments: &[&str], input: &str) -> String {
    let result = run(program, arguments, input);
    let message = String::from_utf8_lossy(&result.stderr).to_string();
    assert!(result.status.success(), "{arguments:?}: {message}");
    String::from_utf8(result.stdout).unwrap()
}

/// Run a program that has to end with an error message, and give the message.
fn failure(program: &str, arguments: &[&str], input: &str) -> String {
    let result = run(program, arguments, input);
    let message = String::from_utf8_lossy(&result.stderr).to_string();
    assert!(
        matches!(result.status.code(), Some(1 | 2)),
        "{arguments:?}: {message}"
    );
    assert!(message.contains("error"), "{message}");
    assert!(!message.contains("panicked"), "{message}");
    message
}

/// A file name that no other test uses. The file does not exist at first.
struct TestFile(PathBuf);

impl TestFile {
    fn new(name: &str) -> TestFile {
        let name = format!("jones-polynomial-test-{}-{name}", std::process::id());
        let file = TestFile(std::env::temp_dir().join(name));
        let _ = std::fs::remove_file(&file.0);
        file
    }
    fn name(&self) -> &str {
        self.0.to_str().unwrap()
    }
    fn read(&self) -> String {
        std::fs::read_to_string(&self.0).unwrap()
    }
    fn sorted_lines(&self) -> Vec<String> {
        let mut lines: Vec<String> = self.read().lines().map(String::from).collect();
        lines.sort();
        lines
    }
}

impl Drop for TestFile {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.0);
    }
}

#[test]
fn jones_prints_single_links() {
    let show = |arguments: &[&str]| output(JONES, arguments, "");
    assert_eq!(show(&["--braid", "1 1 1"]), "t + t^3 - t^4\n");
    assert_eq!(show(&["--braid", "1 1 1", "--diagram"]), "t + t^3 - t^4\n");
    assert_eq!(show(&["--braid", "1 1 1", "--mod", "2"]), "t + t^3 + t^4\n");
    assert_eq!(show(&["--dt", "4 6 2"]), "-t^-4 + t^-3 + t^-1\n");
    assert_eq!(
        show(&["--braid", "", "--strands", "2"]),
        "-t^(-1/2) - t^(1/2)\n"
    );
    assert_eq!(
        show(&["--sig", KNOT_17, "--more"]),
        "1 - 5t + 15t^2 - 30t^3 + 45t^4 - 55t^5 + 60t^6 - 55t^7 + 45t^8 - 30t^9 + 15t^10 - 5t^11\n\
         components: 1\n\
         expansion at t = -1: [361, -2160, 6270, -11550, 14875, -13960, 9685, -4945]\n\
         V = 1 modulo 5 and its divisors, and modulo nothing else\n\
         d: 0\n"
    );
}

#[test]
fn jones_reads_lists() {
    let braids = "# a remark\n\ntrefoil 2 1 1 1\r\nhopf 2 1 1\n";
    assert_eq!(
        output(JONES, &["--lines", "braid"], braids),
        "trefoil,1|1 0 1 -1\nhopf,1/2|-1 0 -1\n"
    );
    assert_eq!(
        output(JONES, &["--lines", "dt"], "trefoil,bca\n"),
        "trefoil,-4|-1 1 0 1\n"
    );
    // A bad line gives a message, and the good lines are still computed.
    let result = run(JONES, &["--lines", "braid"], "bad 2 1 5\ngood 2 1\n");
    assert_eq!(result.status.code(), Some(1));
    assert_eq!(result.stdout, b"good,0|1\n");
    assert!(String::from_utf8_lossy(&result.stderr).contains("bad 2 1 5"));
}

#[test]
fn wrong_arguments_give_messages() {
    for arguments in [
        &["--braid", "s1^2"][..],
        &["--braid", "1", "--mod", "1"],
        &["--braid", "1", "--mod", "4294967296"],
        &["--braid", "1", "--strands", "0"],
        &["--braid", "5", "--strands", "3"],
        &["--braid", "1", "--pd", "1 1 2 2"],
        &["--pd", "X[1,2,1,2]"],
        &["--dt", "4 6 2 10 12 8"],
        &["--dt", "4 6 2", "--sig", "a"],
        &["--pd", "1 1 2 2", "--strands", "3"],
        &["--lines", "braid", "--more"],
        &["--lines", "words"],
        &["--braid"],
        &["--unknown"],
    ] {
        failure(JONES, arguments, "");
    }
    for arguments in [
        &["--threads", "2"][..],
        &["--property", "one:1"],
        &["--property", "all", "--threads", "0"],
        &["--property", "all", "--format", "gauss"],
    ] {
        failure(SCAN, arguments, "");
    }
    let common = ["--strands", "3", "--length", "6", "--property", "all"];
    for more in [
        &["--class", "chen"][..],
        &["--class", "other"],
        &["--parts", "0"],
        &["--only", "3/2"],
        &["--strands", "4"],
    ] {
        failure(SEARCH, &[&common[..], more].concat(), "");
    }
    let long = ["--strands", "3", "--length", "58", "--property", "all"];
    failure(SEARCH, &long, "");
}

#[test]
fn scan_finds_the_properties() {
    let table = format!("name,knot_sig\n17nh_1956596,{KNOT_17},more\nunknot,a\nbad,xyz\n");
    let v = "1 -5 15 -30 45 -55 60 -55 45 -30 15 -5";
    let scan = |property| output(SCAN, &["--property", property], &table);
    assert_eq!(scan("one:5"), format!("17nh_1956596,0|{v}\nunknot,0|1\n"));
    assert_eq!(scan("one:7"), "unknot,0|1\n");
    assert_eq!(scan("all"), scan("one:5"));
    let record = format!("17nh_1956596,{KNOT_17},one,5,0,0|{v}\n");
    assert_eq!(scan("one:any"), record);
    assert_eq!(scan("special"), record);
    let result = run(SCAN, &["--property", "all"], &table);
    let message = String::from_utf8_lossy(&result.stderr).to_string();
    assert!(
        message.contains("3 lines read in this run, 1 of them not usable"),
        "{message}"
    );
    assert!(message.contains("`bad,xyz`"), "{message}");
    // Planar diagram codes contain commas, and links with two components have half powers.
    let codes = "hopf,X[2,4,3,1] X[4,2,1,3]\n";
    let arguments = ["--format", "pd", "--property", "all"];
    assert_eq!(output(SCAN, &arguments, codes), "hopf,1/2|-1 0 -1\n");
    // Dowker-Thistlethwaite codes come alone or after a name. The second line has Windows line ends.
    let codes = "# remark\ncacbca\r\nfigure eight,bcda,more\nbcb\n4,2,6\n";
    let arguments = ["--format", "dt", "--property", "all"];
    assert_eq!(
        output(SCAN, &arguments, codes),
        "cacbca,-4|-1 1 0 1\nfigure eight,-2|1 -1 1 -1 1\n"
    );
    let arguments = ["--format", "dt", "--property", "special"];
    let found = output(SCAN, &arguments, &format!("{CODE_17}\ncacbca\n"));
    let record = format!("{CODE_17},{CODE_17},one,5,0,");
    assert!(
        found.starts_with(&record) && found.lines().count() == 1,
        "{found}"
    );
}

/// A run that was cut off anywhere goes on and ends with the same results.
#[test]
fn stopped_runs_go_on() {
    let table: String = (0..60).map(|i| format!("k{i},{KNOT_17}\n")).collect();
    let file = TestFile::new("scan");
    let scan = [
        "--property",
        "all",
        "--block",
        "7",
        "--threads",
        "3",
        "--out",
        file.name(),
    ];
    let search_file = TestFile::new("search");
    let search = [
        "--strands",
        "3",
        "--length",
        "8",
        "--property",
        "all",
        "--parts",
        "9",
        "--out",
        search_file.name(),
    ];
    for (program, arguments, input, file) in [
        (SCAN, &scan[..], table.as_str(), &file),
        (SEARCH, &search[..], "", &search_file),
    ] {
        output(program, arguments, input);
        let complete = file.sorted_lines();
        let text = file.read();
        for keep in [
            0,
            3,
            40,
            text.len() / 3,
            text.len() / 2,
            text.len() - 1,
            text.len(),
        ] {
            std::fs::write(&file.0, &text[..keep]).unwrap();
            output(program, arguments, input);
            assert_eq!(file.sorted_lines(), complete, "after {keep} bytes");
        }
    }
}

/// A file with other content, with another task or with results for another input is refused.
#[test]
fn files_of_other_runs_are_refused() {
    let line = format!("k,{KNOT_17}\n");
    let file = TestFile::new("other");
    let scan = |property, input: &str| {
        let arguments = ["--property", property, "--block", "4", "--out", file.name()];
        run(SCAN, &arguments, input).status.code()
    };
    // A file that has nothing to do with this program is not changed.
    for content in ["my notes", "my notes\nmore\n"] {
        std::fs::write(&file.0, content).unwrap();
        assert_eq!(scan("all", &line), Some(1));
        assert_eq!(file.read(), content);
    }
    std::fs::remove_file(&file.0).unwrap();
    // The first run sees 6 lines, so its second block is incomplete.
    assert_eq!(scan("all", &line.repeat(6)), Some(0));
    let content = file.read();
    assert_eq!(scan("one:5", &line.repeat(6)), Some(1));
    assert_eq!(scan("all", &line.repeat(20)), Some(1));
    assert_eq!(scan("all", &line.repeat(4)), Some(1));
    assert_eq!(scan("all", &line.repeat(6).replace('k', "l")), Some(1));
    assert_eq!(file.read(), content);
    assert_eq!(scan("all", &line.repeat(6)), Some(0));
    assert_eq!(file.read(), content);
    // A damaged line of a block is reported.
    std::fs::write(&file.0, content.replace("#block 0", "#block ?")).unwrap();
    assert_eq!(scan("all", &line.repeat(6)), Some(1));
}

/// When the output is closed early, the program ends instead of waiting for ever.
#[test]
fn a_closed_output_ends_the_run() {
    let table = format!("k,{KNOT_17}\n").repeat(100_000);
    let mut child = Command::new(SCAN)
        .args(["--property", "all", "--block", "50"])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    drop(child.stdout.take());
    let _ = child.stdin.take().unwrap().write_all(table.as_bytes());
    let result = child.wait_with_output().unwrap();
    assert_eq!(result.status.code(), Some(1));
    assert!(result.stderr.is_empty());
}

#[test]
fn braid_search_finds_the_figure_eight_knot() {
    let common = ["--strands", "3", "--length", "4", "--parts", "1"];
    let search = |property| {
        output(
            SEARCH,
            &[&common[..], &["--property", property]].concat(),
            "",
        )
    };
    assert!(search("all").contains("-2|1 -1 1 -1 1,1 -2 1 -2\n"));
    assert_eq!(search("one:2"), "");
    // The parts together give the same words as the whole search.
    let count = |arguments: &[&str]| -> u64 {
        let common = ["--strands", "4", "--length", "7", "--property", "all"];
        output(SEARCH, &[&common[..], arguments].concat(), "")
            .lines()
            .map(|line| line.split(',').next().unwrap().parse::<u64>().unwrap())
            .sum()
    };
    let whole = count(&["--parts", "1"]);
    assert!(whole > 0);
    assert_eq!(count(&["--parts", "10", "--threads", "4"]), whole);
    let shared = |only| count(&["--parts", "10", "--only", only]);
    assert_eq!(shared("0/3") + shared("1/3") + shared("2/3"), whole);
}
