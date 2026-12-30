//! Do numbered blocks of work in parallel and write the results so that a stopped run can go on.
//!
//! The output of a block is written in one piece and is followed by a line `#block NUMBER done ...`.
//! When a run starts with an existing output file, everything after the last such line is removed,
//! and the blocks that have their line are not done again. Blocks are written in the order in which
//! they finish.
//!
//! The first line of the file names the task, and a file of another task is refused. A block that
//! comes from an input file also has a checksum of its input in its line. A run that goes on with a
//! different input stops with an error instead of mixing the results of the two.

use std::collections::HashMap;
use std::fs::{File, OpenOptions, TryLockError};
use std::io::{self, Read, Seek, SeekFrom, Write};
use std::sync::mpsc::{channel, sync_channel};
use std::sync::{Arc, Mutex};

/// Where the results go.
pub struct Output {
    file: Option<File>,
    /// The finished blocks, each with the text that follows the word `done` in its line.
    done: HashMap<usize, String>,
}

/// One piece of work.
pub struct Block<B> {
    /// The blocks are told apart by their numbers.
    pub number: usize,
    /// A checksum of the input, if there is one.
    pub checksum: Option<u64>,
    /// What the work needs.
    pub input: B,
}

/// The checksum FNV-1a with 64 bits. It finds accidental changes, not intended ones.
pub fn checksum(text: &[u8]) -> u64 {
    text.iter().fold(0xcbf2_9ce4_8422_2325, |hash, &byte| {
        (hash ^ byte as u64).wrapping_mul(0x0000_0100_0000_01b3)
    })
}

/// The end of the line of a block.
fn input_mark(checksum: Option<u64>) -> String {
    checksum.map_or(String::new(), |c| format!(" input {c:016x}"))
}

impl Output {
    /// Write to standard output. Such a run cannot be continued, and has no `#` lines.
    pub fn standard() -> Output {
        Output {
            file: None,
            done: HashMap::new(),
        }
    }

    /// Write to a file, and continue it if it exists. `task` describes the work in one line.
    ///
    /// A file that was not started for this task is refused and left as it is, and so is a file that
    /// another running program is writing.
    pub fn file(path: &str, task: &str) -> Result<Output, String> {
        let explain = |e: io::Error| format!("{path}: {e}");
        let mut file = OpenOptions::new()
            .read(true)
            .write(true)
            .create(true)
            .truncate(false)
            .open(path)
            .map_err(explain)?;
        if !file.metadata().map_err(explain)?.is_file() {
            return Err(format!("{path} is not an ordinary file"));
        }
        // Some network file systems have no locks. Then the run goes on without one.
        if let Err(TryLockError::WouldBlock) = file.try_lock() {
            return Err(format!("{path} is being written by another program"));
        }
        let mut content = Vec::new();
        file.read_to_end(&mut content).map_err(explain)?;
        let first_line = format!("#task {task}\n");
        let mut keep = 0;
        let mut done = HashMap::new();
        if content.starts_with(first_line.as_bytes()) {
            let mut end = 0;
            for line in content.split_inclusive(|&b| b == b'\n') {
                end += line.len();
                if end == first_line.len() {
                    keep = end;
                }
                if !line.starts_with(b"#block ") || !line.ends_with(b"\n") {
                    continue;
                }
                let text = String::from_utf8_lossy(line);
                let entry = text["#block ".len()..]
                    .trim_end()
                    .split_once(" done")
                    .and_then(|(number, rest)| Some((number.parse().ok()?, rest.to_string())));
                let Some((number, rest)) = entry else {
                    return Err(format!("{path} holds a damaged line: {}", text.trim_end()));
                };
                done.insert(number, rest);
                keep = end;
            }
        } else if !first_line.as_bytes().starts_with(&content) {
            // A run that was stopped at once can leave a part of the first line, but nothing else.
            return Err(format!(
                "{path} exists and was not written by this task: {task}"
            ));
        }
        file.set_len(keep as u64).map_err(explain)?;
        file.seek(SeekFrom::Start(keep as u64)).map_err(explain)?;
        if keep == 0 {
            file.write_all(first_line.as_bytes()).map_err(explain)?;
        }
        Ok(Output {
            file: Some(file),
            done,
        })
    }

    /// The number of blocks that an earlier run has finished.
    pub fn finished_blocks(&self) -> usize {
        self.done.len()
    }

    /// Do all blocks that are not done yet.
    ///
    /// `blocks` gives the blocks and runs in the calling thread. Each of the `threads` workers makes
    /// itself a tool with `prepare` (a place for reusable memory), and `work` appends the results of a
    /// block to a text and returns a summary for its `#block` line.
    ///
    /// Returns an error when the output cannot be written or when the finished blocks of the file
    /// belong to another input.
    pub fn run<B: Send, T>(
        self,
        threads: usize,
        blocks: impl Iterator<Item = Block<B>>,
        prepare: impl Fn() -> T + Sync,
        work: impl Fn(&mut T, usize, B, &mut Vec<u8>) -> String + Sync,
    ) -> io::Result<()> {
        let Output { file, mut done } = self;
        // The queue is short, so the reader does not get far ahead of the workers.
        let (give, take) = sync_channel::<Block<B>>(2 * threads);
        let take = Arc::new(Mutex::new(take));
        let (report, results) = channel::<(String, Vec<u8>)>();
        std::thread::scope(|scope| {
            for _ in 0..threads {
                let (report, take) = (report.clone(), take.clone());
                let (prepare, work) = (&prepare, &work);
                scope.spawn(move || {
                    let mut tool = prepare();
                    loop {
                        let next = take.lock().expect("no worker fails while it waits").recv();
                        let Ok(block) = next else { break };
                        let mut text = Vec::new();
                        let summary = work(&mut tool, block.number, block.input, &mut text);
                        let mark = input_mark(block.checksum);
                        let line = format!("#block {} done {summary}{mark}\n", block.number);
                        if report.send((line, text)).is_err() {
                            break;
                        }
                    }
                });
            }
            drop(report);
            // Now only the workers hold the end of the queue. When they have all stopped, for example
            // because the disk is full, `give.send` fails instead of waiting for ever.
            drop(take);
            let writer = scope.spawn(move || -> io::Result<()> {
                let mut file = file;
                for (line, mut text) in results {
                    match &mut file {
                        Some(file) => {
                            text.extend_from_slice(line.as_bytes());
                            file.write_all(&text)?;
                        }
                        None => io::stdout().write_all(&text)?,
                    }
                }
                io::stdout().flush()
            });
            let mut mismatch = None;
            for block in blocks {
                if let Some(rest) = done.remove(&block.number) {
                    if !rest.ends_with(&input_mark(block.checksum)) {
                        mismatch = Some(format!(
                            "block {} of the output file was made from a different input",
                            block.number
                        ));
                        break;
                    }
                } else if give.send(block).is_err() {
                    break;
                }
            }
            drop(give);
            writer.join().expect("the writing thread does not fail")?;
            if mismatch.is_none() && done.values().any(|rest| rest.contains(" input ")) {
                mismatch =
                    Some("the output file holds results for more input than there is now".into());
            }
            match mismatch {
                Some(message) => Err(io::Error::other(message)),
                None => Ok(()),
            }
        })
    }
}
