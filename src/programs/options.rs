//! Reading the command line.

use std::io::{self, Write};

/// The arguments that have not been used yet.
pub struct Options {
    rest: Vec<String>,
}

/// Print a message about a failure that has nothing to do with the arguments, and end the program.
pub fn stop(message: &str) -> ! {
    eprintln!("error: {message}");
    std::process::exit(1)
}

/// End the program because its output cannot be written.
pub fn stop_writing(error: &io::Error) -> ! {
    if error.kind() == io::ErrorKind::BrokenPipe {
        // The reader of the output, for example the program `head`, wants no more of it.
        std::process::exit(1)
    }
    stop(&error.to_string())
}

impl Options {
    /// Take the command line. With --help or -h, or without any argument, the help text is printed.
    pub fn from_command_line(usage: &str) -> Options {
        let rest: Vec<String> = std::env::args_os()
            .skip(1)
            .map(|a| {
                a.into_string()
                    .unwrap_or_else(|a| stop(&format!("the argument {a:?} is not valid text")))
            })
            .collect();
        if rest.is_empty() || rest.iter().any(|a| a == "--help" || a == "-h") {
            if let Err(error) = io::stdout().write_all(usage.as_bytes()) {
                stop_writing(&error);
            }
            std::process::exit(0);
        }
        Options { rest }
    }

    /// Print a message about wrong arguments and end the program.
    pub fn fail(&self, message: &str) -> ! {
        eprintln!("error: {message}\nRun the program with --help to see how it is used.");
        std::process::exit(2)
    }

    /// Is this option without a value present?
    pub fn flag(&mut self, name: &str) -> bool {
        let place = self.rest.iter().position(|a| a == name);
        place.map(|i| self.rest.remove(i)).is_some()
    }

    /// The value that follows this option.
    pub fn value(&mut self, name: &str) -> Option<String> {
        let i = self.rest.iter().position(|a| a == name)?;
        if i + 1 == self.rest.len() {
            self.fail(&format!("{name} needs a value"));
        }
        self.rest.remove(i);
        Some(self.rest.remove(i))
    }

    /// The number that follows this option. It has to lie in the given range.
    pub fn number(&mut self, name: &str, smallest: usize, largest: usize) -> Option<usize> {
        let text = self.value(name)?;
        match text.parse() {
            Ok(number) if (smallest..=largest).contains(&number) => Some(number),
            _ => self.fail(&format!(
                "{name} needs a whole number from {smallest} to {largest}, not `{text}`"
            )),
        }
    }

    /// Everything must have been used by now.
    pub fn finish(&self) {
        if let Some(argument) = self.rest.first() {
            self.fail(&format!(
                "the argument `{argument}` is not known or has no effect here"
            ));
        }
    }
}
