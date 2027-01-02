# Changes

## Unreleased

- The README of version 0.2.0 said that Regina checked "all 275,869 knots" that the run over the knots with 20 crossings reported. These are 275,869 records of 275,836 knots. The sentence is corrected; the code is unchanged.

## 0.2.0, 2 January 2027

- Dowker–Thistlethwaite codes of knots can be read, as numbers or as letters, with the functions `Diagram::from_dt` and `Diagram::from_dt_text`, with `jones --dt` and `jones --lines dt`, and with `scan --format dt`. In the last case a line can be a code alone, without a name.
- `scripts/compare_dt_codes.py` compares the results for such codes with Regina or SageMath.

## 0.1.0, 30 December 2026

First version in its own repository. An earlier state of the library is part of the repository of the papers it grew from, https://github.com/nawarnoori/ai-assisted-research, in the folder `knot-and-graph-polynomials/tools/jones-mod-p`, where it has the name `jones-mod-p`. These are the differences from that state.

Wrong results that now are correct or give an error:

- The polynomial of a link with more than about 130 components without crossings was wrong modulo a number that is not a power of 2, because the coefficients became too large on the way. It is now correct.
- A planar diagram code or knot signature that cannot be drawn in the plane gave a meaningless polynomial. It now gives an error.
- Text such as `s1^2` was read as the braid word `1 2`, and a minus sign in a planar diagram code was ignored. Both now give an error.
- With `scan --property special`, the powers of t of links with an even number of components were rounded to whole numbers. They are now written as half powers.

Runs that stopped in the wrong way or lost results:

- `scan --out` went on with an old output file even when the input had changed, and left out the results of the changed blocks. Every block now has a checksum of its input, and a different input gives an error.
- `--out` overwrote a file that had only one line without a line end. Any file that does not belong to the run is now refused, and so is a file that another running program is writing.
- `scan` and `braid-search` could wait for ever after their output could no longer be written, for example because the disk was full. They now end with a message.
- More than 2048 crossings, and `braid-search --class chen` on fewer than 5 strands, ended with an internal failure. They now give a message.

Changes of the library:

- Functions return a value of the type `Error` for bad input. No public function is meant to stop the program.
- The public interface is smaller, and every part of it is documented.
- The signature `a` is read as the unknot.
