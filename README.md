# jones-polynomial

This is a library in the programming language Rust, with three programs, that computes the Jones polynomial of knots and links quickly, with integer coefficients or with coefficients modulo a number m. A link is given as a braid word, as a planar diagram code or as a knot signature, and a knot also as a Dowker–Thistlethwaite code. The library computes this one invariant and nothing else: it does not recognise knots, does not simplify diagrams, and cannot tell whether two links are the same.

- `jones` prints the polynomial of one link, or of every link in a list.
- `scan` goes through a table of knots and prints those whose polynomial has a requested property.
- `braid-search` goes through all braid words of a given length and prints the closures whose polynomial has a requested property.

## Install and build

You need Rust with its build tool cargo, from https://rustup.rs. The library was tested with version 1.101 only. Versions before 1.89 lack functions that it uses. It needs no other packages.

The three programs can be installed from the Rust package index with one command:

    cargo install jones-polynomial

To build from the source and run the tests:

    git clone https://github.com/nawarnoori/jones-polynomial
    cd jones-polynomial
    cargo build --release      # the programs are then in target/release
    cargo test                 # builds once more and checks, in less than a minute

To use the library in your own Rust project, add this line under `[dependencies]` in its `Cargo.toml`:

    jones-polynomial = "0.2"

`cargo doc --no-deps --open` shows the documentation of the library, with an example.

## Examples

The closure of the braid word 1 1 1 is the right-handed trefoil:

    $ target/release/jones --braid "1 1 1"
    t + t^3 - t^4

A planar diagram code of the figure eight knot, with more information:

    $ target/release/jones --pd "X[4,2,5,1] X[8,6,1,5] X[6,3,7,4] X[2,7,3,8]" --more
    t^-2 - t^-1 + 1 - t + t^2
    components: 1
    expansion at t = -1: [5, -10, 10, -5, 1]
    V is not 1 modulo any m of 2 or more
    d: 0

The Dowker–Thistlethwaite code of the trefoil, as numbers. The letters `bca` and `cacbca` mean the same. The code does not say which of the two mirror images is meant, and the program takes the one whose first crossing is negative:

    $ target/release/jones --dt "4 6 2"
    -t^-4 + t^-3 + t^-1

All knots of a compressed list of such codes, one on every line, whose polynomial is 1 modulo 5:

    $ zcat CODES.gz | target/release/scan --format dt --property one:5 --threads 8

A search through the braid words with 3 strands and 4 letters whose closure is a knot, up to symmetry and mirror image. It finds the figure eight knot, the trefoil and the unknot. Every line has the number of words, the polynomial (lowest power of t, a bar, the coefficients) and one of the words. The last line goes to the error output:

    $ target/release/braid-search --strands 3 --length 4 --property all --parts 1
    1,-2|1 -1 1 -1 1,1 -2 1 -2
    3,1|1 0 1 -1,1 1 1 2
    3,0|1,1 2 1 -2
    finished: 10 words in this run, 7 polynomials computed, 0.0 seconds

Every program explains its options with `--help`. With `--out FILE`, a run of `scan` or `braid-search` that was stopped goes on when the same command is started again.

## Conventions

- **Variable and normalisation.** The polynomial V is written in the variable t, and the unknot has V = 1. If three oriented links differ only at one place, where L+ has a right-handed (positive) crossing, L- a left-handed (negative) one and L0 none, then t^-1 V(L+) - t V(L-) = (t^(1/2) - t^(-1/2)) V(L0). In terms of the Kauffman bracket, V is (-A^3)^(-w) times the bracket at t = A^-4, where w is the writhe and the bracket of a circle is 1.
- **Several components.** The trivial link with n components has V = (-t^(1/2) - t^(-1/2))^(n-1). A link with an even number of components has half powers of t, for example -t^(1/2) - t^(5/2) for the Hopf link with linking number 1. V depends on the directions of the components.
- **Braid words.** The letter i is the i-th generator and -i its inverse. A positive letter gives a right-handed crossing.
- **Mirror images.** The mirror image has t replaced by 1/t. The right-handed trefoil has V = t + t^3 - t^4. Tables differ in which mirror image they draw: the code of the trefoil in the Knot Atlas, `X[1,4,2,5] X[3,6,4,1] X[5,2,6,3]`, is the left-handed one, with V = -t^-4 + t^-3 + t^-1. Compare your result with a table for both mirror images. SageMath 10.10 and Regina 7.4 use the same conventions as this library; Regina writes the polynomial in the square root of t.
- **Planar diagram codes** list the four arcs of every crossing anticlockwise, starting with the arc that arrives on the lower strand. White space, commas, semicolons, brackets and the letters P, D and X are allowed between the numbers. A code whose arcs are listed clockwise gives the mirror image, and the program cannot notice this.
- **Knot signatures** are the short codes that Regina and B. A. Burton's census of knots use. Only signatures of knots are read, with at most 63 crossings.
- **Dowker–Thistlethwaite codes** list the even numbers that belong to the odd numbers 1, 3, 5, ... when the passes through the crossings are counted along the knot. An even number has a minus sign when that pass is on the upper strand. In letters, a, b, c, ... stand for 2, 4, 6, ... and capital letters for negative numbers. Three letters may come first: the number of crossings, `a` for one component, and the number of crossings again. This is the form of SnapPy and of the tables of M. Thistlethwaite. Only codes of knots are read. A code never says which of a knot and its mirror image is meant; like Regina 7.4, this library returns the diagram whose first crossing is negative. A code whose diagram is a connected sum does not determine a knot even up to its mirror image, and is refused, as is a code without a diagram in the plane.
- **Lists** have polynomials in the form `LOWEST POWER|COEFFICIENTS`, so `1|1 0 1 -1` is t + t^3 - t^4 and `1/2|-1 0 -1` is -t^(1/2) - t^(5/2).

## Limits

The library returns an error, and the programs print a message, when one of these limits is passed.

| What | Limit |
|---|---|
| Crossings, with integer coefficients | 131 for a knot, and a little fewer for a link with many components (127 for 5 components) |
| Crossings, modulo m | 2000 |
| Crossings of a Dowker–Thistlethwaite code in letters | 26 |
| The modulus m | from 2 to 2^31 |
| Width of a diagram | 25 ends of strands that wait at the same time while the crossings are handled one after another |
| Strands of a braid | 12 with the method for braids, 2000 with the method for diagrams (the width then sets the limit) |
| `braid-search` | from 2 to 10 strands, and at most 60 letters and strands together |

- **Integer coefficients cannot overflow unnoticed.** Before a computation the program finds a proved upper bound for the coefficients and chooses numbers with 16, 32, 64 or 128 bits accordingly. Beyond 128 bits it refuses. The proof is in the comment at `coefficient_bits` in `src/contract.rs`.
- **Time and memory** grow quickly with the width of a diagram. A braid with 11 strands and 1500 letters modulo 5 took 42 seconds and 0.5 gigabytes on one of the slower cores of the laptop named below. Moduli above 128 need four times the memory. Close to the limits several gigabytes can be needed. When the system refuses memory the library returns an error, but some systems stop the program instead.
- **`braid-search`** visits at least one word of every class of words that differ by rotation, by exchanging letters that commute, by reading backwards, by turning the braid over or by the mirror image. It can miss a class in which some word has a letter next to its inverse. Such a word has the closure of a word with two letters fewer, so search the shorter lengths as well. In practice the number of words sets the limit.

## How it was tested

All comparisons were made on 30 December 2026, and they asked for equal polynomials with the same mirror image. In every one of them all results agreed.

In the test suite, which runs with `cargo test`:

- 88 closed braids (56 knots and 32 links, among them 16 pairs of mirror images and 3 split links with their mirror images) against SageMath 10.10, both from the braid word and from SageMath's planar diagram code. SageMath computed each value in two ways. The script is `scripts/sage_reference.py`, and the values are in `tests/sage_reference.txt`.
- The method for braids against the method for diagrams: 3,000 random braids with 2 to 7 strands and up to 99 letters, with integer coefficients, modulo seven numbers, and for the mirror image.
- The defining relation between L+, L- and L0 on 500 random triples of links, for both methods, and the moves of Markov on 200 random braids.
- Torus knots against the known formula, trivial links, links of the largest possible sizes, and the knot 17nh_1956596 of Burton's census, whose polynomial is 1 modulo 5 but not 1.
- 40,000 randomly made or damaged codes. Each has to give an error or a polynomial with the properties that the polynomial of a link must have.
- The search against plain runs through all words, for up to 5 strands and 7 letters.
- Wrong arguments, stopped runs, and output files of other runs.

Once, outside the test suite, because the tables belong to other people or the lists are long:

- 7,977 knots with at most 16 crossings from Burton's census against Regina 7.4, from the knot signature and from Regina's planar diagram code. These are all 2,977 knots with at most 12 crossings and a random choice of 5,000 with at most 16.
- All 249 knots with at most 10 crossings of Rolfsen's table against SageMath 10.10, from the planar diagram code and from the braid word.
- 603 braids with 3 to 8 strands and up to 126 letters against SageMath 10.10, with both methods of this library. In 40 of them the coefficients need more than 64 bits.
- All 1,701,935 knots with at most 16 crossings of Burton's census against an earlier program of the same project. That program uses the same mathematical method, so this is a weaker check.

The reading of Dowker–Thistlethwaite codes was tested on 2 January 2027. In all comparisons every result agreed, up to mirror images.

- In the test suite: the codes of six small knots; random braids, whose diagrams are written as codes from every starting point and in both directions; all codes without minus signs and with up to 6 crossings, where the possible diagrams are found by trying every way in which the strands can cross; and 80,000 random or damaged codes.
- Against Regina 7.4, which read the same codes by itself: 1,315 knots that are not hyperbolic with 3 to 20 crossings, all 921 of these with 20 crossings, and 100,000 alternating and 100,000 non-alternating knots with 20 crossings, chosen at random from the tables of M. Thistlethwaite. Here the polynomials were equal without exchanging mirror images.
- Against SageMath 10.10, which did the same: the same 1,315 and 921 knots, and 320 alternating and 320 non-alternating ones of the random choice. Of each pair of polynomials one was equal to the other or to its mirror image.
- All 352,152,250 knots with at most 19 crossings in the files of Burton's census, which give a knot signature and a Dowker–Thistlethwaite code for every knot: `scan --property special` gave the same records from both. For the 9,755,327 knots with at most 17 crossings all polynomials were compared. This checks the reading of the codes; the polynomials come from the same method.
- After these tests the reader went through all 1,847,319,428 prime knots with 20 crossings of M. Thistlethwaite's tables and refused no code. This run reported 275,869 records, which belong to 275,836 knots. Regina then computed the polynomial for every record, and every one was equal to ours.

Not tested: other systems than Linux on a 64-bit Intel processor; versions of Rust other than 1.101; network file systems for `--out`; and links with more than 126 crossings, for which only the two methods of this library were compared with each other, on a few examples.

## Speed

Measured on 30 December 2026 on a laptop with an Intel Core i9-14900HX processor, on one core unless noted, as elapsed time including reading and printing. Each figure for this library is the middle one of three runs. Other work was running on the laptop, so differences of a tenth mean nothing.

| Work | Command | Time |
|---|---|---|
| 1,701,935 knots with at most 16 crossings (Burton's census) | `scan --property all < TABLE` | 6.9 s |
| The same with 8 threads | `scan --property all --threads 8 < TABLE` | 1.0 s |
| 10,000 random braids with 5 strands and 60 letters | `python3 scripts/random_braids.py 5 60 10000 > b5.txt`, then `jones --lines braid < b5.txt` | 0.18 s |
| 10,000 random braids with 8 strands and 60 letters | the same with `8 60 10000` | 0.55 s |
| All closed 4-strand braids with 13 letters that are knots, tested for V = 1 modulo 5 (2,229,003 polynomials) | `braid-search --strands 4 --length 13 --property one:5` | 0.40 s |

Two comparisons with other software on the same core:

| Work | This library | Other software |
|---|---|---|
| 5,006 knots, every 340th of the table above | 0.024 s | Regina 7.4.1, called from Python: 0.51 s |
| Random braids with 3 strands and 20 letters | 0.035 s for 20,000 | SageMath 10.10, `jones_polynomial()`: 0.084 s for 200, without the time for reading them |

These programs do much more than this library, so the comparison is only about this one task.

## How this was made

The programs were written by AI models (Claude, by Anthropic), directed by Nawar Noori, and tested as described above. No person has checked the code line by line. Reports of errors are welcome on the issue page, https://github.com/nawarnoori/jones-polynomial/issues.

The library grew out of the work on seven papers, whose repository is https://github.com/nawarnoori/ai-assisted-research. `CITATION.cff` says how to cite the library. Every version is archived on Zenodo. The DOI [10.5281/zenodo.25894445](https://doi.org/10.5281/zenodo.25894445) always leads to the newest archived version, and that page lists the DOI of each single version. The licence is MIT, see `LICENSE`.

The knot name 17nh_1956596 and its signature in the tests come from B. A. Burton's census of knots (*The next 350 million knots*, 2020).
