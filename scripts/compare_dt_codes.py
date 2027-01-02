"""Compare this library with Regina or SageMath on Dowker-Thistlethwaite codes of knots.

The other program reads the codes by itself and computes the Jones polynomial from its own diagram, so
both the reading of the codes and the polynomials are compared. Usage, with one code on every
line of CODES:

    scan --format dt --property all < CODES > OURS
    sage -python scripts/compare_dt_codes.py regina|sage WORKERS SECONDS < OURS

Regina's Python package has to be importable, for example through PYTHONPATH. SECONDS is a limit for
each knot, and 0 means no limit; knots beyond the limit are counted and left out. SageMath needs several
seconds for a knot with 20 crossings.

A code does not say which of a knot and its mirror image is meant. The comparison therefore accepts a
polynomial and the one with t replaced by 1/t, and it counts both cases. Every disagreement is printed.
The exit code is 0 only when there is none.
"""

import collections
import multiprocessing
import signal
import sys
import warnings

warnings.filterwarnings("ignore", message="Resolving lazy import")


def letters_to_numbers(code):
    """Turn a code such as cacbca or bca into the list 4, 6, 2."""
    if len(code) > 3 and code[0] == code[2]:
        code = code[3:]
    return [2 * (ord(c) - 96) if c.islower() else -2 * (ord(c) - 64) for c in code]


def with_regina(numbers):
    import regina
    polynomial = regina.Link.fromDT(numbers).jones()
    # Regina uses a variable whose square is t, so all powers of a knot are even.
    return {e // 2: int(str(polynomial[e]))
            for e in range(polynomial.minExp(), polynomial.maxExp() + 1)
            if int(str(polynomial[e])) != 0}


def with_sage(numbers):
    from sage.all import SR, Knots, ZZ
    knot = Knots().from_dowker_code([ZZ(x) for x in numbers])
    # The state sum works on the diagram that SageMath makes from the code. The other method of
    # SageMath first turns the diagram into a braid, which can become long.
    polynomial = SR(knot.jones_polynomial(algorithm="statesum")).expand()
    return {int(e): int(c) for c, e in polynomial.coefficients(SR.var("t"))}


def too_slow(signum, frame):
    raise TimeoutError


def compare(task):
    program, seconds, line = task
    name, ours = line.rstrip("\n").split(",")
    lowest, coefficients = ours.split("|")
    ours = {int(lowest) + i: int(c) for i, c in enumerate(coefficients.split()) if int(c) != 0}
    signal.signal(signal.SIGALRM, too_slow)
    signal.alarm(seconds)
    try:
        theirs = (with_regina if program == "regina" else with_sage)(letters_to_numbers(name))
    except TimeoutError:
        return "beyond the time limit", name
    except Exception as error:  # A code that the other program refuses is a disagreement.
        return "DISAGREEMENT", f"{name}: ours {ours}, the other program failed: {error!r}"
    finally:
        signal.alarm(0)
    mirror = {-e: c for e, c in ours.items()}
    if theirs == ours:
        return ("equal, and equal to the mirror image" if ours == mirror else "equal"), name
    if theirs == mirror:
        return "equal to the mirror image", name
    return "DISAGREEMENT", f"{name}: ours {ours}, theirs {theirs}"


def main():
    program, workers, seconds = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    if program not in ("regina", "sage"):
        sys.exit("the first argument has to be regina or sage")
    counts = collections.Counter()
    tasks = ((program, seconds, line) for line in sys.stdin)
    with multiprocessing.Pool(workers) as pool:
        for result, detail in pool.imap_unordered(compare, tasks, chunksize=1 if seconds else 50):
            counts[result] += 1
            if result == "DISAGREEMENT":
                print(result, detail)
    print(f"{program}: {sum(counts.values())} knots compared")
    for result, count in sorted(counts.items()):
        print(f"  {count} {result}")
    sys.exit(counts["DISAGREEMENT"] > 0 or not counts)


if __name__ == "__main__":
    main()
