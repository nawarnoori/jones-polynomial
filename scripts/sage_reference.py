"""Compute the reference values in tests/sage_reference.txt with SageMath.

Run it with the Python of SageMath, for example in the public image, without network access:

    docker run --rm --network none --memory 4g -v "$PWD/scripts:/scripts:ro" \\
        sagemath/sagemath:latest sage -python /scripts/sage_reference.py > tests/sage_reference.txt

Every output line is KIND;STRANDS;WORD;PLANAR DIAGRAM CODE;POLYNOMIAL. The word is a braid word, the
code is the one that SageMath makes for its closure, and the polynomial is written in the short form
of this library: lowest power of t, a bar, and the coefficients. SageMath computes every polynomial
in two ways, from a representation of the braid group and from the state sum of the diagram, and
the script stops when the two differ. Nothing here uses the code of this library.

The random words come from a fixed seed. The names of the first knots are those of Rolfsen's table.
"""
import random

from sage.all import QQ, BraidGroup, Link, SR
from sage.version import version

NAMED = [
    ("trefoil", 2, [1, 1, 1]),
    ("figure eight knot", 3, [1, -2, 1, -2]),
    ("5_1", 2, [1] * 5),
    ("5_2", 3, [1, 1, 1, 2, -1, 2]),
    ("6_2", 3, [1, 1, 1, -2, 1, -2]),
    ("6_3", 3, [1, 1, -2, 1, -2, -2]),
    ("8_19, the torus knot T(3,4)", 3, [1, 2] * 4),
    ("10_124, the torus knot T(3,5)", 3, [1, 2] * 5),
    ("Hopf link", 2, [1, 1]),
    ("torus link T(2,4)", 2, [1] * 4),
    ("Whitehead link", 3, [1, -2, 1, -2, -2]),
    ("Borromean rings", 3, [1, -2] * 3),
    ("torus link T(3,3)", 3, [1, 2] * 3),
    ("split link of two trefoils", 4, [1, 1, 1, 3, 3, 3]),
    ("split link of two mirror images", 4, [1, 1, 1, -3, -3, -3]),
    ("split link of a Hopf link and a figure eight knot", 5, [1, 1, 3, -4, 3, -4]),
]


def short_form(polynomial):
    """The polynomial as LOWEST POWER|COEFFICIENTS. The variable t may have half powers."""
    t = SR.var("t")
    terms = {}
    for coefficient, power in SR(polynomial).expand().coefficients(t):
        terms[QQ(power)] = int(coefficient)
    low, high = min(terms), max(terms)
    return "%s|%s" % (low, " ".join(str(terms.get(low + i, 0)) for i in range(int(high - low) + 1)))


def line(kind, strands, word):
    link = Link(BraidGroup(strands)(word))
    value = short_form(link.jones_polynomial(algorithm="jonesrep"))
    assert value == short_form(link.jones_polynomial(algorithm="statesum")), word
    code = " ".join("X[%s]" % ",".join(map(str, crossing)) for crossing in link.pd_code())
    return "%s;%d;%s;%s;%s" % (kind, strands, " ".join(map(str, word)), code, value), value, link


def mirror(word):
    return [-letter for letter in word]


print("# Made by scripts/sage_reference.py with SageMath %s." % version)
print("# KIND;STRANDS;WORD;PLANAR DIAGRAM CODE;POLYNOMIAL")
for name, strands, word in NAMED:
    print(line(name, strands, word)[0])
    print(line("mirror image of " + name, strands, mirror(word))[0])

random.seed(20261230)
seen = set()
wanted = {"random knot": 40, "random link": 16}
while any(wanted.values()):
    strands = random.randint(3, 6)
    word = [random.choice((1, -1)) * random.randint(1, strands - 1) for _ in range(random.randint(8, 15))]
    # SageMath cancels neighbouring inverse letters and then leaves out every strand without a crossing,
    # which changes the link. So only words are taken that still use all generators after that.
    if len(set(map(abs, BraidGroup(strands)(word).Tietze()))) < strands - 1:
        continue
    kind = "random knot" if Link(BraidGroup(strands)(word)).number_of_components() == 1 else "random link"
    if not wanted[kind]:
        continue
    text, value, _ = line(kind, strands, word)
    # Different polynomials make sure that the knots are different. Simple ones are left out.
    if value in seen or len(value.split("|")[1].split()) < 5:
        continue
    seen.add(value)
    wanted[kind] -= 1
    print(text)
