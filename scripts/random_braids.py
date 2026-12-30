"""Write random braid words, for example for measuring speed.

Usage: python3 random_braids.py STRANDS LENGTH COUNT > FILE

Every line is `NAME STRANDS LETTERS...`, which is the input of `jones --lines braid`. The seed is fixed,
so the same arguments always give the same words.
"""
import random
import sys

if len(sys.argv) != 4:
    sys.exit(__doc__)
strands, length, count = map(int, sys.argv[1:])
random.seed(20261225)
for k in range(count):
    word = (random.choice((1, -1)) * random.randint(1, strands - 1) for _ in range(length))
    print(f"r{k}", strands, *word)
