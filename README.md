# Dyadic Affine Coverage

Calculate exact first and second overlap moments for sampling a marked set
by odd-slope affine maps on a power-of-two ring. The result provides a
certified lower bound on the proportion of seeds hitting at least one mark.

    >>> from dyadic_affine_coverage import coverage
    >>> result = coverage(8, [0, 1], [0])
    >>> result.first_moment, result.second_upper
    (8, 8)
    >>> str(result.lower_fraction)
    '1/4'
    >>> result.certifies_half
    False
    >>> coverage(8, range(8), [0], coarse_bits=2).certifies_half
    True

A seed is one pair of residues with odd slope and arbitrary intercept;
sample offsets can repeat. Hit values are deduplicated. Offset and hit
difference counts are grouped by their exact common low-bit prefix.
A nonzero difference with 2-adic valuation t has a uniform odd-unit orbit;
in raw moment counts each permitted difference gets multiplicity 2^t.
Identical offsets contribute the first moment on that diagonal. Sparse
dyadic histogram folding uses at most a linear number of steps per bit
in the sizes of the two input lists, not an enumeration of all seed pairs.

An optional coarse hit histogram bounds unresolved overlaps by the largest
remaining nonnegative coefficient. This may weaken the certificate;
a lower bound below the desired threshold is inconclusive. The result is not
generally the exact hit probability. All arithmetic uses Python integers.
Python 3.10+ standard library. Run `python -B -m unittest -q` and
`python -B -m doctest README.md`. MIT licensed.
