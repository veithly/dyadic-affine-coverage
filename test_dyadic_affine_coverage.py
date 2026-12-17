import random
import unittest
from fractions import Fraction
from itertools import combinations
from dyadic_affine_coverage import coverage


def brute(m, offsets, hits):
    H = {x % m for x in hits}
    v = [sum((a*x+b) % m in H for x in offsets) for a in range(1, m, 2) for b in range(m)]
    return sum(v), sum(x*x for x in v), Fraction(sum(x>0 for x in v),len(v))


class TestCoverage(unittest.TestCase):
    def test_documentation(self):
        c = coverage(8, [0, 1], [0])
        self.assertEqual(c.lower_fraction, Fraction(1, 4))
        self.assertEqual(c.first_moment, 8)
        self.assertFalse(c.certifies_half)

    def test_empty_samples_or_hits(self):
        for offsets, hits in [([], [1]), ([0], []), ([], [])]:
            c = coverage(8, offsets, hits)
            self.assertEqual(c.lower_fraction, 0)
            self.assertEqual(c.first_moment, 0)
            self.assertEqual(c.second_upper, 0)

    def test_all_small_binary_sets(self):
        m=8
        classes=[s for r in range(5) for s in combinations(range(m),r)]
        for x in classes[:18]:
            for h in classes[::3]:
                c=coverage(m,x,h)
                a,b,p=brute(m,x,h)
                self.assertEqual((c.first_moment,c.second_upper),(a,b))
                self.assertLessEqual(c.lower_fraction,p)

    def test_seeded_signed_multiplicities_and_coarsening(self):
        rng=random.Random(8921)
        for _ in range(320):
            bits=rng.randint(1,5)
            m=1<<bits
            x=[rng.randrange(-4*m, 4*m) for _ in range(rng.randrange(25))]
            h=[rng.randrange(-4*m, 4*m) for _ in range(rng.randrange(27))]
            a,b,p=brute(m,x,h)
            full=coverage(m,x,h)
            self.assertEqual((full.first_moment,full.second_upper),(a,b))
            self.assertLessEqual(full.lower_fraction,p)
            for cutoff in range(bits+1):
                c=coverage(m,x,h,coarse_bits=cutoff)
                self.assertEqual(c.first_moment,a)
                self.assertGreaterEqual(c.second_upper,b)
                if c.certifies_half:
                    self.assertGreaterEqual(p,Fraction(1,2))

    def test_validation(self):
        for m in (0,1,3,12,-4,2.0):
            with self.assertRaises(ValueError):
                coverage(m, [], [])
        for b in (-1,4,1.2):
            with self.assertRaises(ValueError):
                coverage(8,[],[],coarse_bits=b)


if __name__ == '__main__':
    unittest.main()
