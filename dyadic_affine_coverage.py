"""Exact overlap moments of odd-slope affine coverage in a power-of-two ring."""
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from typing import Iterable


@dataclass(frozen=True)
class Coverage:
    seeds: int
    first_moment: int
    second_upper: int

    @property
    def lower_fraction(self) -> Fraction:
        """A certified lower bound for the fraction of seeds that see a hit."""
        if not self.second_upper:
            return Fraction(0)
        return Fraction(self.first_moment ** 2, self.seeds * self.second_upper)

    @property
    def certifies_half(self) -> bool:
        return self.second_upper > 0 and 2 * self.first_moment ** 2 >= self.seeds * self.second_upper


def _squared_prefix(counts: Counter, bits: int) -> list[int]:
    v = [0] * (bits + 1)
    for t in range(bits, -1, -1):
        v[t] = sum(x * x for x in counts.values())
        if t:
            c = Counter()
            mask = (1 << (t - 1)) - 1
            for r, x in counts.items():
                c[r & mask] += x
            counts = c
    return v


def coverage(modulus: int, offsets: Iterable[int], hits: Iterable[int],
             *, coarse_bits: int | None = None) -> Coverage:
    """Moments for each seed (a,b) with a odd and b arbitrary modulo modulus.

    Samples offsets are traversed with multiplicity; hits are a set. A seed
    sees a hit if any a*offset+b (mod modulus) belongs to hits. Out-of-range
    integers are reduced modulo modulus. If coarse_bits is specified, only
    the corresponding low-bit hit histogram is needed beyond the hit count
    in the bound; higher-bit overlap contributions receive a safe upper
    bound. Without it, both moments are exactly computed.
    """
    if not isinstance(modulus, int) or modulus < 2 or modulus & (modulus - 1):
        raise ValueError("modulus must be a power of two at least 2")
    bits = modulus.bit_length() - 1
    if coarse_bits is not None and (not isinstance(coarse_bits, int) or not 0 <= coarse_bits <= bits):
        raise ValueError("coarse_bits must be between zero and log2(modulus)")
    cutoff = bits if coarse_bits is None else coarse_bits
    samples = Counter(i % modulus for i in offsets)
    hit_set = {i % modulus for i in hits}
    L = sum(samples.values())
    H = len(hit_set)
    cs = _squared_prefix(samples, bits)
    hs = _squared_prefix(Counter(i % (1 << cutoff) for i in hit_set), cutoff)
    weights = [(cs[t] - cs[t + 1]) << t for t in range(bits)]
    upper = cs[-1] * H * (modulus // 2)
    upper += sum(weights[t] * (hs[t] - hs[t + 1]) for t in range(cutoff))
    if cutoff < bits:
        upper += max(weights[cutoff:]) * (hs[-1] - H)
    return Coverage(modulus * (modulus // 2), (modulus // 2) * L * H, upper)
