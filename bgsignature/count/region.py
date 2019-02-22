
import collections

from bgsignature.count import SignatureCounter, GroupSignatureCounter
from bgsignature.reference import get_reg, reverse_complementary
from bgsignature.utils import slicing_window


def _read(reg, genome, size):
    chr_ = reg['CHROMOSOME']
    start = reg['START']
    stop = reg['STOP']
    seq = get_reg(genome, chr_, start, stop, size=size)
    if reg['STRAND'] == '-':  # negative strand
        seq = reversed(seq)
    return seq


class Counter(collections.Counter, SignatureCounter):

    def collapse(self):
        reverse_counter = Counter({reverse_complementary(k): v for k, v in self.items()})
        return reverse_counter + self


def count(regions, genome, size):
    counter = Counter()
    for reg in regions:
        seq = _read(reg, genome, size)
        counter += Counter(slicing_window(seq, size))
    return counter


class GroupCounter(collections.defaultdict, GroupSignatureCounter):

    def __init__(self):
        super().__init__(Counter)


def count_in_group(regions, genome, size, group):
    counter = GroupCounter()
    for reg in regions:
        seq = _read(reg, genome, size)
        key = reg[group]
        counter[key] += Counter(slicing_window(seq, size))
    return counter
