
import collections

from bgsignature.count import SignatureCounter, GroupSignatureCounter
from bgsignature.reference import get_reg, reverse_complementary
from bgsignature.utils import slicing_window


def _read(reg, genome, size):
    chr_ = reg['CHROMOSOME']
    start = reg['START']
    stop = reg['STOP']
    seq = get_reg(genome, chr_, start, stop, size=size)
    return seq


class Counter(SignatureCounter, collections.Counter):

    def collapse(self):
        reverse_counter = Counter({reverse_complementary(k): v for k, v in self.items()})
        return self + reverse_counter


def count(regions, genome, size, excludeN=False):
    counter = Counter()
    for reg in regions:
        seq = _read(reg, genome, size)
        if excludeN:
            counter_seq = Counter([s for s in slicing_window(seq, size) if 'N' not in s])
        else:
            counter_seq = Counter(slicing_window(seq, size))
        counter += counter_seq
    return counter


class GroupCounter(GroupSignatureCounter, dict):

    def __missing__(self, key):
        self[key] = Counter()
        return self[key]


def count_group(regions, genome, size, group, excludeN=False):
    counter = GroupCounter()
    for reg in regions:
        seq = _read(reg, genome, size)
        key = reg[group]
        if excludeN:
            counter_seq = Counter([s for s in slicing_window(seq, size) if 'N' not in s])
        else:
            counter_seq = Counter(slicing_window(seq, size))
        counter[key] += counter_seq
    return counter
