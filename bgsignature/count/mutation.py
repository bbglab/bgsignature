import collections
import logging

from bgsignature.count import SignatureCounter, GroupSignatureCounter
from bgsignature.reference import get_kmer, reverse_complementary

logger = logging.getLogger(__name__)


def _read(mut, genome, size, excludeN=False):
    chr_ = mut['CHROMOSOME']
    pos = mut['POSITION']
    ref = mut['REF']
    alt = mut['ALT']
    kmer = get_kmer(genome, chr_, pos, size=size)
    mid = size // 2
    if kmer[mid] != ref:
        logger.debug('Reference mismatch in mutation %s:%d %s>%s' % (chr_, pos, ref, alt))
        return None
    if excludeN and 'N' in kmer:
        return None
    if mut.get('STRAND', '+') == '-':  # negative strand
        kmer = reversed(kmer)
    return kmer, kmer[:mid] + alt + kmer[mid+1:]


class Counter(collections.defaultdict, SignatureCounter):

    def __init__(self):
        super().__init__(int)

    @staticmethod
    def _reverse_complementary(seq_ref, seq_alt):
        return reverse_complementary(seq_ref), reverse_complementary(seq_alt)

    def collapse(self):
        reverse_counter = Counter()
        for k, v in self.items():
            reverse_counter[Counter._reverse_complementary(*k)] = v
        return reverse_counter + self


def count(mutations, genome, size, excludeN=False):
    counter = Counter()
    for mut in mutations:
        change = _read(mut, genome, size, excludeN=excludeN)
        if change is None:
            continue
        counter[change] += 1
    return counter


class GroupCounter(collections.defaultdict, GroupSignatureCounter):

    def __init__(self):
        super().__init__(Counter)


def count_group(mutations, genome, size, group, excludeN=False):
    counter = GroupCounter()
    for mut in mutations:
        change = _read(mut, genome, size, excludeN=excludeN)
        if change is None:
            continue
        key = mut[group]
        counter[key][change] += 1
    return counter
