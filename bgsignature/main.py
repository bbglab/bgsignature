import functools
import logging

from bgsignature.error import BGSignatureError
from bgsignature import load
from bgsignature.count import mutation, region
from bgsignature.utils import sum_parallel

logger = logging.getLogger(__name__)


def check_params(mutations_file, regions_file, kmer_size):
    if mutations_file is None and regions_file is None:
        raise BGSignatureError('Missing input')
    if kmer_size < 3 or kmer_size % 2 == 0:
        raise BGSignatureError('Invalid k-mer size')


def _count(mutations_file, regions_file, kmer_size, genome_build, excludeN=False, group=None, cores=None):

    # Identify the counting module (count regions or mutations)
    if mutations_file is not None:
        items = load.mutations(mutations_file, regions_file)
        module = mutation
        chuck_size = 10000
    else:
        items = [r for r in load.regions(regions_file)]
        module = region
        if len(items) <= 30:  # few regions are most likely whole chromosomes, and the best is not to group them
            chuck_size = 1
        elif 30 < len(items) < 5*10**3 and cores is not None:  # make even groups
            chuck_size = len(items) // cores
        else:
            chuck_size = 5000

    # Identify the function to be used (count or group count)
    if group is None:
        function = functools.partial(module.count, genome=genome_build, size=kmer_size, excludeN=excludeN)
        empty = module.Counter()
    else:
        function = functools.partial(module.count_group, genome=genome_build, size=kmer_size, group=group, excludeN=excludeN)
        empty = module.GroupCounter()

    # Identify the execution type (serial or parallel)
    if cores is None:  # using generators: low memory
        counts = function(items)
    else:  # using chucks: everything into memory
        counts = sum_parallel(function, items, empty, chuck_size, cores)

    return counts


def count(mutations_file, regions_file, kmer_size, genome_build, collapse=True, includeN=False, group=None, cores=None):
    excludeN = not includeN
    counts = _count(mutations_file, regions_file, kmer_size, genome_build, excludeN=excludeN, group=group, cores=cores)

    return counts.collapse() if collapse else counts


def probability(mutations_file, regions_file, kmer_size, genome_build, collapse=True, includeN=False, group=None, cores=None):
    counts = count(mutations_file, regions_file, kmer_size, genome_build, collapse=collapse, includeN=includeN, group=group, cores=cores)

    return counts.sum1()


def normalize(mutations_file, regions_file, kmer_size, genome_build, normalize_file=None, collapse=True, includeN=False, group=None, cores=None):

    normalize_file = regions_file if normalize_file is None else regions_file
    if normalize_file is None:
        raise BGSignatureError('Missing normalization file')

    counts = count(mutations_file, regions_file, kmer_size, genome_build, collapse=collapse, includeN=includeN, group=group, cores=cores)
    normalization_counts = count(None, normalize, kmer_size, genome_build, collapse=collapse, includeN=includeN, cores=cores)
    counts = counts / normalization_counts
    return counts.sum1()


def main(mutations_file, regions_file, kmer_size, genome_build, normalize=None, collapse=False, includeN=False, group=None, cores=None):
    #TODO
    pass

    # TODO add the deconstruct sigs feature
    # check_params(mutations_file, regions_file, kmer_size)
    #
    # counts = count(mutations_file, regions_file, kmer_size, genome_build, group=group, cores=cores)
    #
    # counts = counts.collapse() if collapse else counts
    #
    # if normalize is not None:
    #     normalization_counts = count(None, normalize, kmer_size, genome_build, cores=cores)
    #
    #     normalization_counts = normalization_counts.collapse() if collapse else normalization_counts
    #
    #     counts = counts / normalization_counts
    #
    # return counts

