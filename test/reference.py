
import itertools
import bgreference

original_refseq = bgreference.refseq  # keep original function


def repeat_acgt(genome, chromosome, start, size=1):
    pos = start % 4
    seq = 'TACGTACG'[pos:pos+4]
    return ''.join([v for _, v in zip(range(size), itertools.cycle(seq))])


def repeat_acgtn(genome, chromosome, start, size=1):
    pos = start % 5
    seq = 'NACGTNACGT'[pos:pos+5]
    return ''.join([v for _, v in zip(range(size), itertools.cycle(seq))])


def refseq(genome, chromosome, start, size=1):
    if genome == 'acgt':
        return repeat_acgt('', chromosome, start, size)
    elif genome == 'acgtn':
        return repeat_acgtn('', chromosome, start, size)
    else:
        return original_refseq(genome, chromosome, start, size)


bgreference.refseq = refseq  # replace the function with our
