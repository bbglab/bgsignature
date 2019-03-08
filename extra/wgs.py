import sys

from bgreference import refseq

CHR = [str(i) for i in range(1, 23)] + ['X', 'Y']


def compute_sizes(genome):
    sizes = []
    for chr_ in CHR:
        seq = refseq(genome, chr_, start=1, size=None)
        sizes.append(tuple(map(str, (chr_, 1, len(seq)))))
    return sizes


def write(sizes):
    print('\t'.join(('CHR', 'START', 'STOP')))
    for s in sizes:
        print('\t'.join(s))


if __name__ == '__main__':
    genome = sys.argv[1]
    write(compute_sizes(genome))
