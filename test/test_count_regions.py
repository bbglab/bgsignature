from . import reference

from os import path

import bgsignature


def test_simple(tmpdir):
    """Simple test of a mutations file"""
    lines = []
    lines.append('\t'.join(['1', '5', '8', '+', 'GENE1', 'TRANSCRIPT1', 'SYMBOL1']))
    lines.append('\t'.join(['1', '5', '8', '+', 'GENE1', 'TRANSCRIPT1', 'SYMBOL1']))

    reg_file = path.join(str(tmpdir), 'reg.tsv')
    with open(reg_file, 'w') as fd:
        fd.write('\n'.join(lines))

    counts = bgsignature.count(None, reg_file, kmer_size=3, genome_build='acgt',
                               collapse=False, includeN=False, group=None, cores=None)

    print(counts)
    assert len(counts) == 2
    assert counts[('TAC', 'TCC')] == 1
    assert counts[('ACG', 'ATG')] == 1


# def test_wrong_ref(tmpdir):
#     """Mutation with incorrect reference"""
#     lines = ['\t'.join(['CHR', 'POS', 'REF', 'ALT'])]
#     lines.append('\t'.join(['1', '5', 'A', 'C']))
#     lines.append('\t'.join(['1', '6', 'C', 'T']))
#     lines.append('\t'.join(['1', '7', 'C', 'T']))
#
#     mut_file = path.join(str(tmpdir), 'mut.tsv')
#     with open(mut_file, 'w') as fd:
#         fd.write('\n'.join(lines))
#
#     counts = bgsignature.count(mut_file, None, kmer_size=3, genome_build='acgt',
#                                collapse=False, includeN=False, group=None, cores=None)
#
#     assert len(counts) == 2
#     assert counts[('TAC', 'TCC')] == 1
#     assert counts[('ACG', 'ATG')] == 1
#
#
# def test_collapse(tmpdir):
#     """Collapse mutations"""
#     lines = ['\t'.join(['CHR', 'POS', 'REF', 'ALT'])]
#     lines.append('\t'.join(['1', '5', 'A', 'C']))
#     lines.append('\t'.join(['1', '6', 'C', 'T']))
#
#     mut_file = path.join(str(tmpdir), 'mut.tsv')
#     with open(mut_file, 'w') as fd:
#         fd.write('\n'.join(lines))
#
#     counts = bgsignature.count(mut_file, None, kmer_size=3, genome_build='acgt',
#                                collapse=True, includeN=False, group=None, cores=None)
#
#     assert len(counts) == 4
#     assert counts[('TAC', 'TCC')] == 1
#     assert counts[('GTA', 'GGA')] == 1
#     assert counts[('ACG', 'ATG')] == 1
#     assert counts[('CGT', 'CAT')] == 1
#
#
# def test_group(tmpdir):
#     """Group mutations by sample"""
#     lines = ['\t'.join(['CHR', 'POS', 'REF', 'ALT', 'SAMPLE'])]
#     lines.append('\t'.join(['1', '5', 'A', 'C', 'X']))
#     lines.append('\t'.join(['1', '6', 'C', 'T', 'X']))
#     lines.append('\t'.join(['1', '6', 'C', 'T', 'Y']))
#
#     mut_file = path.join(str(tmpdir), 'mut.tsv')
#     with open(mut_file, 'w') as fd:
#         fd.write('\n'.join(lines))
#
#     counts = bgsignature.count(mut_file, None, kmer_size=3, genome_build='acgt',
#                                collapse=False, includeN=False, group='SAMPLE', cores=None)
#
#     assert len(counts) == 2
#     counts_x = counts['X']
#     assert len(counts_x) == 2
#     assert counts_x[('TAC', 'TCC')] == 1
#     assert counts_x[('ACG', 'ATG')] == 1
#     counts_y = counts['Y']
#     assert len(counts_y) == 1
#     assert counts_y[('ACG', 'ATG')] == 1
#
#
# def test_group_collapse(tmpdir):
#     """Group mutations by sample and collapse"""
#     lines = ['\t'.join(['CHR', 'POS', 'REF', 'ALT', 'SAMPLE'])]
#     lines.append('\t'.join(['1', '5', 'A', 'C', 'X']))
#     lines.append('\t'.join(['1', '6', 'C', 'T', 'X']))
#     lines.append('\t'.join(['1', '6', 'C', 'T', 'Y']))
#
#     mut_file = path.join(str(tmpdir), 'mut.tsv')
#     with open(mut_file, 'w') as fd:
#         fd.write('\n'.join(lines))
#
#     counts = bgsignature.count(mut_file, None, kmer_size=3, genome_build='acgt',
#                                collapse=True, includeN=False, group='SAMPLE', cores=None)
#
#     assert len(counts) == 2
#     counts_x = counts['X']
#     assert len(counts_x) == 4
#     assert counts_x[('TAC', 'TCC')] == 1
#     assert counts_x[('GTA', 'GGA')] == 1
#     assert counts_x[('ACG', 'ATG')] == 1
#     assert counts_x[('CGT', 'CAT')] == 1
#     counts_y = counts['Y']
#     assert len(counts_y)
#     assert counts_y[('ACG', 'ATG')] == 1
#     assert counts_y[('CGT', 'CAT')] == 1
#
#
# def test_n(tmpdir):
#     lines = ['\t'.join(['CHR', 'POS', 'REF', 'ALT'])]
#     lines.append('\t'.join(['1', '6', 'A', 'C']))
#     lines.append('\t'.join(['1', '7', 'C', 'T']))
#     lines.append('\t'.join(['1', '8', 'G', 'T']))
#     lines.append('\t'.join(['1', '9', 'T', 'A']))
#
#     mut_file = path.join(str(tmpdir), 'mut.tsv')
#     with open(mut_file, 'w') as fd:
#         fd.write('\n'.join(lines))
#
#     counts = bgsignature.count(mut_file, None, kmer_size=3, genome_build='acgtn',
#                                collapse=False, includeN=False, group=None, cores=None)
#
#     assert len(counts) == 2
#     assert counts[('ACG', 'ATG')] == 1
#     assert counts[('CGT', 'CTT')] == 1
#
#     counts = bgsignature.count(mut_file, None, kmer_size=3, genome_build='acgtn',
#                                collapse=False, includeN=True, group=None, cores=None)
#
#     assert len(counts) == 4
#     assert counts[('NAC', 'NCC')] == 1
#     assert counts[('ACG', 'ATG')] == 1
#     assert counts[('CGT', 'CTT')] == 1
#     assert counts[('GTN', 'GAN')] == 1
#
#
# def test_5mer(tmpdir):
#     """Simple test of a mutations file"""
#     lines = ['\t'.join(['CHR', 'POS', 'REF', 'ALT'])]
#     lines.append('\t'.join(['1', '5', 'A', 'C']))
#     lines.append('\t'.join(['1', '6', 'C', 'T']))
#
#     mut_file = path.join(str(tmpdir), 'mut.tsv')
#     with open(mut_file, 'w') as fd:
#         fd.write('\n'.join(lines))
#
#     counts = bgsignature.count(mut_file, None, kmer_size=5, genome_build='acgt',
#                                collapse=False, includeN=False, group=None, cores=None)
#
#     assert len(counts) == 2
#     assert counts[('GTACG', 'GTCCG')] == 1
#     assert counts[('TACGT', 'TATGT')] == 1
