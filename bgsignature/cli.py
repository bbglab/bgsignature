import bglogs
import click

from bgsignature.main import main


CONTEXT_SETTINGS = dict(help_option_names=['-h', '--help'])


def check_kmer_size(ctx, param, value):
    if value < 3 or value % 2 == 0:
        raise click.BadParameter('Not an odd value')
    else:
        return value


@click.command(context_settings=CONTEXT_SETTINGS)
@click.option('--mutations', '-m', default=None, type=click.Path(exists=True), help='Mutations file')
@click.option('--regions', '-r', default=None, type=click.Path(exists=True), help='Regions file')
@click.option('--size', '-s', 'kmer', default=3, type=int, callback=check_kmer_size, help='Size of the kmer to analyze')
@click.option('--genome', '-g', default='hg19', help='Reference genome')
@click.option('--normalize', default=None, type=click.Path(exists=True), help="Normalized the counts")
@click.option('--collapse/--no-collapse', 'collapse', default=True, help='Add reverse complementaries')
@click.option('--group', default=None, help='Field to group the signature by')
@click.option('--include-N/--exclude-N', 'includeN', default=False, help="Include k-mers with N nucleotides")
@click.option('--cores', default=None, type=int, help='Cores for paralellization. Default no parallelization')
@click.option('--output', '-o', default=None, type=click.option(['json', 'pkl', 'json.gz', 'pkl.gz']), help="Format for the output. Default to stdout, otherwise bgsignature with the format")
@click.option('--debug', default=False, help='Give more output (verbose)')
@click.version_option()
def cli(mutations, regions, kmer, genome, normalize, collapse, includeN, group, cores, output, debug):
    """Compute the k-mer signature of a mutation or a regions file.
    If both are provided, the signature is computed from the
    mutation that map to the regions"""
    bglogs.configure(debug=debug)
    print(collapse, includeN)
    # TODO check that output exists
    result = main(mutations, regions, kmer, genome, normalize, collapse, includeN, group)
    # TODO store or print results


if __name__ == "__main__":
    cli()
