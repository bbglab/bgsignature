
import itertools

from multiprocessing.pool import Pool


def slicing_window(seq, n):
    it = iter(seq)
    result = ''.join(itertools.islice(it, n))

    if len(result) == n:
        yield result

    for elem in it:
        result = result[1:] + elem
        yield result


def chunkizator(iterable, size=1000):
    """
    Creates chunks from an iterable

    Args:
        iterable:
        size (int): elements in the chunk

    Returns:
        list. Chunk

    """
    s = 0
    chunk = []
    for i in iterable:
        if s == size:
            yield chunk
            chunk = []
            s = 0
        chunk.append(i)
        s += 1
    yield chunk


def sum_parallel(function, items, initial, chuck_size, cores):
    value = initial
    with Pool(int(cores)) as pool:
        for c in pool.imap_unordered(function, chunkizator(items, size=chuck_size)):
            value = value + c
    return value
