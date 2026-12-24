"""Order of First Use (OFU) intra-DBC placement."""

from .common import access_stats


def ofu(dbcs: list[list[int]], seq: list, num_variables: int):
    """Order of First Use: place variables of each DBC by first occurrence.

    Variables never accessed in seq are put at the end of their DBC.
    """
    _, first, _ = access_stats(seq, num_variables)
    never = len(seq)
    return [
        sorted(dbc, key=lambda x: first[x] if first[x] != -1 else never)
        for dbc in dbcs
    ]
