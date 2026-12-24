from .Chen import chen
from .common import access_stats
from .OFU import ofu
from .ShiftsReduce import shifts_reduce


def afd(seq: list, variables: list, num_dbcs: int, num_domains: int):
    """Access Frequency based Distribution (paper Sec. III-A).

    Sort variables by access frequency in descending order (ties keep the
    original variable order), then distribute them round-robin over all DBCs.
    """
    for name, value in (("num_dbcs", num_dbcs), ("num_domains", num_domains)):
        if type(value) is not int or value <= 0:
            raise ValueError(f"{name} must be a positive integer")

    num_variables = len(variables)
    for time, var_idx in enumerate(seq):
        if type(var_idx) is not int or not 0 <= var_idx < num_variables:
            raise ValueError(f"Invalid variable index {var_idx!r} at access {time}")
    if num_variables > num_dbcs * num_domains:
        raise ValueError(f"{num_variables} variables exceed capacity of "
                         f"{num_dbcs} DBCs x {num_domains} domains")

    freq, _, _ = access_stats(seq, num_variables)
    order = sorted(range(num_variables), key=lambda x: freq[x], reverse=True)

    dbcs = [[] for _ in range(num_dbcs)]
    for i, var_idx in enumerate(order):
        dbcs[i % num_dbcs].append(var_idx)

    return dbcs


def afd_ofu(seq: list, variables: list, num_dbcs: int, num_domains: int):
    dbcs = afd(seq, variables, num_dbcs, num_domains)
    return ofu(dbcs, seq, len(variables))


def afd_chen(seq: list, variables: list, num_dbcs: int, num_domains: int):
    """AFD inter-DBC distribution paired with single-port Chen intra-DBC ordering."""
    dbcs = afd(seq, variables, num_dbcs, num_domains)
    return chen(dbcs, seq, len(variables), num_ports=1)


def afd_sr(seq: list, variables: list, num_dbcs: int, num_domains: int):
    """AFD inter-DBC distribution paired with single-port ShiftsReduce ordering."""
    dbcs = afd(seq, variables, num_dbcs, num_domains)
    return shifts_reduce(dbcs, seq, len(variables))
