"""DMA distribution followed by single-port ShiftsReduce."""

from DMA_OFU import dma
from ShiftsReduce import shifts_reduce


def dma_sr(seq: list, variables: list, num_dbcs: int, num_domains: int):
    """Preserve the disjoint DBCs and reorder only the remaining DBCs."""
    dbcs, k = dma(seq, variables, num_dbcs, num_domains)
    return dbcs[:k] + shifts_reduce(dbcs[k:], seq, len(variables))
