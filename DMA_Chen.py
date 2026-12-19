from Chen import chen
from DMA_OFU import dma


def dma_chen(seq: list, variables: list, num_dbcs: int, num_domains: int):
    """Keep DMA's disjoint DBCs in first-use order and apply single-port Chen to the rest."""
    dbcs, k = dma(seq, variables, num_dbcs, num_domains)
    return dbcs[:k] + chen(dbcs[k:], seq, len(variables), num_ports=1)
