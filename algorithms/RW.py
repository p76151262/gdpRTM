"""Random walk placement baseline (paper Sections III-C and IV-A)."""

from random import Random

from .common import shift_cost


DEFAULT_ITERATIONS = 60_000
DEFAULT_SEED = 0


def _sample(num_variables, num_dbcs, num_domains, rng):
    dbcs = [[] for _ in range(num_dbcs)]
    available = dbcs.copy()
    # A uniform global permutation induces a uniform order within each DBC
    # because the DBC choices depend only on remaining capacity.
    order = list(range(num_variables))
    rng.shuffle(order)
    for var_idx in order:
        dbc = rng.choice(available)
        dbc.append(var_idx)
        if len(dbc) == num_domains:
            available.remove(dbc)
    return dbcs


def rw(seq: list, variables: list, num_dbcs: int, num_domains: int, *,
       iterations: int = DEFAULT_ITERATIONS, seed: int = DEFAULT_SEED,
       initial_port: int | None = None) -> list[list[int]]:
    """Return the first minimum-cost placement among independent samples."""
    for name, value in (("num_dbcs", num_dbcs), ("num_domains", num_domains),
                        ("iterations", iterations)):
        if type(value) is not int or value <= 0:
            raise ValueError(f"{name} must be a positive integer")

    n = len(variables)
    if n > num_dbcs * num_domains:
        raise ValueError(f"{n} variables exceed capacity of "
                         f"{num_dbcs} DBCs x {num_domains} domains")
    for time, var_idx in enumerate(seq):
        if type(var_idx) is not int or not 0 <= var_idx < n:
            raise ValueError(f"Invalid variable index {var_idx!r} at access {time}")

    rng = Random(seed)
    candidates = (_sample(n, num_dbcs, num_domains, rng) for _ in range(iterations))
    return min(
        candidates,
        key=lambda dbcs: sum(shift_cost(dbcs, seq, initial_port=initial_port)),
    )
