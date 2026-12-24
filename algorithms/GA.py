"""Genetic algorithm data placement baseline (GDP-RTM Section III-C & IV-A)."""

from random import Random

from .AFD import afd_ofu
from .common import access_stats, shift_cost
from .DMA import dma_chen, dma_ofu, dma_sr
from .RW import _sample


DEFAULT_MU = 100
DEFAULT_LAMBDA = 100
DEFAULT_GENERATIONS = 200
DEFAULT_TOURNAMENT_SIZE = 4
DEFAULT_SEED = 0

# Skewed mutation weights: non-destructive (move + transpose) vs destructive
# (full random permutation of each DBC) in a 10 : 3 ratio (Sec. III-C).
_MUTATION_WEIGHTS = (5, 5, 3)


def _compress_seq(seq: list[int]) -> list[int]:
    """Drop consecutive identical accesses (they always incur zero shifts)."""
    compressed = []
    prev = None
    for var_idx in seq:
        if var_idx != prev:
            compressed.append(var_idx)
            prev = var_idx
    return compressed


def _fitness(
    dbcs: list[list[int]],
    seq: list[int],
    initial_port: int | None = None,
) -> int:
    return sum(shift_cost(dbcs, seq, initial_port=initial_port))


def _tournament_select(
    population: list[tuple[int, list[list[int]]]],
    tournament_size: int,
    rng: Random,
) -> list[list[int]]:
    k = min(tournament_size, len(population))
    contenders = rng.sample(population, k)
    return min(contenders, key=lambda item: item[0])[1]


def _crossover(
    parent1: list[list[int]],
    parent2: list[list[int]],
    first_use_order: list[int],
    num_domains: int,
    rng: Random,
) -> tuple[list[list[int]], list[list[int]]]:
    """2-fold crossover swapping DBC assignments of a first-use slice V_swap."""
    child1 = [list(dbc) for dbc in parent1]
    child2 = [list(dbc) for dbc in parent2]
    n = len(first_use_order)
    if n < 2 or len(parent1) < 2:
        return child1, child2

    f, l = sorted(rng.sample(range(n), 2))
    v_swap = first_use_order[f : l + 1]

    loc1 = {v: r for r, dbc in enumerate(parent1) for v in dbc}
    loc2 = {v: s for s, dbc in enumerate(parent2) for v in dbc}
    moves = [(v, loc1[v], loc2[v]) for v in v_swap if loc1[v] != loc2[v]]
    if not moves:
        return child1, child2

    # Check if applying all swaps simultaneously respects num_domains.
    sizes1 = [len(dbc) for dbc in child1]
    sizes2 = [len(dbc) for dbc in child2]
    for _, r, s in moves:
        sizes1[r] -= 1
        sizes1[s] += 1
        sizes2[s] -= 1
        sizes2[r] += 1

    if max(sizes1) <= num_domains and max(sizes2) <= num_domains:
        moved = {v for v, _, _ in moves}
        child1 = [[v for v in dbc if v not in moved] for dbc in child1]
        child2 = [[v for v in dbc if v not in moved] for dbc in child2]
        for v, r, s in moves:
            child1[s].append(v)
            child2[r].append(v)
        return child1, child2

    # Capacity-safe fallback when simultaneous swaps would overflow a DBC.
    for v, r, s in moves:
        if len(child1[s]) < num_domains and len(child2[r]) < num_domains:
            child1[r].remove(v)
            child1[s].append(v)
            child2[s].remove(v)
            child2[r].append(v)
    return child1, child2


def _mutate(
    individual: list[list[int]],
    num_domains: int,
    rng: Random,
) -> list[list[int]]:
    """Apply one of the three paper mutations (ratio 10 : 3 against op 3)."""
    dbcs = [list(dbc) for dbc in individual]

    non_empty = [i for i, dbc in enumerate(dbcs) if dbc]
    has_move = (
        len(dbcs) >= 2
        and bool(non_empty)
        and any(
            any(j != i and len(dbcs[j]) < num_domains for j in range(len(dbcs)))
            for i in non_empty
        )
    )
    transposable = [i for i, dbc in enumerate(dbcs) if len(dbc) >= 2]
    has_transpose = bool(transposable)
    has_permute = has_transpose

    ops = []
    weights = []
    if has_move:
        ops.append("move")
        weights.append(_MUTATION_WEIGHTS[0])
    if has_transpose:
        ops.append("transpose")
        weights.append(_MUTATION_WEIGHTS[1])
    if has_permute:
        ops.append("permute")
        weights.append(_MUTATION_WEIGHTS[2])

    if not ops:
        return dbcs

    choice = rng.choices(ops, weights=weights, k=1)[0]
    if choice == "move":
        # Pick a non-empty source DBC that has at least one non-full target DBC.
        valid_sources = [
            i for i in non_empty
            if any(j != i and len(dbcs[j]) < num_domains for j in range(len(dbcs)))
        ]
        src = rng.choice(valid_sources)
        valid_targets = [
            j for j in range(len(dbcs)) if j != src and len(dbcs[j]) < num_domains
        ]
        dst = rng.choice(valid_targets)
        pos = rng.randrange(len(dbcs[src]))
        var_idx = dbcs[src].pop(pos)
        dbcs[dst].append(var_idx)
    elif choice == "transpose":
        dbc_idx = rng.choice(transposable)
        i, j = rng.sample(range(len(dbcs[dbc_idx])), 2)
        dbcs[dbc_idx][i], dbcs[dbc_idx][j] = dbcs[dbc_idx][j], dbcs[dbc_idx][i]
    else:
        for dbc in dbcs:
            rng.shuffle(dbc)

    return dbcs


def _initial_population(
    seq: list[int],
    variables: list,
    num_dbcs: int,
    num_domains: int,
    mu: int,
    rng: Random,
    seed_heuristics: bool,
) -> list[list[list[int]]]:
    population: list[list[list[int]]] = []
    if seed_heuristics:
        for heuristic in (dma_sr, dma_chen, dma_ofu, afd_ofu):
            if len(population) >= mu:
                break
            try:
                candidate = heuristic(seq, variables, num_dbcs, num_domains)
            except ValueError:
                continue
            population.append([list(dbc) for dbc in candidate])

    n = len(variables)
    while len(population) < mu:
        population.append(_sample(n, num_dbcs, num_domains, rng))
    return population


def ga(
    seq: list[int],
    variables: list,
    num_dbcs: int,
    num_domains: int,
    *,
    mu: int = DEFAULT_MU,
    lambd: int = DEFAULT_LAMBDA,
    generations: int = DEFAULT_GENERATIONS,
    tournament_size: int = DEFAULT_TOURNAMENT_SIZE,
    seed: int = DEFAULT_SEED,
    seed_heuristics: bool = True,
    initial_port: int | None = None,
) -> list[list[int]]:
    """Find a low-shift multi-DBC placement using a (mu + lambda) GA."""
    for name, value in (
        ("num_dbcs", num_dbcs),
        ("num_domains", num_domains),
        ("mu", mu),
        ("lambd", lambd),
        ("generations", generations),
        ("tournament_size", tournament_size),
    ):
        if type(value) is not int or value <= 0:
            raise ValueError(f"{name} must be a positive integer")

    n = len(variables)
    if n > num_dbcs * num_domains:
        raise ValueError(
            f"{n} variables exceed capacity of {num_dbcs} DBCs x {num_domains} domains"
        )
    for time, var_idx in enumerate(seq):
        if type(var_idx) is not int or not 0 <= var_idx < n:
            raise ValueError(f"Invalid variable index {var_idx!r} at access {time}")

    if n == 0:
        return [[] for _ in range(num_dbcs)]

    rng = Random(seed)
    _, first, _ = access_stats(seq, n)
    never = len(seq)
    first_use_order = sorted(
        range(n), key=lambda v: first[v] if first[v] != -1 else never
    )
    eval_seq = _compress_seq(seq)

    init_pop = _initial_population(
        seq, variables, num_dbcs, num_domains, mu, rng, seed_heuristics
    )
    population = [(_fitness(ind, eval_seq, initial_port), ind) for ind in init_pop]

    for _ in range(generations):
        offspring: list[tuple[int, list[list[int]]]] = []
        while len(offspring) < lambd:
            p1 = _tournament_select(population, tournament_size, rng)
            p2 = _tournament_select(population, tournament_size, rng)
            c1, c2 = _crossover(p1, p2, first_use_order, num_domains, rng)
            m1 = _mutate(c1, num_domains, rng)
            offspring.append((_fitness(m1, eval_seq, initial_port), m1))
            if len(offspring) < lambd:
                m2 = _mutate(c2, num_domains, rng)
                offspring.append((_fitness(m2, eval_seq, initial_port), m2))

        combined = population + offspring
        combined.sort(key=lambda item: item[0])
        population = combined[:mu]

    best = min(population, key=lambda item: item[0])[1]
    return [list(dbc) for dbc in best]
