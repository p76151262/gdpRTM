"""Single-port ShiftsReduce (Khan et al., ACM TACO 2019, Algorithm 1)."""

from collections import Counter

from .Chen import build_access_graph, total_edge_weights


def _extend(graph, side, scores, vertex):
    """Grow a side from the center outwards, then apply the journal's Tie-break."""
    fixed, last = side[-2:]
    side.append(vertex)
    scores.update(graph[vertex])

    # Both scores use the updated group minus the previous endpoint (line 2).
    # The endpoint has no self-loop, so only the new vertex needs a deduction.
    edges = graph[vertex]
    if (scores[vertex] - edges.get(last, 0) == scores[last]
            and edges.get(fixed, 0) > graph[last].get(fixed, 0)):
        side[-2], side[-1] = vertex, last


def order_vertices(graph: dict[int, dict[int, int]]) -> list[int]:
    """Order one undirected access graph. Equal argmax scores use input order."""
    if len(graph) < 3:
        # Both orientations have identical cost with free first alignment.
        return list(graph)

    weights = total_edge_weights(graph)
    center = max(graph, key=weights.get)
    remaining = dict.fromkeys(graph)
    del remaining[center]

    # Lines 5-8 pick both neighbors by their edge to the center alone.
    def seed_side():
        neighbor = max(remaining, key=lambda v: graph[center].get(v, 0))
        del remaining[neighbor]
        scores = Counter(graph[center])
        scores.update(graph[neighbor])
        return [center, neighbor], scores

    right, right_scores = seed_side()
    left, left_scores = seed_side()

    def global_score(v):
        # The shared center contributes only once to the union of the sides.
        return left_scores[v] + right_scores[v] - graph[center].get(v, 0)

    while remaining:
        v = max(remaining, key=global_score)
        del remaining[v]
        # Local affinity, then the edge to the outermost vertex. Exact ties go right.
        left_key = (left_scores[v], graph[v].get(left[-1], 0))
        right_key = (right_scores[v], graph[v].get(right[-1], 0))
        if left_key > right_key:
            _extend(graph, left, left_scores, v)
        else:
            _extend(graph, right, right_scores, v)

    return left[::-1] + right[1:]


def shifts_reduce(dbcs: list[list[int]], seq: list[int], num_variables: int) -> list[list[int]]:
    """Reorder each supplied DBC independently, preserving global variable IDs.

    Like chen(), allow accesses to other DBCs in the full trace. Only successive
    accesses in each DBC's own subsequence contribute edges to its graph.
    """
    if type(num_variables) is not int or num_variables < 0:
        raise ValueError("num_variables must be a nonnegative integer")

    locations = {}
    traces = [[] for _ in dbcs]
    for i, dbc in enumerate(dbcs):
        for local, v in enumerate(dbc):
            if type(v) is not int or not 0 <= v < num_variables:
                raise ValueError(f"Invalid variable index {v!r}")
            if v in locations:
                raise ValueError(f"Duplicate variable index {v}")
            locations[v] = (i, local)

    for v in seq:
        if type(v) is not int or not 0 <= v < num_variables:
            raise ValueError(f"Invalid variable index {v!r}")
        if v in locations:
            i, local = locations[v]
            traces[i].append(local)

    layouts = []
    for dbc, trace in zip(dbcs, traces):
        graph = build_access_graph(trace, [str(v) for v in dbc])
        layouts.append([dbc[v] for v in order_vertices(graph)])
    return layouts
