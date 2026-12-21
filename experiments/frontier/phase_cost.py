"""Count 3c/8 phase cycles without building the product of their layers."""
from collections import defaultdict
from math import prod


def relation():
    return [defaultdict(set) for _ in range(5)]


def order_code(j, vertex, bound):
    # The smallest code around the cycle finds the first difference
    # from the saved chronological lower bound. Odd means >=.
    for i, value in enumerate(vertex):
        index = j+5*i
        if index < len(bound) and value != bound[index]:
            return 2*index + (value > bound[index])
    return 17


def cycles(graph, bound=()):
    """Count closed assignments, then those respecting the lexical bound."""
    seed = min(range(5), key=lambda j: len(graph[j]))
    total = allowed = 0
    for start in graph[seed]:
        j = seed
        paths = {(start, order_code(j, start, bound)): 1}
        for _ in range(4):
            new = defaultdict(int)
            dest = (j+3) % 5
            for (vertex, code), count in paths.items():
                for target in graph[j].get(vertex, ()):
                    key = target, min(code, order_code(dest, target, bound))
                    new[key] += count
            paths = new
            j = dest
        for (last, code), count in paths.items():
            if start in graph[j].get(last, ()):
                total += count
                if code & 1:
                    allowed += count
    return total, allowed


def edges(graph):
    return sum(len(targets) for layer in graph for targets in layer.values())


def second_period(b, components, bound, inverse):
    """Connect two first-period components through hidden second-period rows.

    For j >= 3, only U[j] is needed. Otherwise both U[j] and U[j+5]
    are needed, and the latter must give the former. All five edges use
    disjoint sets of U variables, making this test exact for 16 equations.
    """
    graph = relation()
    for j, layer in enumerate(components):
        for vertex in layer:
            for target in components[(j+3) % 5]:
                us = inverse(b[j], vertex[0], target[-1])
                if us and (j >= 3 or any(inverse(b[j+5], vertex[1], u) for u in us)):
                    graph[j][vertex].add(target)
    total, allowed = cycles(graph, bound)
    return dict(band_vertices=sum(map(len, components)), band_edges=edges(graph),
                band_total=total, band_allowed=allowed)


def observed(suffixes, bound):
    """Project the surviving relation onto the same five pairs of layers."""
    graph = relation()
    for row in suffixes:
        if len(row) != 8:
            raise ValueError('the phase graph requires one complete period')
        parts = [row[j::5] for j in range(5)]
        for j, part in enumerate(parts):
            graph[j][part].add(parts[(j+3) % 5])
    total, allowed = cycles(graph, bound)
    assert total >= allowed >= len(suffixes)
    return dict(vertices=sum(map(len, graph)), edges=edges(graph),
                product=prod(map(len, graph)), closure=total, allowed=allowed)
