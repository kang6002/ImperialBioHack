"""Disease-blind negative control for the *shipped* (A5) partner features."""
from collections import Counter
from io import StringIO
import random

import pandas as pd


def signature(edges, atlas):
    """Per-node outgoing, incoming, unique, and atlas-observed partner counts."""
    neighbours = set(edges) | {(b, a) for a, b in edges}
    return (Counter(a for a, _ in edges), Counter(b for _, b in edges),
            Counter(a for a, _ in neighbours), Counter(a for a, b in neighbours if b in atlas))


def rewire(edges, atlas, seed):
    """Swap destinations of single-direction atlas edges. Reject loops, duplicates and new reciprocals."""
    rng = random.Random(seed)
    graph = set(edges)
    movable = sorted((a, b) for a, b in graph if a in atlas and b in atlas and (b, a) not in graph)
    n = len(movable)
    if n < 2:
        raise ValueError("Not enough movable edges to generate a null")
    accepted = 0
    for _ in range(10 * n):
        i, j = rng.sample(range(n), 2)
        a, b = movable[i]
        c, d = movable[j]
        if len({a, b, c, d}) != 4 or any(e in graph for e in ((a, d), (d, a), (c, b), (b, c))):
            continue
        graph.remove((a, b))
        graph.remove((c, d))
        movable[i], movable[j] = (a, d), (c, b)
        graph.update((movable[i], movable[j]))
        accepted += 1
    if signature(graph, atlas) != signature(edges, atlas) or any(a == b for a, b in graph):
        raise ValueError("Degree, role, measured-partner or simple-graph invariant broken")
    original = {tuple(sorted(e)) for e in edges}
    shuffled = {tuple(sorted(e)) for e in graph}
    return graph, dict(movable_edges=n, proposed_swaps=10*n, accepted_swaps=accepted,
                       undirected_edge_retention=len(original & shuffled) / len(original))


def partner_values(bucket, expression, de):
    z = de.filter(regex=r"^z_.*_ivh$")
    return pd.DataFrame({"lr_has_focus_partner": bucket.eq(1).astype(float),
                         "lr_partner_focus_logcpm": expression.focus_logcpm_all,
                         "lr_partner_up_ivh": z.max(axis=1),
                         "lr_partner_up_fib": z.filter(like="_fib_").max(axis=1),
                         "lr_partner_up_mac": z.filter(regex="_(mac|mono)_").max(axis=1)})


def features(edges, values):
    neighbours = edges | {(b, a) for a, b in edges}
    pairs = pd.DataFrame(sorted(neighbours), columns=["gene", "partner"])
    maxima = (pairs.join(values, on="partner").fillna(0).groupby("gene")[values.columns].max()
              .reindex(values.index, fill_value=0).clip(lower=0))
    # The production builder serializes with %.4g; use exactly its input precision in every arm.
    return pd.read_csv(StringIO(maxima.to_csv(float_format="%.4g")), index_col=0).astype(float)
