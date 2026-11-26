"""User-equilibrium assignment by path-based gradient projection, and the route flows it works with."""
from __future__ import annotations

import math

import numpy as np
from scipy.sparse import csc_matrix, csr_matrix
from scipy.sparse.csgraph import dijkstra

from .network import Network, _integers, _number, _Sealed, _whole

STALL_ITERATIONS = 50


class Flow(_Sealed):
    """Route flows on a network: the state of an assignment, and the point at which a certificate is evaluated.

    ``routes`` maps every ``(origin, destination)`` pair with demand to a list of ``(links, flow)`` pairs. ``links``
    lists the 0-based positions of the route's links in the network's link arrays, from the origin onwards, and
    ``flow`` is the number of trips on the route. The flows of a pair must add up to its demand, up to rounding.
    Build a Flow from the route flows of another solver to certify them. :func:`assign` also returns a Flow. A Flow
    copies its inputs and cannot be changed afterwards.
    """

    def __init__(self, network, routes):
        if not isinstance(network, Network):
            raise TypeError("network must be a certiflow Network")
        if not hasattr(routes, "items"):
            raise TypeError("routes must map (origin, destination) pairs to lists of (links, flow) pairs")
        extra = [pair for pair in routes if pair not in network.demand]
        if extra:
            raise ValueError(f"routes are given for {extra[0]}, which is not an OD pair with demand")
        links, od, flows = [], [], []
        for w, (pair, demand) in enumerate(zip(network._pairs, network._dem)):
            given = routes.get(pair)
            if not given:
                raise ValueError(f"OD pair {pair} has {demand:g} trips but no routes")
            total = 0.0
            for item in given:
                try:
                    route, value = item
                except (TypeError, ValueError):
                    raise ValueError(f"the routes of OD pair {pair} must be (links, flow) pairs") from None
                route = _integers(route, f"a route of OD pair {pair}")
                _check_route(network, pair, route)
                value = _number(value, f"a route flow of OD pair {pair}")
                if value < 0:
                    raise ValueError(f"a route flow of OD pair {pair} is negative ({value})")
                links.append(route)
                od.append(w)
                flows.append(value)
                total += value
            if abs(total - demand) > 1e-6 * demand:
                raise ValueError(f"the route flows of OD pair {pair} add up to {total:g}, not its demand {demand:g}")
        self._set(network, links, np.array(od, dtype=np.int64), np.array(flows, dtype=np.float64))
        self.rgap = _relative_gap(network, self.link_flows)
        self._freeze()

    def _set(self, network, links, od, flows):
        self.network = network
        self._links = links
        self._od = od
        self._h = flows
        self.rgap = None
        self.iterations = 0
        self.status = None
        self._best = []

    def _freeze(self):
        self._od.setflags(write=False)
        self._h.setflags(write=False)
        self._links = tuple(self._links)
        self._seal()

    @property
    def link_flows(self):
        """Link flows as floating-point numbers."""
        return _incidence(self.network.n_links, self._links) @ self._h

    @property
    def routes(self):
        """The route flows, in the form taken by the constructor."""
        out = {pair: [] for pair in self.network._pairs}
        for route, w, value in zip(self._links, self._od, self._h):
            out[self.network._pairs[w]].append((route.tolist(), float(value)))
        return out

    def _copy(self, network):
        flow = Flow.__new__(Flow)
        flow._set(network, list(self._links), self._od.copy(), self._h.copy())
        if network is self.network:
            flow.rgap, flow.iterations, flow.status, flow._best = self.rgap, self.iterations, self.status, \
                list(self._best)
        return flow


def assign(network, rgap=1e-10, max_iter=1200, start=None):
    """Solve the user equilibrium until the relative gap (TSTT - SPTT) / SPTT is at most ``rgap``.

    Each iteration gives every OD pair its shortest path if that is cheaper than all of the pair's routes, then
    makes one pass of path-based gradient projection (Jayakrishnan et al., 1994) over the pairs. ``start``
    continues from an earlier Flow, on the same network or on one with the same links, zones and demand, such as a
    scheme warm-started from its base. Iterations count from the first assignment on ``network``. The run also stops
    after ``max_iter`` iterations, or when the gap has not improved for 50 iterations, which happens once rounding
    dominates. The returned Flow records ``rgap``, ``iterations`` and ``status``, which is "converged",
    "iteration limit" or "stalled".
    """
    if not isinstance(network, Network):
        raise TypeError("network must be a certiflow Network")
    rgap = _number(rgap, "rgap")
    if rgap < 0:
        raise ValueError(f"rgap must not be negative, not {rgap}")
    max_iter = _whole(max_iter, "max_iter")
    if max_iter < 0:
        raise ValueError(f"max_iter must not be negative, not {max_iter}")
    if start is None:
        flow = _cold_start(network)
    else:
        if not isinstance(start, Flow):
            raise TypeError("start must be a Flow")
        if start.network is not network and not network._fits(start.network):
            raise ValueError("start comes from a network with other links, zones or demand, so its routes do not "
                             "fit this network")
        flow = start._copy(network)

    while True:
        incidence = _incidence(network.n_links, flow._links)
        x = incidence @ flow._h
        t = network.cost(x)
        dist, pred, keep, keys = _trees(network, t)
        sp = dist[network._orow, network._sink]
        sptt = float(network._dem @ sp)
        flow.rgap = _rgap(float(t @ x), sptt)
        if not math.isfinite(flow.rgap):
            raise ArithmeticError("link costs overflow double precision: check the capacities and the demand")
        best = min([flow.rgap] + flow._best[flow.iterations - 1:flow.iterations])
        del flow._best[flow.iterations:]
        flow._best.append(best)

        if flow.rgap <= rgap:
            flow.status = "converged"
            break
        if flow.iterations >= max_iter:
            flow.status = "iteration limit"
            break
        if flow.iterations >= STALL_ITERATIONS and best >= flow._best[flow.iterations - STALL_ITERATIONS]:
            flow.status = "stalled"
            break
        _add_routes(network, flow, incidence.T @ t, sp, pred, keep, keys)
        _projection_pass(network, flow, x, t)
        used = flow._h > 0
        flow._links = [p for p, u in zip(flow._links, used) if u]
        flow._od, flow._h = flow._od[used], flow._h[used]
        flow.iterations += 1
    flow._freeze()
    return flow


def _cold_start(network):
    dist, pred, keep, keys = _trees(network, network.cost(np.zeros(network.n_links)))
    unreached = ~np.isfinite(dist[network._orow, network._sink])
    if unreached.any():
        o, d = network._pairs[int(np.flatnonzero(unreached)[0])]
        rule = " without passing through zones below first_thru_node" if network.first_thru_node > 1 else ""
        raise ValueError(f"there is no route from zone {o} to zone {d}{rule}, but the pair has demand")
    flow = Flow.__new__(Flow)
    flow._set(network, [], np.zeros(0, dtype=np.int64), np.zeros(0))
    _add_routes(network, flow, np.zeros(0), np.zeros(len(network._dem)), pred, keep, keys)
    flow._h = network._dem.copy()
    return flow


def _add_routes(network, flow, cost, sp, pred, keep, keys):
    """Add the shortest path of every OD pair whose routes all cost more, keeping routes grouped by pair."""
    cheapest = np.full(len(network._dem), np.inf)
    np.minimum.at(cheapest, flow._od, cost)
    need = np.flatnonzero(sp < cheapest * (1 - 1e-14))
    if not len(need):
        return
    trees = {}
    for w in need.tolist():
        r = int(network._orow[w])
        if r not in trees:
            trees[r] = _tree_links(network, pred[r], keep, keys)
        flow._links.append(_trace(network, trees[r], network._sink[w], network._origins[r]))
    od = np.concatenate((flow._od, need))
    h = np.concatenate((flow._h, np.zeros(len(need))))
    order = np.argsort(od, kind="stable")
    flow._links = [flow._links[i] for i in order]
    flow._od, flow._h = od[order], h[order]


def _projection_pass(network, flow, x, t):
    """One pass over the OD pairs, with link flows and costs kept current.

    Each pair moves flow from its dearer routes to its cheapest by a Newton step on the pair's route costs, whose
    curvature is the sum of the cost slopes on the links where the two routes differ.
    """
    s = network._slope_at(x, slice(None))
    on_best = np.zeros(network.n_links, dtype=bool)
    od, h = flow._od, flow._h
    starts = np.flatnonzero(np.concatenate(([True], od[1:] != od[:-1]))).tolist() + [len(od)]
    for w, (lo, hi) in enumerate(zip(starts[:-1], starts[1:])):
        if hi - lo == 1:
            continue
        routes, hs = flow._links[lo:hi], h[lo:hi]
        c = [t[p].sum() for p in routes]
        k = min(range(hi - lo), key=c.__getitem__)
        best = routes[k]
        on_best[best] = True
        s_best = s[best].sum()
        moved = 0.0
        changed = [best]
        for i, p in enumerate(routes):
            if i == k or hs[i] == 0.0 or c[i] <= c[k]:
                continue
            curvature = s[p].sum() + s_best - 2.0 * s[p[on_best[p]]].sum()
            step = hs[i] if curvature <= 0.0 else min(hs[i], (c[i] - c[k]) / curvature)
            hs[i] -= step
            x[p] -= step
            moved += step
            changed.append(p)
        on_best[best] = False
        if moved:
            hs[k] = network._dem[w] - (hs.sum() - hs[k])
            x[best] += moved
            idx = np.concatenate(changed)
            t[idx] = network._cost_at(x, idx)
            s[idx] = network._slope_at(x, idx)


def _incidence(n_links, links):
    lengths = np.fromiter((len(p) for p in links), dtype=np.int64, count=len(links))
    rows = np.concatenate(links) if links else np.zeros(0, dtype=np.int64)
    cols = np.repeat(np.arange(len(links)), lengths)
    return csc_matrix((np.ones(len(rows)), (rows, cols)), shape=(n_links, len(links)))


def _graph(network, cost):
    """The cheapest link between each pair of nodes of the shortest-path graph, as a sparse matrix.

    Zero costs stay as explicit entries, which scipy treats as edges. Also returns the link behind each entry and
    the sorted keys ``tail * n + head`` that locate it.
    """
    order = np.lexsort((cost, network._head_sp, network._tail))
    tail, head = network._tail[order], network._head_sp[order]
    first = np.ones(len(order), dtype=bool)
    first[1:] = (tail[1:] != tail[:-1]) | (head[1:] != head[:-1])
    keep = order[first]
    n = network._n_sp
    graph = csr_matrix((cost[keep], (network._tail[keep], network._head_sp[keep])), shape=(n, n))
    return graph, keep, network._tail[keep] * n + network._head_sp[keep]


def _trees(network, cost):
    graph, keep, keys = _graph(network, cost)
    dist, pred = dijkstra(graph, directed=True, indices=network._origins, return_predecessors=True)
    return dist, pred, keep, keys


def _tree_links(network, pred, keep, keys):
    """For each node, the link through which the shortest-path tree reaches it."""
    into = np.full(network._n_sp, -1, dtype=np.int64)
    reached = np.flatnonzero(pred >= 0)
    # scipy returns 32-bit predecessors, whose product with the node count would overflow on large networks.
    into[reached] = keep[np.searchsorted(keys, pred[reached].astype(np.int64) * network._n_sp + reached)]
    return into


def _trace(network, into, sink, origin):
    links = []
    v = sink
    while v != origin:
        a = into[v]
        links.append(a)
        v = network._tail[a]
    route = np.array(links[::-1], dtype=np.int64)
    route.setflags(write=False)
    return route


def _rgap(tstt, sptt):
    """The relative gap (TSTT - SPTT) / SPTT."""
    if sptt == 0:
        raise ValueError("every trip has a route that costs nothing, so the relative gap is undefined: give the "
                         "links positive free-flow times")
    return (tstt - sptt) / sptt


def _relative_gap(network, x):
    t = network.cost(x)
    dist = _trees(network, t)[0]
    return _rgap(float(t @ x), float(network._dem @ dist[network._orow, network._sink]))


def _check_route(network, pair, links):
    origin, dest = pair
    if len(links) == 0 or links.min() < 0 or links.max() >= network.n_links:
        raise ValueError(f"route {links.tolist()} of OD pair {pair} is not a list of link positions from 0 to "
                         f"{network.n_links - 1}")
    nodes = np.concatenate(([network.init_node[links[0]]], network.term_node[links]))
    if nodes[0] != origin or nodes[-1] != dest or not np.array_equal(network.init_node[links[1:]], nodes[1:-1]):
        raise ValueError(f"route {links.tolist()} does not lead from {origin} to {dest}")
    if len(np.unique(nodes)) != len(nodes):
        raise ValueError(f"route {links.tolist()} of OD pair {pair} visits a node twice")
    if (nodes[1:-1] < min(network.first_thru_node, network.zones + 1)).any():
        raise ValueError(f"route {links.tolist()} of OD pair {pair} passes through a zone that cannot be crossed")
