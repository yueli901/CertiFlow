"""Certified intervals for the equilibrium total cost (Theorem 1 of the paper), evaluated in verified arithmetic.

Route flows are repaired in exact integer arithmetic so that the link flows are exactly feasible. Every other
quantity is evaluated in IEEE double precision with each result moved one step outwards, so rounding can only widen
the interval. BPR powers are whole numbers and are evaluated by repeated multiplication.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
from scipy.sparse.csgraph import dijkstra

from . import _format
from .network import SCALE
from .solver import Flow, _graph, _rgap, _trees

TWO_53 = 2.0 ** 53


@dataclass(frozen=True)
class Certificate:
    """A certified interval ``[lower, upper]`` for the equilibrium total cost of a network.

    ``estimate`` is the shortest-path travel time (SPTT) at the certified flow, the usual estimate of the equilibrium
    total cost, and ``error_bound`` bounds its distance from the equilibrium total cost. ``rgap`` is the relative
    gap of the flow.
    """

    lower: float
    upper: float
    estimate: float
    rgap: float

    @property
    def half_width(self):
        """An upper bound on half the width of the interval."""
        return float(_up((self.upper - self.lower) / 2))

    @property
    def error_bound(self):
        """An upper bound on the distance between ``estimate`` and the equilibrium total cost."""
        return float(max(_up(self.estimate - self.lower), _up(self.upper - self.estimate)))

    def __str__(self):
        estimate = _format.near(self.estimate, 10)
        return (f"equilibrium total cost {estimate} in [{_format.down(self.lower, 10)}, {_format.up(self.upper, 10)}], "
                f"error bound {_format.error_bound(estimate, self.lower, self.upper, 3)}, at relative gap "
                f"{_format.near(self.rgap, 2)}")


def certify(flow):
    """Certified interval for the equilibrium total cost of the network of ``flow`` (Theorem 1 of the paper).

    The interval is ``[SPTT - psi * sqrt(G), TSTT + psi * sqrt(G)]`` at the route flows, after they are repaired to
    add up exactly to each pair's demand. ``G`` is the gap TSTT - SPTT and ``psi`` the externality weight. It holds
    at any route flows, however far from equilibrium. Raises ``ArithmeticError`` when the interval cannot be
    computed in double precision, for example when link costs overflow.
    """
    if not isinstance(flow, Flow):
        raise TypeError("certify takes a Flow, from assign or built from route flows")
    network = flow.network
    x_near, x_lo, x_up = _repaired_link_flows(network, flow)
    p = (network.free_flow_time, network.b, network.capacity, network.power)
    c_lo, c_up = _cost_bounds(*p, x_lo, x_up)
    if not (np.isfinite(c_lo).all() and np.isfinite(c_up).all()):
        raise ArithmeticError("link costs overflow double precision at these flows")
    tstt_up = _up(math.fsum(_up(x_up * c_up)))
    sptt_lo = _sptt_lower(network, c_lo)
    gap_up = _up(tstt_up - sptt_lo)
    if not gap_up >= 0:
        raise ArithmeticError("the bound on the total cost fell below the bound on the shortest-path cost, which "
                              "signals a numerical fault: please report it")
    psi_up = _psi_upper(p, x_lo, x_up, gap_up)
    reach = _up(psi_up * _up(math.sqrt(gap_up)))
    lower, upper = float(_down(sptt_lo - reach)), float(_up(tstt_up + reach))
    if not (math.isfinite(lower) and math.isfinite(upper) and lower <= upper):
        raise ArithmeticError("the certificate is not finite in double precision")

    t = network.cost(x_near)
    sptt = float(network._dem @ _trees(network, t)[0][network._orow, network._sink])
    return Certificate(lower, upper, sptt, _rgap(float(t @ x_near), sptt))


def _repaired_units(network, flow):
    """Route flows in whole units of 2**-80 trips, each rounded down and then completed on its pair's largest route,
    so that every pair's units add up exactly to its demand. Returns the units of the routes and of the links."""
    h, od = flow._h, flow._od
    if not (np.isfinite(h).all() and (h >= 0).all()):
        raise ValueError("route flows must be finite and not negative")
    starts = np.flatnonzero(np.concatenate(([True], od[1:] != od[:-1]))) if len(od) else np.zeros(0, dtype=int)
    if not np.array_equal(od[starts], np.arange(len(network._dem))):
        raise ValueError("every OD pair needs routes, grouped by pair")
    bounds = starts.tolist() + [len(od)]
    route_units, link_units = [], [0] * network.n_links
    for w, (lo, hi) in enumerate(zip(bounds[:-1], bounds[1:])):
        units = [int(v * SCALE) for v in h[lo:hi].tolist()]
        k = max(range(len(units)), key=units.__getitem__)
        units[k] += int(network._dem[w] * SCALE) - sum(units)
        if units[k] < 0:
            raise ValueError(f"the route flows of OD pair {network._pairs[w]} add up to more than its demand")
        for route, u in zip(flow._links[lo:hi], units):
            if u:
                for a in route.tolist():
                    link_units[a] += u
        route_units.extend(units)
    return route_units, link_units


def _repaired_link_flows(network, flow):
    """The repaired link flows as nearest doubles, with an enclosure one step either side."""
    x = np.array([v / SCALE for v in _repaired_units(network, flow)[1]])
    return x, np.maximum(_down(x), 0.0), _up(x)


def _cost_bounds(fft, b, cap, power, x_lo, x_up):
    """Lower and upper bounds on the link costs at any flows from ``x_lo`` to ``x_up``."""
    if (power != np.floor(power)).any():
        raise ValueError("certificates need whole-number BPR powers")
    r_lo, r_up = np.maximum(_down(x_lo / cap), 0.0), _up(x_up / cap)
    p_lo, p_up = r_lo.copy(), r_up.copy()
    for k in range(2, int(power.max(initial=1)) + 1):
        m = power >= k
        p_lo[m] = np.maximum(_down(p_lo[m] * r_lo[m]), 0.0)
        p_up[m] = _up(p_up[m] * r_up[m])
    lo = np.maximum(_down(fft * _down(1.0 + _down(b * p_lo))), 0.0)
    up = _up(fft * _up(1.0 + _up(b * p_up)))
    return lo, up


def _sptt_lower(network, c_lo):
    """A lower bound on the SPTT at link costs of at least ``c_lo``.

    The costs are rounded down to multiples of a power of two small enough that every distance Dijkstra's algorithm
    forms is an integer multiple below 2**53, so its additions are exact.
    """
    dist = _trees(network, c_lo)[0]
    if not np.isfinite(dist[network._orow, network._sink]).all():
        raise ValueError("an OD pair with demand has no route")
    reach = 2.0 * dist[np.isfinite(dist)].max() + c_lo.max() + 1.0
    scale = 2.0 ** (52 - math.ceil(math.log2(reach)))
    c_int = np.floor(c_lo * scale)
    graph = _graph(network, c_int)[0]
    d_int = dijkstra(graph, directed=True, indices=network._origins)
    if d_int[np.isfinite(d_int)].max() + c_int.max() >= TWO_53:
        raise ArithmeticError("shortest-path distances are too large for exact addition")
    sp = d_int[network._orow, network._sink] / scale
    return _down(math.fsum(np.maximum(_down(network._dem * sp), 0.0)))


def _psi_upper(params, x_lo, x_up, gap_up):
    """An upper bound on the externality weight psi of Theorem 1.

    For each link with nonconstant cost, the step ``z`` is moved until a lower bound on ``(t(x + z) - t(x)) * z``
    reaches the gap. The secant slope over that step bounds the slope of the paper, since BPR costs are convex.
    """
    fft, b, cap, power = params
    v = (fft > 0) & (b > 0)
    fft, b, cap, power, xl, xu = fft[v], b[v], cap[v], power[v], x_lo[v], x_up[v]
    t_lo_x, t_up_x = _cost_bounds(fft, b, cap, power, xl, xu)

    def enough(z):
        t_lo_moved = _cost_bounds(fft, b, cap, power, _down(xl + z), xu)[0]
        return _down(np.maximum(_down(t_lo_moved - t_up_x), 0.0) * z) >= gap_up

    slope = fft * b * power / cap * (np.maximum(xu, cap * 1e-3) / cap) ** (power - 1)
    z = np.sqrt(gap_up / slope)
    for _ in range(4400):
        short = ~enough(z)
        long = ~short & enough(z / 2)
        if not (short.any() or long.any()):
            break
        z = np.where(short, z * 2, np.where(long, z / 2, z))
    else:
        raise ArithmeticError("no step meets the gap")
    lo, hi = z / 2, z
    for _ in range(64):
        mid = (lo + hi) / 2
        ok = enough(mid)
        hi, lo = np.where(ok, mid, hi), np.where(ok, lo, mid)

    secant = _up(_up(_cost_bounds(fft, b, cap, power, xl, _up(xu + hi))[1] - t_lo_x) / hi)
    return _up(math.sqrt(_up(math.fsum(_up(secant * _up(xu * xu))))))


def _down(v):
    return np.nextafter(v, -np.inf)


def _up(v):
    return np.nextafter(v, np.inf)
