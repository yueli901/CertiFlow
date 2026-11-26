"""Certified incremental appraisal of a set of schemes (Algorithm 1 of the paper)."""
from __future__ import annotations

import csv
import math
import time
from dataclasses import dataclass
from pathlib import Path

from . import _format
from .certificate import _down, _up, certify
from .network import Network, _number, _whole
from .solver import assign

BASE_GAPS = (1e-8, 3e-9, 1e-9, 3e-10, 1e-10, 3e-11, 1e-11, 3e-12, 1e-12, 3e-13, 1e-13)
SCHEME_GAPS = (1e-6, 3e-7, 1e-7, 3e-8, 1e-8, 3e-9, 1e-9, 3e-10, 1e-10, 3e-11, 1e-11, 3e-12, 1e-12)
COLUMNS = ("scheme", "estimate", "lower", "upper", "error_bound", "tolerance", "accuracy_met", "status", "sign",
           "rgap", "iterations", "seconds")
SCHEME_COLUMNS = ("scheme", "init_node", "term_node", "capacity_multiplier")


@dataclass(frozen=True)
class Benefit:
    """The certified benefit of one scheme: the fall in equilibrium total travel cost from the base network.

    The benefit lies in ``[lower, upper]``. ``estimate`` is the base SPTT minus the scheme SPTT, and ``error_bound``
    bounds its distance from the benefit. ``status`` says why the scheme's assignment stopped: "accuracy met" when
    ``error_bound`` is within ``tolerance``, otherwise "iteration limit", "stalled" or "checkpoints exhausted"
    (relative gap 1e-12 was reached). ``cost`` is the certified interval for the scheme's equilibrium total cost.
    """

    scheme: str
    estimate: float
    lower: float
    upper: float
    error_bound: float
    tolerance: float
    status: str
    rgap: float
    iterations: int
    seconds: float
    cost: tuple

    @property
    def accuracy_met(self):
        return self.status == "accuracy met"

    @property
    def sign(self):
        return "positive" if self.lower > 0 else "negative" if self.upper < 0 else "unresolved"


class Appraisal:
    """The result of :func:`appraise`: the certified base and the certified benefit of every scheme.

    ``appraisal[name]`` is the :class:`Benefit` of a scheme, and iterating gives the benefits in order.
    ``print(appraisal)`` shows the table, and :meth:`to_csv` writes it. ``base`` is the certificate of the base
    network, ``base_status`` says why its assignment stopped, and ``tc0`` is the total cost that scales ``eps_abs``.
    """

    def __init__(self, base, base_status, benefits, eps_abs, eps_rel, tc0):
        self.base = base
        self.base_status = base_status
        self.benefits = benefits
        self.eps_abs, self.eps_rel, self.tc0 = eps_abs, eps_rel, tc0

    def __getitem__(self, scheme):
        return self.benefits[scheme]

    def __iter__(self):
        return iter(self.benefits.values())

    def __len__(self):
        return len(self.benefits)

    def compare(self, first, second):
        """Certified interval for the benefit of scheme ``first`` minus that of scheme ``second``.

        The base cancels (Corollary 2 of the paper), so a positive lower end certifies that ``first`` has the
        larger benefit even when neither benefit meets its tolerance.
        """
        a, b = self.benefits[first].cost, self.benefits[second].cost
        return float(_down(b[0] - a[1])), float(_up(b[1] - a[0]))

    def largest(self):
        """The scheme certified to have the largest benefit, or None if no scheme is certified to."""
        for name in self.benefits:
            if all(self.compare(name, other)[0] > 0 for other in self.benefits if other != name):
                return name
        return None

    def rows(self):
        """One dict per scheme, with the values as computed."""
        return [{"scheme": b.scheme, "estimate": b.estimate, "lower": b.lower, "upper": b.upper,
                 "error_bound": b.error_bound, "tolerance": b.tolerance, "accuracy_met": b.accuracy_met,
                 "status": b.status, "sign": b.sign, "rgap": b.rgap, "iterations": b.iterations,
                 "seconds": b.seconds} for b in self]

    def to_csv(self, path):
        """Write one row per scheme, with 15 significant digits. The bounds are rounded outwards, and the error bound
        holds for the estimate as written."""
        with open(path, "w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(COLUMNS)
            for b in self:
                estimate = _format.near(b.estimate, 15)
                writer.writerow([b.scheme, estimate, _format.down(b.lower, 15), _format.up(b.upper, 15),
                                 _format.error_bound(estimate, b.lower, b.upper, 15), _format.down(b.tolerance, 15),
                                 b.accuracy_met, b.status, b.sign, _format.near(b.rgap, 15), b.iterations,
                                 round(b.seconds, 3)])

    def __str__(self):
        lines = [f"Base: {self.base} (stopped: {self.base_status})",
                 f"Tolerance: {_format.near(self.eps_abs, 3)} x {_format.down(self.tc0, 10)} + "
                 f"{_format.near(self.eps_rel, 3)} x |benefit|",
                 "",
                 f"{'scheme':<16}{'estimate':>14}{'lower':>14}{'upper':>14}{'error bound':>13}{'tolerance':>12}"
                 f"  {'sign':<12}status"]
        for b in self:
            estimate = _format.near(b.estimate, 7)
            lines.append(f"{b.scheme:<16.16}{estimate:>14}{_format.down(b.lower, 7):>14}{_format.up(b.upper, 7):>14}"
                         f"{_format.error_bound(estimate, b.lower, b.upper, 3):>13}"
                         f"{_format.down(b.tolerance, 3):>12}  {b.sign:<12}{b.status}")
        best = self.largest()
        lines.append(f"\nLargest benefit: {best if best is not None else 'not yet certified'}")
        lines.append("Lower and upper are rounded outwards, and each error bound holds for the estimate as printed.")
        return "\n".join(lines)


def appraise(base, schemes, eps_abs=1e-5, eps_rel=0.1, tc0=None, max_iter=1200, verbose=False):
    """Certified benefits of ``schemes``, a dict that maps names to networks with the links, zones and demand of
    ``base`` but other link costs.

    A benefit estimate meets its tolerance when it is certified to lie within ``eps_abs * tc0 + eps_rel * |benefit|``
    of the benefit, and ``tc0`` defaults to the lower end of the certified base interval, or 0 if that is negative
    because the base stopped far from equilibrium. The base is solved once, certified at relative gaps from 1e-8 to 1e-13 and kept at the first gap whose half-width
    is at most ``eps_abs * tc0 / (m + 1)`` for m schemes. Each scheme starts from the base flows and is certified at
    relative gaps from 1e-6 to 1e-12 until its estimate meets the tolerance. Every interval returned contains the
    benefit, whether or not the tolerance is met. ``max_iter`` caps the iterations of each assignment, and
    ``verbose`` prints each certificate.
    """
    if not isinstance(base, Network):
        raise TypeError("base must be a certiflow Network")
    if not hasattr(schemes, "items"):
        raise TypeError("schemes must map scheme names to networks")
    named = {}
    for name, network in schemes.items():
        name = str(name)
        if name in named:
            raise ValueError(f"two schemes are named {name!r}")
        if not isinstance(network, Network):
            raise TypeError(f"scheme {name!r} is not a certiflow Network")
        if not network._fits(base):
            raise ValueError(f"scheme {name!r} has other links, zones or demand than the base. A scheme may change the "
                             "capacity, free-flow time, b or power of links, but not the links or the demand")
        named[name] = network
    if not named:
        raise ValueError("there are no schemes to appraise")
    eps_abs, eps_rel = _number(eps_abs, "eps_abs"), _number(eps_rel, "eps_rel")
    if eps_abs < 0 or eps_rel < 0:
        raise ValueError("eps_abs and eps_rel must not be negative")
    if eps_abs == 0 and eps_rel == 0:
        raise ValueError("eps_abs and eps_rel are both zero, so no estimate could meet the tolerance")
    if tc0 is not None:
        tc0 = _number(tc0, "tc0")
        if tc0 <= 0:
            raise ValueError(f"tc0 must be positive, not {tc0}")
    max_iter = _whole(max_iter, "max_iter")
    if max_iter < 0:
        raise ValueError(f"max_iter must not be negative, not {max_iter}")

    start = time.perf_counter()
    flow = assign(base, rgap=1e-7, max_iter=max_iter)
    base_status = "checkpoints exhausted"
    for gap in BASE_GAPS:
        flow = assign(base, rgap=gap, max_iter=max_iter, start=flow)
        base_cert = certify(flow)
        scale = max(base_cert.lower, 0.0) if tc0 is None else tc0
        if verbose:
            print(f"base: {base_cert}")
        if flow.status != "converged":
            base_status = flow.status
            break
        if base_cert.half_width <= eps_abs * scale / (len(named) + 1):
            base_status = "accuracy target met"
            break
    if verbose:
        print(f"base kept after {time.perf_counter() - start:.1f} s")
    benefits = {name: _scheme(name, network, flow, base_cert, eps_abs, scale, eps_rel, max_iter, verbose)
                for name, network in named.items()}
    return Appraisal(base_cert, base_status, benefits, eps_abs, eps_rel, scale)


def read_schemes(path, base):
    """Schemes from a CSV file with the columns scheme, init_node, term_node and capacity_multiplier.

    Each row multiplies the capacity of the link from init_node to term_node, and rows with the same scheme name form
    one scheme. Returns a dict that maps each scheme name, in order of first appearance, to its network.
    """
    changes = {}
    with open(Path(path), newline="", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        columns = [c.strip() for c in reader.fieldnames or []]
        if sorted(columns) != sorted(SCHEME_COLUMNS):
            raise ValueError(f"{path} needs exactly the columns {', '.join(SCHEME_COLUMNS)}, but has "
                             f"{', '.join(columns) or 'none'}")
        reader.fieldnames = columns
        for row in reader:
            where = f"{path}, line {reader.line_num}"
            if None in row or None in row.values():
                raise ValueError(f"{where}: expected {len(SCHEME_COLUMNS)} values")
            name = row["scheme"].strip()
            if not name:
                raise ValueError(f"{where}: the scheme has no name")
            link = (_whole(row["init_node"].strip(), f"{where}: init_node"),
                    _whole(row["term_node"].strip(), f"{where}: term_node"))
            factor = _number(row["capacity_multiplier"].strip(), f"{where}: capacity_multiplier")
            if factor <= 0:
                raise ValueError(f"{where}: the capacity multiplier must be positive, not {factor}")
            links = changes.setdefault(name, {})
            if link in links:
                raise ValueError(f"{where}: scheme {name!r} changes the link from {link[0]} to {link[1]} twice")
            links[link] = factor
    if not changes:
        raise ValueError(f"{path} lists no schemes")
    return {name: base.scale_capacity(links) for name, links in changes.items()}


def _tolerance(eps_abs, tc0, eps_rel, lower, upper):
    """A lower bound on ``eps_abs * tc0 + eps_rel * |B|`` for every benefit ``B`` in ``[lower, upper]``."""
    smallest = lower if lower > 0 else -upper if upper < 0 else 0.0
    return max(float(_down(_down(eps_abs * tc0) + _down(eps_rel * smallest))), 0.0)


def _scheme(name, network, flow, base_cert, eps_abs, tc0, eps_rel, max_iter, verbose):
    start = time.perf_counter()
    low, high = -math.inf, math.inf
    for gap in SCHEME_GAPS:
        flow = assign(network, rgap=gap, max_iter=max_iter, start=flow)
        cert = certify(flow)
        low, high = max(low, cert.lower), min(high, cert.upper)
        if low > high:
            raise ArithmeticError(f"the certified intervals of scheme {name!r} do not overlap, which signals a "
                                  "numerical fault: please report it")
        lower, upper = float(_down(base_cert.lower - high)), float(_up(base_cert.upper - low))
        estimate = base_cert.estimate - cert.estimate
        error = float(max(_up(estimate - lower), _up(upper - estimate)))
        tolerance = _tolerance(eps_abs, tc0, eps_rel, lower, upper)
        met = error <= tolerance
        if verbose:
            print(f"{name}: benefit in [{_format.down(lower, 10)}, {_format.up(upper, 10)}], error bound "
                  f"{_format.up(error, 3)}, tolerance {_format.down(tolerance, 3)}, relative gap "
                  f"{_format.near(flow.rgap, 2)}")
        if met or flow.status != "converged" or gap == SCHEME_GAPS[-1]:
            status = "accuracy met" if met else flow.status if flow.status != "converged" else "checkpoints exhausted"
            return Benefit(name, estimate, lower, upper, error, tolerance, status, flow.rgap, flow.iterations,
                           time.perf_counter() - start, (low, high))
