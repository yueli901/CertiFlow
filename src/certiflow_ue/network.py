"""Road networks with BPR link costs and fixed demand, and the reader for TNTP files."""
from __future__ import annotations

import math
import re
from pathlib import Path
from types import MappingProxyType

import numpy as np

# Route flows are repaired in whole units of 2**-80 trips (certificate.py), so each demand must be a whole number of
# such units. Every double of at least 2**-28 trips is.
SCALE = 2 ** 80


class _Sealed:
    """Refuses changes to its attributes once sealed, so that certificates stay consistent with their inputs."""

    def _seal(self):
        object.__setattr__(self, "_sealed", True)

    def __setattr__(self, name, value):
        self._check_unsealed()
        object.__setattr__(self, name, value)

    def __delattr__(self, name):
        self._check_unsealed()
        object.__delattr__(self, name)

    def _check_unsealed(self):
        if self.__dict__.get("_sealed"):
            raise AttributeError(f"a {type(self).__name__} cannot be changed once built: build a new one instead")


class Network(_Sealed):
    """A road network with BPR link costs and fixed demand.

    Link ``a`` costs ``free_flow_time[a] * (1 + b[a] * (x / capacity[a]) ** power[a])`` at flow ``x``, where
    ``capacity > 0``, ``free_flow_time >= 0``, ``b >= 0`` and ``power`` is a whole number of at least 1. Nodes are
    numbered from 1, as in TNTP files, and the zones are the nodes 1 to ``zones``. Zones numbered below
    ``first_thru_node`` can start or end a route but are never passed through. ``demand`` maps
    ``(origin, destination)`` zone pairs to trips. Trips within a zone use no links and are left out, as are pairs
    without trips. The network copies its inputs and cannot be changed afterwards. Build a new one instead, for
    example with :meth:`scale_capacity`.
    """

    def __init__(self, init_node, term_node, capacity, free_flow_time, b, power, demand, zones, first_thru_node=1):
        self.init_node = _integers(init_node, "init_node")
        self.term_node = _integers(term_node, "term_node")
        self.capacity = _floats(capacity, "capacity")
        self.free_flow_time = _floats(free_flow_time, "free_flow_time")
        self.b = _floats(b, "b")
        self.power = _floats(power, "power")
        self.zones = _whole(zones, "zones")
        self.first_thru_node = _whole(first_thru_node, "first_thru_node")

        n = len(self.init_node)
        if n == 0:
            raise ValueError("the network has no links")
        if any(len(a) != n for a in (self.term_node, self.capacity, self.free_flow_time, self.b, self.power)):
            raise ValueError("init_node, term_node, capacity, free_flow_time, b and power need one entry per link")
        if not (self.capacity > 0).all():
            raise ValueError("every capacity must be positive")
        if (self.free_flow_time < 0).any() or (self.b < 0).any():
            raise ValueError("free_flow_time and b must not be negative")
        if not ((self.power >= 1) & (self.power == np.floor(self.power))).all():
            raise ValueError("every power must be a whole number of at least 1, such as the usual BPR power 4, "
                             "because only whole powers are evaluated with verified rounding")
        if self.zones < 1 or self.first_thru_node < 1:
            raise ValueError("zones and first_thru_node must be at least 1")
        if min(self.init_node.min(), self.term_node.min()) < 1:
            raise ValueError("node numbers start at 1")
        self.demand = MappingProxyType(_demand(demand, self.zones))
        self._index()
        self._seal()

    def __reduce__(self):
        return Network, (self.init_node, self.term_node, self.capacity, self.free_flow_time, self.b, self.power,
                         dict(self.demand), self.zones, self.first_thru_node)

    @property
    def n_links(self):
        return len(self.init_node)

    def cost(self, x):
        """Link costs at link flows ``x``, in floating point."""
        return self.free_flow_time * (1.0 + self.b * (np.maximum(x, 0.0) / self.capacity) ** self.power)

    def scale_capacity(self, multipliers):
        """A copy of the network in which some links have their capacity multiplied.

        ``multipliers`` maps ``(init_node, term_node)`` pairs to factors, for example ``{(10, 16): 1.5}``.
        """
        capacity = self.capacity.copy()
        for (i, j), factor in dict(multipliers).items():
            factor = _number(factor, f"the capacity multiplier of the link from {i} to {j}")
            if factor <= 0:
                raise ValueError(f"the capacity multiplier of the link from {i} to {j} must be positive, not {factor}")
            hit = np.flatnonzero((self.init_node == i) & (self.term_node == j))
            if len(hit) == 0:
                raise ValueError(f"there is no link from node {i} to node {j}")
            if len(hit) > 1:
                raise ValueError(f"{len(hit)} parallel links run from node {i} to node {j}, so the link to change is "
                                 "ambiguous: build the scheme network with Network instead")
            capacity[hit] *= factor
        return Network(self.init_node, self.term_node, capacity, self.free_flow_time, self.b, self.power,
                       self.demand, self.zones, self.first_thru_node)

    def __repr__(self):
        zero = int(np.count_nonzero(self.free_flow_time == 0))
        return (f"Network with {self._n} nodes, {self.n_links} links ({zero} with zero cost), "
                f"{self.zones} zones and {len(self._dem)} OD pairs")

    def _fits(self, other):
        """Whether routes on ``other`` are routes on this network: the same links, zones and demand."""
        return (np.array_equal(self.init_node, other.init_node) and np.array_equal(self.term_node, other.term_node)
                and self.zones == other.zones and self.first_thru_node == other.first_thru_node
                and self._pairs == other._pairs and np.array_equal(self._dem, other._dem))

    def _index(self):
        """0-based indices, the shortest-path graph and the OD pairs grouped by origin."""
        nodes = np.unique(np.concatenate((np.arange(1, self.zones + 1), self.init_node, self.term_node)))
        self._n = len(nodes)
        self._tail = np.searchsorted(nodes, self.init_node)
        head = np.searchsorted(nodes, self.term_node)

        # A zone that cannot be passed through receives its incoming links on a copy of itself with no
        # outgoing links, so shortest paths and routes can end there but never continue.
        blocked = min(max(self.first_thru_node - 1, 0), self.zones)
        self._head_sp = np.where(head < blocked, self._n + head, head)
        self._n_sp = self._n + blocked

        pairs = tuple(sorted(self.demand))
        orig = np.array([o for o, _ in pairs], dtype=np.int64) - 1
        dest = np.array([d for _, d in pairs], dtype=np.int64) - 1
        self._dem = np.array([self.demand[p] for p in pairs], dtype=np.float64)
        self._pairs = pairs
        self._origins, self._orow = np.unique(orig, return_inverse=True)
        self._sink = np.where(dest < blocked, self._n + dest, dest)
        for a in (self._tail, self._head_sp, self._dem, self._origins, self._orow, self._sink):
            a.setflags(write=False)

    def _cost_at(self, x, idx):
        r = np.maximum(x[idx], 0.0) / self.capacity[idx]
        return self.free_flow_time[idx] * (1.0 + self.b[idx] * r ** self.power[idx])

    def _slope_at(self, x, idx):
        p = self.power[idx]
        r = np.maximum(x[idx], 0.0) / self.capacity[idx]
        return self.free_flow_time[idx] * self.b[idx] * p / self.capacity[idx] * r ** (p - 1.0)


def read_tntp(net_file, trips_file):
    """Read a network and its demand from TNTP files, the format of the Transportation Networks for Research
    repository.

    The link cost is travel time, ``free_flow_time * (1 + b * (flow / capacity) ** power)``. The length, speed, toll
    and type columns are not used, and a file whose metadata adds tolls or distances to the cost is refused.
    """
    lines = Path(net_file).read_text().splitlines()
    meta, start = _metadata(lines, net_file)
    for key in ("TOLL FACTOR", "DISTANCE FACTOR"):
        if key in meta and _number(meta[key], f"{net_file}: <{key}>") != 0:
            raise ValueError(f"{net_file} adds tolls or distances to the link cost (<{key}> {meta[key]}), but "
                             "CertiFlow uses travel time alone: remove that line to assign on travel time")
    if "NUMBER OF ZONES" not in meta:
        raise ValueError(f"{net_file} has no <NUMBER OF ZONES> line")
    zones = _whole(meta["NUMBER OF ZONES"], f"{net_file}: <NUMBER OF ZONES>")

    rows = []
    for number, line in enumerate(lines[start:], start + 1):
        line = line.strip()
        if not line or line.startswith("~"):
            continue
        fields = line.rstrip(";").split()
        if len(fields) < 7:
            raise ValueError(f"{net_file}, line {number}: a link needs at least 7 columns, init node to power")
        try:
            rows.append([float(v) for v in fields[:7]])
        except ValueError:
            raise ValueError(f"{net_file}, line {number}: cannot read {line!r} as a link") from None
    if "NUMBER OF LINKS" in meta and _whole(meta["NUMBER OF LINKS"], f"{net_file}: <NUMBER OF LINKS>") != len(rows):
        raise ValueError(f"{net_file} declares {meta['NUMBER OF LINKS']} links but lists {len(rows)}")
    cols = np.array(rows, dtype=np.float64).reshape(-1, 7).T

    return Network(init_node=cols[0], term_node=cols[1], capacity=cols[2], free_flow_time=cols[4], b=cols[5],
                   power=cols[6], demand=_read_trips(trips_file, zones), zones=zones,
                   first_thru_node=_whole(meta.get("FIRST THRU NODE", 1), f"{net_file}: <FIRST THRU NODE>"))


def _read_trips(trips_file, zones):
    lines = Path(trips_file).read_text().splitlines()
    meta, start = _metadata(lines, trips_file)
    if "NUMBER OF ZONES" in meta and _whole(meta["NUMBER OF ZONES"], f"{trips_file}: <NUMBER OF ZONES>") != zones:
        raise ValueError(f"the network file and {trips_file} declare different numbers of zones")
    demand, origin = {}, None
    for number, line in enumerate(lines[start:], start + 1):
        line = line.strip()
        if not line or line.startswith("~"):
            continue
        heading = re.fullmatch(r"Origin\s+(\S+)", line)
        if heading:
            origin = _whole(heading.group(1), f"{trips_file}, line {number}: the origin")
            continue
        if origin is None:
            raise ValueError(f"{trips_file}, line {number}: trips are listed before the first Origin line")
        for item in line.split(";"):
            item = item.strip()
            if not item:
                continue
            entry = re.fullmatch(r"(\S+)\s*:\s*(\S+)", item)
            if not entry:
                raise ValueError(f"{trips_file}, line {number}: cannot read {item!r} as 'destination : trips'")
            dest = _whole(entry.group(1), f"{trips_file}, line {number}: the destination")
            if (origin, dest) in demand:
                raise ValueError(f"{trips_file} lists the trips from {origin} to {dest} twice")
            demand[(origin, dest)] = _number(entry.group(2), f"{trips_file}, line {number}: the trips to {dest}")
    return demand


def _metadata(lines, path):
    """The metadata of a TNTP file and the index of the line after <END OF METADATA>."""
    meta = {}
    for i, line in enumerate(lines):
        if "<END OF METADATA>" in line:
            return meta, i + 1
        tag = re.match(r"\s*<([^>]+)>\s*(\S*)", line)
        if tag:
            meta[tag.group(1).strip().upper()] = tag.group(2)
    raise ValueError(f"{path} has no <END OF METADATA> line")


def _demand(demand, zones):
    if not hasattr(demand, "items"):
        raise TypeError("demand must map (origin, destination) pairs to trips, for example {(1, 2): 100.0}")
    out, seen = {}, set()
    for key, value in demand.items():
        try:
            o, d = key
        except (TypeError, ValueError):
            raise ValueError(f"demand key {key!r} is not an (origin, destination) pair") from None
        o, d = _whole(o, "an origin"), _whole(d, "a destination")
        v = _number(value, f"the demand from {o} to {d}")
        if (o, d) in seen:
            raise ValueError(f"the demand from {o} to {d} is given twice")
        seen.add((o, d))
        if not (1 <= o <= zones and 1 <= d <= zones):
            raise ValueError(f"demand from {o} to {d}: origins and destinations must be zones 1 to {zones}")
        if v < 0:
            raise ValueError(f"the demand from {o} to {d} is negative ({v})")
        if o == d or v == 0:
            continue
        units = v * SCALE
        if not math.isfinite(units):
            raise ValueError(f"the demand from {o} to {d} ({v}) is too large")
        if units != math.floor(units):
            raise ValueError(f"the demand from {o} to {d} ({v}) is below the resolution at which route flows are "
                             "repaired exactly: leave it out or give at least 1e-8 trips")
        out[(o, d)] = v
    if not out:
        raise ValueError("there are no trips between different zones")
    return out


def _whole(value, name):
    """``value`` as an int, refusing values that are not whole numbers."""
    if isinstance(value, (bool, np.bool_)):
        raise ValueError(f"{name} must be a whole number, not {value!r}")
    if isinstance(value, (int, np.integer)):
        return int(value)
    try:
        number = float(value)
    except (TypeError, ValueError):
        raise ValueError(f"{name} must be a whole number, not {value!r}") from None
    if not (math.isfinite(number) and number == math.floor(number)):
        raise ValueError(f"{name} must be a whole number, not {value!r}")
    return int(number)


def _number(value, name):
    """``value`` as a finite float."""
    if isinstance(value, (bool, np.bool_)):
        raise ValueError(f"{name} must be a number, not {value!r}")
    try:
        number = float(value)
    except (TypeError, ValueError):
        raise ValueError(f"{name} must be a number, not {value!r}") from None
    if not math.isfinite(number):
        raise ValueError(f"{name} must be finite, not {value!r}")
    return number


def _integers(values, name):
    """A read-only copy of ``values`` as 64-bit integers, refusing values that are not whole numbers."""
    a = np.asarray(values)
    if a.ndim != 1 or a.dtype == bool:
        raise ValueError(f"{name} must be a list of whole numbers")
    if not np.issubdtype(a.dtype, np.integer):
        try:
            a = a.astype(np.float64)
        except (TypeError, ValueError):
            raise ValueError(f"{name} must be a list of whole numbers") from None
        if not (np.isfinite(a).all() and (a == np.floor(a)).all() and (np.abs(a) < 2.0 ** 62).all()):
            raise ValueError(f"{name} must be a list of whole numbers")
    return _frozen(a, np.int64)


def _floats(values, name):
    """A read-only copy of ``values`` as finite doubles."""
    try:
        a = np.array(values, dtype=np.float64)
    except (TypeError, ValueError):
        raise ValueError(f"{name} must be a list of numbers") from None
    if a.ndim != 1:
        raise ValueError(f"{name} must be a list of numbers")
    if not np.isfinite(a).all():
        raise ValueError(f"{name} holds a value that is not finite")
    a.setflags(write=False)
    return a


def _frozen(values, dtype):
    a = np.array(values, dtype=dtype)
    a.setflags(write=False)
    return a
