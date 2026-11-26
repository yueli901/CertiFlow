# User guide

## Installation

```
pip install certiflow-ue
```

CertiFlow needs Python 3.10 or later. With Miniconda or Anaconda, create an environment for it and install with pip:

```
conda create -n certiflow python=3.12 pip
conda activate certiflow
python -m pip install certiflow-ue
```

To install a fixed version from GitHub, name its tag:

```
pip install git+https://github.com/yueli901/CertiFlow@v0.1.0
```

Check the installation with `certiflow demo`. The Python package is imported as `certiflow_ue`. Note that
`pip install certiflow`, without the suffix, installs an unrelated package.

## Appraise schemes on your network

You need a network file and a trips file in TNTP format, and a scheme file in CSV format.
[Input formats](input_formats.md) describes all three. A scheme file lists the links whose capacity each scheme
multiplies:

```text
scheme,init_node,term_node,capacity_multiplier
wider,1,3,2
wider,3,2,2
narrower,1,2,0.5
```

From the command line:

```
certiflow appraise net.tntp trips.tntp schemes.csv -o results.csv
```

In Python:

```python
import certiflow_ue as cf

base = cf.read_tntp("net.tntp", "trips.tntp")
schemes = cf.read_schemes("schemes.csv", base)
result = cf.appraise(base, schemes)
print(result)
result.to_csv("results.csv")
```

CertiFlow solves and certifies the base network once. It then solves each scheme from the base flows and stops as
soon as the scheme's benefit is certified to the tolerance. The table has one row per scheme, and
[Reading the results](#reading-the-results) explains each column. To use one scheme's result:

```python
benefit = result["wider"]
print(benefit.lower, benefit.upper, benefit.status)
```

The tolerance is `eps_abs * TC0 + eps_rel * |benefit|`, where TC0 is the certified lower bound on the base total
cost. The defaults are `eps_abs = 1e-5` and `eps_rel = 0.1`. Change them with
`cf.appraise(base, schemes, eps_abs=1e-6, eps_rel=0.05)`, or with `-a` and `-r` on the command line.

Schemes can also be built in Python. `scale_capacity` multiplies capacities, and a `Network` with the links and
demand of the base can change any link parameter:

```python
schemes = {
    "wider": base.scale_capacity({(1, 3): 2.0, (3, 2): 2.0}),
    "faster": cf.Network(base.init_node, base.term_node, base.capacity, base.free_flow_time * 0.9, base.b,
                         base.power, base.demand, base.zones, base.first_thru_node),
}
result = cf.appraise(base, schemes)
```

## Compare schemes

The difference between two benefits is certified without the base, which cancels, so it is often resolved before
either benefit meets its tolerance:

```python
low, high = result.compare("wider", "faster")
print(low, high)
print(result.largest())
```

A positive `low` certifies that the first scheme has the larger benefit. `largest()` returns the scheme certified to
have a larger benefit than every other, or None.

## Certify one network

To bound the equilibrium total cost of a single network, solve it and certify the result:

```python
flow = cf.assign(base, rgap=1e-10)
print(flow.status, flow.iterations)
print(cf.certify(flow))
```

The same from the command line is `certiflow certify net.tntp trips.tntp -g 1e-10`. The certificate holds at any gap,
and a smaller gap gives a narrower interval.

## Route flows from another solver

CertiFlow can certify an assignment computed elsewhere if you have its route flows. Link flows alone are not
enough, because CertiFlow repairs the route flows to add up exactly to the demand before it certifies them. Give each
OD pair with demand its routes, each as a list of 0-based link positions with the flow on the route. A link position
is the link's index in the network's link arrays, which is its row in the TNTP network file counted from 0. OD pairs
use the network's own node numbers. This is Example 1 of the paper with 0.1 trips moved to route 2:

```python
network = cf.Network(init_node=[1, 1], term_node=[2, 2], capacity=[1, 1], free_flow_time=[1, 2], b=[1, 0],
                     power=[1, 1], demand={(1, 2): 1}, zones=2)
flow = cf.Flow(network, {(1, 2): [([0], 0.9), ([1], 0.1)]})
print(cf.certify(flow))
```

The printed interval contains 2, the equilibrium total cost. The route flows of each pair must add up to its demand
within a relative difference of 1e-6.

## Build a network in Python

```python
network = cf.Network(init_node=[1, 1, 3], term_node=[2, 3, 2], capacity=[100, 100, 100],
                     free_flow_time=[15, 5, 5], b=[1 / 30, 0.1, 0.1], power=[1, 1, 1],
                     demand={(1, 2): 1000}, zones=2, first_thru_node=1)
print(network)
```

Each link costs `free_flow_time * (1 + b * (flow / capacity) ** power)`. Nodes are numbered from 1, and zones are
the nodes 1 to `zones`. [Networks from arrays](input_formats.md#networks-from-arrays) gives the rules.

## Reading the results

- Total travel cost: the sum over links of flow times cost, in trips times the cost unit of the input.
- Equilibrium total cost: the total travel cost at user equilibrium. It is unique even when the equilibrium flows
  are not.
- Benefit: the fall in equilibrium total cost from the base network to a scheme. A negative benefit means that the
  scheme raises the total cost.
- Estimate: the usual estimate of the benefit, the shortest-path travel time (SPTT) of the base minus that of the
  scheme, each at the flows where its assignment stopped.
- Lower and upper: the certified interval, which contains the benefit at any gap, also when the accuracy is not met.
  Printed tables and CSV files round them outwards, so they never show a narrower interval than was computed.
- Error bound: the largest distance between the estimate and any value in the interval, so the estimate is within
  this of the benefit. Printed tables and CSV files measure it from the estimate as printed and round it up, so the
  printed estimate is within the printed error bound of the benefit.
- Relative gap: (TSTT - SPTT) / SPTT at the flows where the assignment stopped, where TSTT is the total travel cost.
  A small gap alone does not bound the error, as the demo shows.
- Tolerance: `eps_abs * TC0 + eps_rel * |benefit|`, evaluated at the smallest benefit in the interval and rounded
  down. TC0 is 0 if the base stopped too far from equilibrium for its total cost to be certified positive.
- Status: why the scheme's assignment stopped. "accuracy met" means that the error bound is within the tolerance.
  "iteration limit" means that `max_iter` was reached. "stalled" means that the gap stopped improving, usually
  because rounding dominates. "checkpoints exhausted" means that relative gap 1e-12 was reached without meeting the
  tolerance.
- Sign: positive or negative when the interval excludes zero, which certifies that the scheme lowers or raises the
  total cost. Unresolved means that the interval contains zero, which is usual for a benefit smaller than the
  tolerance.
- Base: the certificate of the base network and why its assignment stopped. "accuracy target met" means that its
  half-width is within `eps_abs * TC0 / (m + 1)` for m schemes.

## When the accuracy is not met

Every interval CertiFlow returns contains the true value, whatever the status. A status other than "accuracy met"
only means that the estimate could not be shown to be within the tolerance. After "iteration limit", raise
`max_iter` (default 1200). After "stalled" or "checkpoints exhausted", double precision limits the gap that can be
reached, so loosen the tolerance or rank the schemes with `compare`, which often resolves first.

When a certificate cannot be computed, CertiFlow raises an error and returns no result. A `ValueError` names an
input it cannot accept and what to change. An `ArithmeticError` means that double precision is not enough, for
example when link costs overflow.

## What CertiFlow solves

CertiFlow solves the deterministic user equilibrium with fixed demand and separable BPR link costs with whole-number
powers. Zones numbered below the first through node start and end routes but are never passed through, as in TNTP
files. The link cost is travel time, without tolls or distances. The guarantees concern numerical accuracy: they
hold for the equilibrium of the network you give.

The solver is path-based gradient projection, written in Python. It has been tested on networks up to the size of
Anaheim (416 nodes, 914 links and 1,406 OD pairs), where solving and certifying one network takes about a second on
a laptop. The paper's
experiments used a compiled implementation of Algorithm B, so their run times do not apply here. For larger
networks, solve the assignment with a faster solver and certify its route flows with `cf.Flow` and `cf.certify`.
Certification of route flows has not been timed beyond Anaheim either.
