# API reference

Import the package as `import certiflow_ue as cf`. Every function checks its inputs and raises `ValueError` with a
message that names the problem, or `TypeError` for an object of the wrong kind. `ArithmeticError` means that a
certificate cannot be computed in double precision. Files that cannot be opened raise `OSError`.

## Networks

`cf.Network(init_node, term_node, capacity, free_flow_time, b, power, demand, zones, first_thru_node=1)`

A road network with BPR link costs and fixed demand. See [networks from arrays](input_formats.md#networks-from-arrays)
for the rules. The arguments are kept as read-only attributes of the same names, and `demand` as a read-only dict.
A network cannot be changed once built, so build a new one instead, for example with `scale_capacity`.

- `network.n_links`: the number of links.
- `network.cost(x)`: the link costs at link flows `x`.
- `network.scale_capacity({(init_node, term_node): factor, ...})`: a copy with those capacities multiplied.

`cf.read_tntp(net_file, trips_file)` reads a network and its demand from TNTP files
([format](input_formats.md#tntp-network-file)).

## Assignment

`cf.assign(network, rgap=1e-10, max_iter=1200, start=None)` solves the user equilibrium until the relative gap is at
most `rgap`, for at most `max_iter` iterations, or until the gap has not improved for 50 iterations. `start`
continues from an earlier Flow on the same network or on one with the same links, zones and demand. Returns a Flow.

`cf.Flow(network, routes)` holds route flows ([format](input_formats.md#route-flows)), for example from another
solver. A Flow cannot be changed once built.

- `flow.network`: the network.
- `flow.routes`: the route flows, in the form taken by the constructor.
- `flow.link_flows`: the link flows.
- `flow.rgap`: the relative gap (TSTT - SPTT) / SPTT.
- `flow.iterations` and `flow.status`: set by `assign`. The status is "converged", "iteration limit" or "stalled".

## Certificates

`cf.certify(flow)` returns a Certificate for the equilibrium total cost of `flow.network`, valid at any flow.

`cf.Certificate` fields:

- `lower`, `upper`: the certified interval for the equilibrium total cost.
- `estimate`: the shortest-path travel time at the flow.
- `rgap`: the relative gap at the flow.
- `error_bound`: an upper bound on the distance between `estimate` and the equilibrium total cost.
- `half_width`: an upper bound on half the width of the interval.

`print(certificate)` shows the interval rounded outwards, and an error bound that holds for the estimate as printed.

## Appraisal

`cf.appraise(base, schemes, eps_abs=1e-5, eps_rel=0.1, tc0=None, max_iter=1200, verbose=False)` certifies the benefit
of each scheme. `schemes` maps names to networks with the links, zones and demand of `base`. `tc0` scales `eps_abs`
and defaults to the certified lower bound on the base total cost, or to 0 if the base assignment stopped so far from
equilibrium that this bound is negative. `verbose` prints every certificate. Returns an Appraisal.

`cf.read_schemes(path, base)` reads a [scheme file](input_formats.md#scheme-file) and returns a dict of scheme
networks for `appraise`.

`cf.Appraisal`:

- `result[name]`: the Benefit of a scheme. `for benefit in result` runs through them in order, and `len(result)`
  counts them.
- `result.compare(first, second)`: a certified interval `(low, high)` for the benefit of `first` minus that of
  `second`.
- `result.largest()`: the scheme certified to have the largest benefit, or None.
- `result.to_csv(path)`: writes one row per scheme with 15 significant digits. The bounds are rounded outwards, and
  the error bound holds for the estimate as written.
- `result.rows()`: the same rows as a list of dicts, with the values as computed.
- `result.base`, `result.base_status`: the base Certificate and why its assignment stopped.
- `result.eps_abs`, `result.eps_rel`, `result.tc0`: the tolerance settings used.
- `print(result)`: the table.

`cf.Benefit` fields:

- `scheme`: the name.
- `estimate`, `lower`, `upper`, `error_bound`, `tolerance`, `status`, `sign`: as in
  [Reading the results](user_guide.md#reading-the-results).
- `accuracy_met`: whether the status is "accuracy met".
- `rgap`, `iterations`, `seconds`: the scheme's assignment at its stopping checkpoint.
- `cost`: the certified interval `(low, high)` for the scheme's equilibrium total cost.

## Demo

`cf.demo()` prints Example 1 of the paper.

## Command line

```
certiflow demo
certiflow certify NET_FILE TRIPS_FILE [-g RGAP]
certiflow appraise NET_FILE TRIPS_FILE SCHEMES_FILE [-o CSV] [-a EPS_ABS] [-r EPS_REL] [-v]
```

`certiflow COMMAND -h` describes each command, and `certiflow -V` prints the version. Errors are printed as one line,
and the command exits with status 1.
