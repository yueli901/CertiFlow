# Input formats

## TNTP network file

The format of the [Transportation Networks for Research](https://github.com/bstabler/TransportationNetworks)
repository, whose data sets are for academic research only. Metadata lines come first:

```text
<NUMBER OF ZONES> 2
<NUMBER OF NODES> 3
<FIRST THRU NODE> 1
<NUMBER OF LINKS> 3
<END OF METADATA>

~ init term capacity length free_flow_time b power speed toll type ;
1 2 100 1 15 0.0333333333333 1 0 0 1 ;
1 3 100 1 5 0.1 1 0 0 1 ;
3 2 100 1 5 0.1 1 0 0 1 ;
```

- Each line after the metadata is one directed link. CertiFlow reads the first seven columns: init node, term node,
  capacity, length, free-flow time, b and power. It does not use the length, speed, toll or type.
- `<NUMBER OF ZONES>` is required. When `<NUMBER OF LINKS>` is given, the file must list that many links.
- Zones numbered below `<FIRST THRU NODE>` start and end routes but are never passed through. A value of 1 lets
  routes pass through every node.
- The link cost is travel time, `free_flow_time * (1 + b * (flow / capacity) ** power)`. A file whose metadata gives
  a nonzero `<TOLL FACTOR>` or `<DISTANCE FACTOR>` is refused, because it adds tolls or distances to the cost.
  TNTP gives the cost weights of most networks in their README files, and CertiFlow does not read those.
- Lines that start with `~` are comments.

## TNTP trips file

```text
<NUMBER OF ZONES> 2
<TOTAL OD FLOW> 1000
<END OF METADATA>

Origin 1
    1 :  0.0;    2 : 1000.0;
Origin 2
    1 :  0.0;    2 :  0.0;
```

- After each `Origin` line come `destination : trips` entries, separated by semicolons, on one or more lines.
- Trips within a zone and zero entries are left out. A destination listed twice for one origin is refused.
- `<NUMBER OF ZONES>` must agree with the network file.

## Scheme file

A CSV file with exactly these columns, in any order:

```text
scheme,init_node,term_node,capacity_multiplier
wider,1,3,2
wider,3,2,2
narrower,1,2,0.5
```

- Each row multiplies the capacity of the link from `init_node` to `term_node` by `capacity_multiplier`, which must
  be positive.
- Rows with the same `scheme` name form one scheme, and a scheme may change each link once.
- A node pair must match exactly one link. To change one of several parallel links, or to change parameters other
  than capacity, build the scheme in Python (see [the user guide](user_guide.md#appraise-schemes-on-your-network)).
- Files saved by Excel, with a byte-order mark and Windows line endings, are read as well.

## Networks from arrays

`cf.Network(init_node, term_node, capacity, free_flow_time, b, power, demand, zones, first_thru_node=1)` takes one
entry per link in each of the first six arguments.

- Node numbers are whole numbers from 1. The zones are the nodes 1 to `zones`.
- `capacity` must be positive, `free_flow_time` and `b` must not be negative, and `power` must be a whole number of
  at least 1. Whole powers are evaluated with verified rounding and other powers are refused.
- A link with zero free-flow time or zero b has constant cost, such as a zero-cost connector.
- `demand` maps `(origin, destination)` pairs of zones to trips. Pairs with no trips and trips within a zone are
  left out. A positive demand below about 1e-8 trips is refused, because route flows are repaired in units of
  2 ** -80 trips.
- Units are free: costs come out in trips times the unit of `free_flow_time`.

## Route flows

`cf.Flow(network, routes)` takes a dict that maps every OD pair with demand to a list of `(links, flow)` pairs.

- `links` lists a route's links in order from the origin, as 0-based positions in the network's link arrays. For a
  network read from TNTP files, position 0 is the first link line of the network file.
- A route must be connected, start at its origin, end at its destination, visit no node twice and pass through no
  zone below `first_thru_node`.
- Flows must be finite and not negative, and the flows of each pair must add up to its demand within a relative
  difference of 1e-6. A route may carry zero flow.
- Routes for pairs without demand are refused, so that a mismatch between the flows and the network is caught.
