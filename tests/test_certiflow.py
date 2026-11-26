import csv
import pickle
import random
import re
from decimal import Context, Decimal, localcontext
from fractions import Fraction

import numpy as np
import pytest

import certiflow_ue as cf
from certiflow_ue import _format, appraisal
from certiflow_ue.certificate import Certificate, _repaired_units
from certiflow_ue.cli import main
from certiflow_ue.network import SCALE


def two_routes(m1=1.0, m2=1.0, demand=1000.0):
    """One OD pair on two affine routes, 10 + 0.01 x / m1 and 15 + 0.005 x / m2."""
    return cf.Network([1, 1], [2, 2], [100 * m1, 100 * m2], [10, 15], [0.1, 1 / 30], [1, 1], {(1, 2): demand},
                      zones=2)


def affine_equilibrium_cost(network):
    """The exact equilibrium total cost of a two_routes network, in rational arithmetic on its stored parameters."""
    (a1, a2), (b1, b2), (c1, c2) = ([Fraction(v) for v in arr]
                                    for arr in (network.free_flow_time, network.b, network.capacity))
    d = Fraction(network._dem[0])
    s1, s2 = a1 * b1 / c1, a2 * b2 / c2
    x1 = (a2 - a1 + s2 * d) / (s1 + s2)
    assert 0 <= x1 <= d
    return d * (a1 + s1 * x1)


def parallel_bpr(power, links=3, demand=40.0):
    """Identical parallel BPR links from zone 1 to zone 2, which share the demand equally at equilibrium."""
    network = cf.Network([1] * links, [2] * links, [10] * links, [3] * links, [0.15] * links, [power] * links,
                         {(1, 2): demand}, zones=2)
    x = Fraction(demand) / links
    return network, Fraction(demand) * 3 * (1 + Fraction(0.15) * (x / 10) ** power)


def two_bpr_routes(m1=1.0):
    return cf.Network([1, 1], [2, 2], [10 * m1, 10], [10, 15], [0.15, 0.15], [4, 4], {(1, 2): 30}, zones=2)


def corridor():
    """Zones 1 to 3 cannot be passed through. Connectors 1-4 and 5-3 cost nothing, and the short cut 4-2-5
    through zone 2 must never carry the trips from 1 to 3."""
    return cf.Network(init_node=[1, 4, 5, 4, 2], term_node=[4, 5, 3, 2, 5], capacity=[1, 10, 1, 10, 10],
                      free_flow_time=[0, 5, 0, 1, 1], b=[0, 0.15, 0, 0.15, 0.15], power=[4] * 5,
                      demand={(1, 3): 20, (1, 2): 30}, zones=3, first_thru_node=4)


def test_example_1_bound_is_exact():
    network = cf.Network([1, 1], [2, 2], [1, 1], [1, 2], [1, 0], [1, 1], {(1, 2): 1}, zones=2)
    for z in (0.5, 0.1, 0.01):
        cert = cf.certify(cf.Flow(network, {(1, 2): [([0], 1 - z), ([1], z)]}))
        assert cert.lower <= 2 <= cert.upper
        assert cert.upper - 2 < 1e-12
        assert abs(cert.error_bound - z) < 1e-12


def test_demo_prints_example_1(capsys):
    cf.demo()
    out = capsys.readouterr().out
    assert "Example 1" in out
    rows = [line.split() for line in out.splitlines() if line.split()[:1] in (["0.5"], ["0.1"], ["0.01"], ["0.001"])]
    assert [row[0] for row in rows] == ["0.5", "0.1", "0.01", "0.001"]
    for z, _, error, bound in rows:
        assert Decimal(error) == Decimal(z) <= Decimal(bound) <= Decimal(z) * Decimal("1.00001")


@pytest.mark.parametrize("power", [1, 4, 8])
def test_certificates_contain_known_equilibria(power):
    network, total = parallel_bpr(power)
    for gap in (1e-2, 1e-6, 1e-12):
        cert = cf.certify(cf.assign(network, rgap=gap))
        assert Fraction(cert.lower) <= total <= Fraction(cert.upper)


def test_certificate_holds_far_from_and_near_equilibrium():
    network = two_routes()
    total = affine_equilibrium_cost(network)
    for gap in (1.0, 1e-4, 1e-12):
        cert = cf.certify(cf.assign(network, rgap=gap))
        assert Fraction(cert.lower) <= total <= Fraction(cert.upper)
    assert cert.half_width < 1e-6 * total
    far = cf.certify(cf.Flow(network, {(1, 2): [([0], 1000.0), ([1], 0.0)]}))
    assert Fraction(far.lower) <= total <= Fraction(far.upper)


def test_nonunique_equilibrium_flows_and_tied_routes():
    """Route 1 costs 1 + x and routes 2 and 3 are parallel links of constant cost 2. With demand 3, every split of
    the last 2 trips between routes 2 and 3 is an equilibrium, and the equilibrium total cost is 6."""
    network = cf.Network([1, 1, 1], [2, 2, 2], [1, 1, 1], [1, 2, 2], [1, 0, 0], [1, 1, 1], {(1, 2): 3}, zones=2)
    for second, third in ((2, 0), (1, 1), (0, 2), (1.25, 1.25)):
        cert = cf.certify(cf.Flow(network, {(1, 2): [([0], 3 - second - third), ([1], second), ([2], third)]}))
        assert cert.lower <= 6 <= cert.upper
    assert cert.lower < 6 - 1e-3
    tight = cf.certify(cf.assign(network, rgap=1e-12))
    assert tight.lower <= 6 <= tight.upper and tight.half_width < 1e-6


def test_repair_makes_route_flows_add_up_exactly():
    network = two_routes()
    for flows in ((666.6, 333.4000001), (666.6, 333.3999999)):
        flow = cf.Flow(network, {(1, 2): [([0], flows[0]), ([1], flows[1])]})
        units, links = _repaired_units(network, flow)
        assert sum(units) == int(1000.0 * SCALE) and min(units) >= 0 and links == units
        cert = cf.certify(flow)
        assert Fraction(cert.lower) <= affine_equilibrium_cost(network) <= Fraction(cert.upper)


def test_inputs_are_copied_and_read_only():
    route, capacity = np.array([0]), np.array([100.0, 100.0])
    network = cf.Network([1, 1], [2, 2], capacity, [10, 15], [0.1, 1 / 30], [1, 1], {(1, 2): 1000.0}, zones=2)
    flow = cf.Flow(network, {(1, 2): [(route, 600.0), (np.array([1]), 400.0)]})
    before = cf.certify(flow)
    route[0], capacity[0] = 1, 1.0
    assert cf.certify(flow) == before and network.capacity[0] == 100.0
    with pytest.raises(ValueError):
        network.capacity[0] = 1.0
    with pytest.raises(TypeError):
        network.demand[(1, 2)] = 1.0
    changes = (lambda: setattr(network, "init_node", np.array([2, 1])), lambda: delattr(network, "b"),
               lambda: setattr(flow, "network", two_routes()), lambda: setattr(cf.assign(network), "rgap", 0.0))
    for change in changes:
        with pytest.raises(AttributeError):
            change()
    flow.routes[(1, 2)].clear()
    assert cf.certify(flow) == before == cf.certify(pickle.loads(pickle.dumps(flow)))


def test_routes_on_a_network_with_many_nodes():
    """Node positions times the node count pass 2**31 on this route, which once overflowed in route tracing."""
    nodes = 50_000
    tail, head = [1, *range(3, nodes + 1)], [*range(3, nodes + 1), 2]
    n = len(tail)
    network = cf.Network(tail, head, [1] * n, [1] * n, [0] * n, [1] * n, {(1, 2): 1}, zones=2)
    assert cf.assign(network).routes == {(1, 2): [(list(range(n)), 1.0)]}


def test_zero_cost_connectors_and_zones_that_cannot_be_crossed():
    flow = cf.assign(corridor(), rgap=1e-12)
    assert [route for route, _ in flow.routes[(1, 3)]] == [[0, 1, 2]]
    with pytest.raises(ValueError):
        cf.Flow(corridor(), {(1, 3): [([0, 3, 4, 2], 20.0)], (1, 2): [([0, 3], 30.0)]})
    cert = cf.certify(flow)
    assert cert.lower <= cert.estimate <= cert.upper


def test_overflowing_costs_are_refused():
    network = cf.Network([1], [2], [1e-80], [1], [0.15], [4], {(1, 2): 1000.0}, zones=2)
    with np.errstate(over="ignore", invalid="ignore"):
        with pytest.raises(ArithmeticError):
            cf.certify(cf.Flow(network, {(1, 2): [([0], 1000.0)]}))
        with pytest.raises(ArithmeticError):
            cf.assign(network)


def test_tolerance_is_a_lower_bound():
    assert Fraction(0.1 * 3.0) > Fraction(0.1) * 3  # rounding to nearest can overshoot the exact tolerance
    rng = random.Random(1)
    cases = [(0.1, 3.0, 0.1, 0.3, 0.7)]
    for _ in range(2000):
        lower = rng.uniform(-1e5, 1e5)
        cases.append((rng.uniform(0, 1e-3), rng.uniform(1, 1e7), rng.uniform(0, 0.5), lower, lower + rng.uniform(0, 10)))
    for eps_abs, tc0, eps_rel, lower, upper in cases:
        smallest = lower if lower > 0 else -upper if upper < 0 else 0.0
        exact = Fraction(eps_abs) * Fraction(tc0) + Fraction(eps_rel) * Fraction(smallest)
        assert Fraction(appraisal._tolerance(eps_abs, tc0, eps_rel, lower, upper)) <= exact


def test_printed_bounds_are_rounded_outwards():
    rng = random.Random(2)
    values = [0.1, 2 / 3, -2 / 3, 1e-7, 123456789.123, 2.0 ** -1070, 1.7e308, 7480225.341]
    values += [rng.uniform(-1, 1) * 10.0 ** rng.randint(-30, 30) for _ in range(2000)]
    for x in values:
        for digits in (3, 7, 10, 15):
            assert Decimal(_format.down(x, digits)) <= Decimal(x) <= Decimal(_format.up(x, digits))
    assert _format.up(2.0000000000000004, 6) == "2.00001" and _format.down(1.25, 6) == "1.25"


def contains(estimate, bound, lower, upper):
    """Whether the printed estimate, plus or minus the printed bound, covers the interval from lower to upper."""
    with localcontext(Context(prec=1000)):
        e, b = Decimal(estimate), Decimal(bound)
        return e - b <= Decimal(lower) and Decimal(upper) <= e + b


def test_printed_error_bounds_hold_for_the_printed_estimate(tmp_path):
    estimate = lower = 1234.5678901234567
    upper = float(np.nextafter(lower, np.inf))
    cert = Certificate(lower, upper, estimate, 1e-9)
    for digits, bound_digits in ((7, 3), (10, 3), (15, 15)):  # rounding only the estimate's bound fails at each
        assert not contains(_format.near(estimate, digits), _format.up(cert.error_bound, bound_digits), lower, upper)
    rng = random.Random(3)
    cases = [(lower, upper, estimate)]
    for _ in range(2000):
        low = rng.uniform(-1, 1) * 10.0 ** rng.randint(-10, 10)
        high = low + abs(low) * 10.0 ** rng.uniform(-16, 0)
        cases.append((low, high, rng.uniform(low, high)))
    for low, high, est in cases:
        for digits, bound_digits in ((7, 3), (10, 3), (15, 15)):
            text = _format.near(est, digits)
            assert contains(text, _format.error_bound(text, low, high, bound_digits), low, high)

    benefit = cf.Benefit("s", estimate, lower, upper, cert.error_bound, 1.0, "accuracy met", 1e-9, 1, 0.0, (0.0, 1.0))
    result = cf.Appraisal(cert, "accuracy target met", {"s": benefit}, 1e-5, 0.1, 1.0)
    result.to_csv(tmp_path / "out.csv")
    with open(tmp_path / "out.csv") as f:
        row = next(csv.DictReader(f))
    table = next(line.split() for line in str(result).splitlines() if line.startswith("s "))
    printed = re.search(r"cost (\S+) in .* error bound (\S+),", str(cert)).groups()
    for text, bound in ((row["estimate"], row["error_bound"]), (table[1], table[4]), printed):
        assert contains(text, bound, lower, upper)


def test_table_and_csv_keep_the_guarantees(files):
    base = cf.read_tntp(files / "net.tntp", files / "trips.tntp")
    result = cf.appraise(base, cf.read_schemes(files / "schemes.csv", base))
    result.to_csv(files / "out.csv")
    with open(files / "out.csv") as f:
        rows = {r["scheme"]: r for r in csv.DictReader(f)}
    for b in result:
        row = rows[b.scheme]
        printed = next(line.split() for line in str(result).splitlines() if line.startswith(b.scheme))
        for estimate, low, high, bound in ((row["estimate"], row["lower"], row["upper"], row["error_bound"]),
                                           printed[1:5]):
            assert Decimal(low) <= Decimal(b.lower) and Decimal(b.upper) <= Decimal(high)
            assert contains(estimate, bound, b.lower, b.upper)
        assert Decimal(row["tolerance"]) <= Decimal(b.tolerance)
        assert float(row["lower"]) <= b.lower and b.upper <= float(row["upper"])


def test_signs_ranking_and_largest_benefit():
    base = two_routes()
    j0 = affine_equilibrium_cost(base)
    cases = {"wider": {"m1": 2.0}, "narrower": {"m1": 0.5}, "tiny": {"m2": 1 + 1e-9}}
    result = cf.appraise(base, {name: two_routes(**m) for name, m in cases.items()})
    for name, m in cases.items():
        benefit = j0 - affine_equilibrium_cost(two_routes(**m))
        assert Fraction(result[name].lower) <= benefit <= Fraction(result[name].upper)
        assert result[name].accuracy_met and result[name].status == "accuracy met"
    assert [result[n].sign for n in cases] == ["positive", "negative", "unresolved"]
    assert result.compare("wider", "narrower")[0] > 0
    assert result.largest() == "wider"


def test_status_says_why_a_scheme_stopped():
    base, scheme = two_bpr_routes(), two_bpr_routes(m1=2.0)
    limited = cf.appraise(base, {"s": scheme}, max_iter=1)
    assert limited.base_status == "iteration limit"
    assert limited["s"].status == "iteration limit" and not limited["s"].accuracy_met
    j0 = cf.certify(cf.assign(base, rgap=1e-13))
    j1 = cf.certify(cf.assign(scheme, rgap=1e-13))
    assert limited["s"].lower <= j0.upper - j1.lower and j0.lower - j1.upper <= limited["s"].upper
    strict = cf.appraise(base, {"s": scheme}, eps_abs=1e-300, eps_rel=0.0)["s"]
    assert strict.status in ("checkpoints exhausted", "stalled") and not strict.accuracy_met


def test_default_tc0_is_never_negative():
    """Far from equilibrium the certified lower bound on the base total cost is negative, and tc0 is then 0."""
    steep = cf.Network([1, 1], [2, 2], [1, 1], [1, 2], [100, 0], [1, 1], {(1, 2): 1}, zones=2)
    result = cf.appraise(steep, {"s": steep}, max_iter=0)
    assert result.base.lower < 0 and result.tc0 == 0 and result["s"].tolerance == 0
    assert result["s"].status == "iteration limit" and result["s"].lower <= 0 <= result["s"].upper


def test_intervals_that_do_not_overlap_are_refused(monkeypatch):
    base, scheme = two_bpr_routes(), two_bpr_routes(m1=2.0)
    real, shift = appraisal.certify, iter(range(0, 10 ** 6, 10))

    def disjoint(flow):
        cert = real(flow)
        if flow.network is base:
            return cert
        k = next(shift)
        return Certificate(cert.lower + k, cert.upper + k, cert.estimate + k, cert.rgap)

    monkeypatch.setattr(appraisal, "certify", disjoint)
    with pytest.raises(ArithmeticError):
        cf.appraise(base, {"s": scheme}, eps_abs=1e-300, eps_rel=0.0)


def one_link(**changes):
    args = dict(init_node=[1], term_node=[2], capacity=[1], free_flow_time=[1], b=[0.15], power=[4],
                demand={(1, 2): 1}, zones=2)
    args.update(changes)
    return cf.Network(**args)


def invalid_inputs():
    net = two_routes()
    pair = (1, 2)
    return {
        "route not connected": lambda: cf.Flow(net, {pair: [([0, 1], 1000.0)]}),
        "flows short of demand": lambda: cf.Flow(net, {pair: [([0], 500.0)]}),
        "negative flow": lambda: cf.Flow(net, {pair: [([0], 1001.0), ([1], -1.0)]}),
        "flow not a number": lambda: cf.Flow(net, {pair: [([0], float("nan")), ([1], 1000.0)]}),
        "infinite flow": lambda: cf.Flow(net, {pair: [([0], float("inf"))]}),
        "fractional link position": lambda: cf.Flow(net, {pair: [([0.5], 1000.0)]}),
        "routes for a pair without demand": lambda: cf.Flow(net, {pair: [([0], 1000.0)], (2, 1): [([0], 1.0)]}),
        "no link to change": lambda: net.scale_capacity({(2, 1): 1.5}),
        "zero multiplier": lambda: net.scale_capacity({pair: 0}),
        "zero capacity": lambda: one_link(capacity=[0]),
        "fractional power": lambda: one_link(power=[4.5]),
        "fractional node": lambda: one_link(init_node=[1.5]),
        "no links": lambda: one_link(init_node=[], term_node=[], capacity=[], free_flow_time=[], b=[], power=[]),
        "demand not a number": lambda: one_link(demand={pair: float("nan")}),
        "negative demand": lambda: one_link(demand={pair: -1}),
        "no demand": lambda: one_link(demand={}),
        "only trips within zones": lambda: one_link(demand={(1, 1): 5}),
        "demand outside the zones": lambda: one_link(demand={(1, 3): 1}),
        "demand given twice": lambda: one_link(demand={pair: 1, ("1", "2"): 2}),
        "demand too small to repair": lambda: one_link(demand={pair: 1e-30}),
        "no route": lambda: cf.assign(one_link(demand={(2, 1): 1})),
        "nothing costs anything": lambda: cf.assign(one_link(free_flow_time=[0])),
        "negative rgap": lambda: cf.assign(net, rgap=-1),
        "fractional max_iter": lambda: cf.assign(net, max_iter=1.5),
        "negative eps_abs": lambda: cf.appraise(net, {"s": net}, eps_abs=-1),
        "eps_rel not a number": lambda: cf.appraise(net, {"s": net}, eps_rel=float("nan")),
        "both tolerances zero": lambda: cf.appraise(net, {"s": net}, eps_abs=0, eps_rel=0),
        "zero tc0": lambda: cf.appraise(net, {"s": net}, tc0=0),
        "no schemes": lambda: cf.appraise(net, {}),
        "scheme with other demand": lambda: cf.appraise(net, {"s": two_routes(demand=900.0)}),
    }


@pytest.mark.parametrize("case", sorted(invalid_inputs()))
def test_invalid_inputs_are_refused(case):
    with pytest.raises(ValueError):
        invalid_inputs()[case]()


def test_tntp_reader(files):
    network = cf.read_tntp(files / "net.tntp", files / "trips.tntp")
    assert network.n_links == 3 and dict(network.demand) == {(1, 2): 1000.0}
    assert np.allclose(network.cost(np.zeros(3)), [15, 5, 5])


@pytest.mark.parametrize("old, new", [
    ("<NUMBER OF LINKS> 3", "<NUMBER OF LINKS> 3\n<TOLL FACTOR> 0.1"),
    ("<NUMBER OF LINKS> 3", "<NUMBER OF LINKS> 4"),
    ("1 3 100 1 5 0.1 1", "1 3 100 1 five 0.1 1"),
    ("2 : 1000.0;", "2 : 1000.0;    2 : 5.0;"),
    ("2 : 1000.0;", "2 = 1000.0;"),
    ("<END OF METADATA>", ""),
])
def test_tntp_reader_refuses_files_it_cannot_read_exactly(files, old, new):
    for name in ("net.tntp", "trips.tntp"):
        path = files / name
        path.write_text(path.read_text().replace(old, new, 1))
    with pytest.raises(ValueError):
        cf.read_tntp(files / "net.tntp", files / "trips.tntp")


@pytest.mark.parametrize("text", [
    "scheme,init_node,term_node\nA,1,3\n",
    "scheme,init_node,term_node,capacity_multiplier,fft_multiplier\nA,1,3,2,1\n",
    "scheme,init_node,term_node,capacity_multiplier\nA,1,3,2\nA,1,3,1.5\n",
    "scheme,init_node,term_node,capacity_multiplier\nA,1,3,0\n",
    "scheme,init_node,term_node,capacity_multiplier\nA,1,3,two\n",
    "scheme,init_node,term_node,capacity_multiplier\nA,2,1,2\n",
    "scheme,init_node,term_node,capacity_multiplier\n",
])
def test_scheme_files_are_checked(files, text):
    base = cf.read_tntp(files / "net.tntp", files / "trips.tntp")
    (files / "bad.csv").write_text(text)
    with pytest.raises(ValueError):
        cf.read_schemes(files / "bad.csv", base)


def test_scheme_file_saved_by_excel(files):
    base = cf.read_tntp(files / "net.tntp", files / "trips.tntp")
    (files / "excel.csv").write_bytes(b"\xef\xbb\xbfscheme,init_node,term_node,capacity_multiplier\r\nA,1,3,2\r\n")
    assert list(cf.read_schemes(files / "excel.csv", base)) == ["A"]


def test_command_line(files, capsys):
    net, trips, schemes = (str(files / name) for name in ("net.tntp", "trips.tntp", "schemes.csv"))
    main(["appraise", net, trips, schemes, "-o", str(files / "results.csv")])
    with open(files / "results.csv") as f:
        rows = list(csv.DictReader(f))
    assert [(r["scheme"], r["sign"], r["status"], r["accuracy_met"]) for r in rows] == [
        ("wider", "positive", "accuracy met", "True"), ("narrower", "negative", "accuracy met", "True")]
    assert "Largest benefit: wider" in capsys.readouterr().out
    main(["demo"])
    assert "Example 1" in capsys.readouterr().out
    main(["certify", net, trips])
    assert "Certificate: equilibrium total cost" in capsys.readouterr().out
    with pytest.raises(SystemExit) as stop:
        main(["appraise", net, trips, str(files / "missing.csv")])
    assert str(stop.value).startswith("certiflow: ")
