"""Example 1 of the paper, in which the certified error bound equals the actual error."""
from __future__ import annotations

from . import _format
from .certificate import certify
from .network import Network
from .solver import Flow

STEPS = (0.5, 0.1, 0.01, 0.001)

INTRO = """CertiFlow demo: Example 1 of Li, Chen and Jin (2026)

One OD pair with demand 1 has two routes. Route 1 costs 1 + x at flow x and route 2 costs 2. Both costs are 1 higher
than in the paper's Figure 1, because a BPR cost cannot be x, and the shift leaves the gap, the error and its bound
unchanged. At equilibrium every trip uses route 1, so the equilibrium total cost is 2. Each row moves z trips to
route 2, certifies the total cost at that flow and compares the error of the usual estimate (the shortest-path travel
time) with its certified bound.
"""

OUTRO = """
The bound equals the error in exact arithmetic. The computed bound is rounded upwards at every step, so that it stays
guaranteed, and this raises only its last digit shown. The error is the square root of the gap, so a small gap does
not mean a small error."""


def demo():
    """Print Example 1 of the paper.

    One OD pair with demand 1 has two routes. Route 1 costs ``1 + x`` and route 2 costs 2, which is the paper's
    example with d = sigma = 1 and t-bar = 2. The paper's Figure 1 uses t-bar = 1, which no BPR cost with a positive
    free-flow time can express. The gap, the error and its bound do not depend on t-bar.
    """
    network = Network([1, 1], [2, 2], [1, 1], [1, 2], [1, 0], [1, 1], {(1, 2): 1}, zones=2)
    print(INTRO)
    print(f"{'z':>8}{'gap':>10}{'actual error':>16}{'certified bound':>19}")
    for z in STEPS:
        cert = certify(Flow(network, {(1, 2): [([0], 1 - z), ([1], z)]}))
        print(f"{_format.near(z, 3):>8}{_format.near(cert.rgap * cert.estimate, 3):>10}"
              f"{_format.near(2 - cert.estimate, 6):>16}{_format.up(cert.error_bound, 6):>19}")
    print(OUTRO)
