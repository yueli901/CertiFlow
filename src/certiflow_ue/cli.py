"""The certiflow command: certiflow demo, certiflow certify and certiflow appraise."""
import argparse
import sys

from . import __version__
from .appraisal import appraise, read_schemes
from .certificate import certify
from .demo import demo
from .network import read_tntp
from .solver import assign


def main(argv=None):
    parser = argparse.ArgumentParser(prog="certiflow", description="Certified accuracy for user-equilibrium traffic "
                                     "assignment and scheme appraisal.")
    parser.add_argument("-V", action="version", version=f"certiflow {__version__}")
    commands = parser.add_subparsers(dest="command", metavar="command", required=True)
    commands.add_parser("demo", help="run Example 1 of the paper", description="Run Example 1 of the paper.")

    one = commands.add_parser("certify", help="solve a TNTP network and certify its equilibrium total cost",
                              description="Solve a TNTP network and certify its equilibrium total cost.")
    one.add_argument("net_file", help="TNTP network file")
    one.add_argument("trips_file", help="TNTP trips file")
    one.add_argument("-g", dest="rgap", type=float, default=1e-10, help="relative gap to solve to (default 1e-10)")

    many = commands.add_parser("appraise", help="certify the benefits of capacity schemes on a TNTP network",
                               description="Certify the benefits of capacity schemes on a TNTP network.")
    many.add_argument("net_file", help="TNTP network file")
    many.add_argument("trips_file", help="TNTP trips file")
    many.add_argument("schemes_file", help="CSV file with the columns scheme, init_node, term_node, "
                      "capacity_multiplier")
    many.add_argument("-o", dest="output", metavar="CSV", help="also write the results to this CSV file")
    many.add_argument("-a", dest="eps_abs", type=float, default=1e-5,
                      help="absolute tolerance, as a share of the base total cost (default 1e-5)")
    many.add_argument("-r", dest="eps_rel", type=float, default=0.1,
                      help="relative tolerance, as a share of the benefit (default 0.1)")
    many.add_argument("-v", dest="verbose", action="store_true", help="print every certificate")

    args = parser.parse_args(argv)
    try:
        if args.command == "demo":
            demo()
        elif args.command == "certify":
            network = read_tntp(args.net_file, args.trips_file)
            print(network)
            flow = assign(network, rgap=args.rgap)
            print(f"Assignment {flow.status} after {flow.iterations} iteration{'' if flow.iterations == 1 else 's'}")
            print(f"Certificate: {certify(flow)}")
        else:
            base = read_tntp(args.net_file, args.trips_file)
            result = appraise(base, read_schemes(args.schemes_file, base), eps_abs=args.eps_abs,
                              eps_rel=args.eps_rel, verbose=args.verbose)
            print(result)
            if args.output:
                result.to_csv(args.output)
                print(f"\nWritten to {args.output}")
    except (OSError, ValueError, ArithmeticError) as error:
        sys.exit(f"certiflow: {error}")
