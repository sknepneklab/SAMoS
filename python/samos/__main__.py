"""Command line interface: ``samos run file.conf`` / ``samos convert file.conf`` / ``samos convert-input ...``."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        prog="samos",
        description="SAMoS -- Soft Active Matter on Surfaces. Simulations are written as Python "
        "scripts (import samos). This tool runs or converts legacy .conf command files.",
    )
    sub = parser.add_subparsers(dest="cmd", required=True)
    p_run = sub.add_parser("run", help="run a legacy .conf command file")
    p_run.add_argument("conf", type=Path)
    p_run.add_argument("-q", "--quiet", action="store_true", help="do not print progress")
    p_conv = sub.add_parser("convert", help="convert a legacy .conf file into a Python script")
    p_conv.add_argument("conf", type=Path)
    p_conv.add_argument("-o", "--output", type=Path, help="output file (default: stdout)")
    p_inp = sub.add_parser("convert-input", help="convert input files in the legacy text format into a JSON configuration")
    p_inp.add_argument("particles", type=Path, help="particle file")
    p_inp.add_argument("--box", type=float, nargs=3, required=True, metavar=("LX", "LY", "LZ"), help="box lengths")
    p_inp.add_argument("--periodic", action="store_true", help="periodic boundary conditions")
    p_inp.add_argument("--bonds", type=Path, help="bond file")
    p_inp.add_argument("--angles", type=Path, help="angle file")
    p_inp.add_argument("--boundary", type=Path, help="boundary connectivity file of a tissue")
    p_inp.add_argument("-o", "--output", type=Path, required=True, help="JSON configuration to write")
    p_info = sub.add_parser("info", help="list all available constraints, potentials, integrators, ...")
    del p_info

    args = parser.parse_args(argv)
    if args.cmd == "run":
        from .legacy import run_file

        run_file(args.conf, verbose=not args.quiet)
    elif args.cmd == "convert":
        from .legacy import convert

        script = convert(args.conf.read_text().splitlines(), source_name=args.conf.name)
        if args.output:
            args.output.write_text(script)
        else:
            sys.stdout.write(script)
    elif args.cmd == "convert-input":
        from .configuration import convert_legacy

        conf = convert_legacy(args.particles, args.box, args.output, periodic=args.periodic,
                              bonds=args.bonds, angles=args.angles, boundary=args.boundary)
        print(f"Wrote {args.output}: {conf}")
    elif args.cmd == "info":
        import samos

        for category, names in samos.available().items():
            print(f"{category}: {', '.join(names)}")
        print(f"CGAL triangulation (tissues): {'yes' if samos.has_cgal else 'no'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
