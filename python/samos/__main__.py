"""Command line interface: ``samos run file.conf`` / ``samos convert file.conf``."""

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
    elif args.cmd == "info":
        import samos

        for category, names in samos.available().items():
            print(f"{category}: {', '.join(names)}")
        print(f"VTK output: {'yes' if samos.has_vtk else 'no'};  CGAL triangulation: {'yes' if samos.has_cgal else 'no'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
