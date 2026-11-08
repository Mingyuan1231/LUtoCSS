"""JSON command-line interface; exit codes: 0 YES, 1 NO, 2 invalid input."""
import argparse
import json
from pathlib import Path
import sys

from . import StabilizerCode, lu_equivalence, to_css


def read_code(path):
    with Path(path).open(encoding="utf-8") as stream:
        data = json.load(stream)
    if not isinstance(data, dict):
        raise ValueError("Input must be a JSON object")
    if "adjacency" in data:
        if set(data) != {"adjacency"}:
            raise ValueError("An adjacency input must contain only 'adjacency'")
        return StabilizerCode.from_graph(data["adjacency"])
    if not {"n", "generators"} <= data.keys() or set(data) - {"n", "generators", "k"}:
        raise ValueError("Expected n, generators, and optionally k")
    if not isinstance(data["generators"], list):
        raise ValueError("generators must be an array of signed Pauli words")
    code = StabilizerCode.from_paulis(data["generators"], n=data["n"])
    if "k" in data and data["k"] != code.k:
        raise ValueError("Declared k does not match the stabilizer rank")
    return code


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)
    css = subparsers.add_parser("to-css", help="Convert a stabilizer code to CSS")
    css.add_argument("source")
    pair = subparsers.add_parser("equivalent", help="Decide LU equivalence of two codes")
    pair.add_argument("source")
    pair.add_argument("target")
    for sub in (css, pair):
        sub.add_argument("-o", "--output", help="Write JSON to this file instead of stdout")
    args = parser.parse_args(argv)
    try:
        source = read_code(args.source)
        if args.command == "to-css":
            result = to_css(source)
            data = result.to_dict() if result else {"convertible": False}
        else:
            result = lu_equivalence(source, read_code(args.target))
            data = result.to_dict() if result else {"equivalent": False}
        text = json.dumps(data, indent=2) + "\n"
        if args.output:
            Path(args.output).write_text(text, encoding="utf-8")
        else:
            print(text, end="")
        return 0 if result else 1
    except (ValueError, TypeError, OSError) as error:
        print(f"lu-css: {error}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
