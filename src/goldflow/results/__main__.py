"""Build the source-only website or a portable results bundle."""

import argparse
from pathlib import Path

from . import build_site, pack_results


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    site = commands.add_parser("site", help="Build a website from the repository templates")
    site.add_argument("--source", type=Path, default=Path.cwd(), help="GoldFlow repository root")
    site.add_argument("--output", type=Path, required=True, help="Empty destination directory")
    pack = commands.add_parser("pack", help="Extract presentation data from completed reports")
    pack.add_argument("--input", type=Path, required=True, help="Completed outputs directory")
    pack.add_argument("--output", type=Path, required=True, help="Empty destination directory")
    pack.add_argument(
        "--attachments", action="store_true", help="Include PDFs, figures, video and linked exports"
    )
    args = parser.parse_args(argv)
    try:
        if args.command == "site":
            print(build_site(args.source, args.output).as_uri())
        else:
            manifest = pack_results(args.input, args.output, args.attachments)
            print(
                f"{len(manifest['views'])} interactive views, {len(manifest['assets'])} companion files"
            )
            print(args.output.resolve())
    except (ValueError, OSError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
