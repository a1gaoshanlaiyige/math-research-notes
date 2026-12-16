"""Build the offline inspector. Run after check_star.py --csv polar105-star.csv."""

from argparse import ArgumentParser
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    csv = args.data.read_text(encoding="utf-8")
    if not re.fullmatch("[a-z0-9_,\n]+", csv) or len(csv.splitlines()) != 1826:
        raise SystemExit("Unexpected CSV content")
    html = (HERE / "polar105.template.html").read_text(encoding="utf-8")
    pieces = {
        "TABLES": csv,
        "MATH": (HERE / "polar.js").read_text(encoding="utf-8"),
        "VIEW": (HERE / "view.js").read_text(encoding="utf-8"),
    }
    for name, text in pieces.items():
        marker = "@@" + name + "@@"
        if html.count(marker) != 1 or "</script" in text.lower():
            raise SystemExit("Unexpected template content")
        html = html.replace(marker, text)
    with args.out.open("x", encoding="utf-8", newline="\n") as f:
        f.write(html)
    print("Wrote", args.out)


if __name__ == "__main__":
    main()
