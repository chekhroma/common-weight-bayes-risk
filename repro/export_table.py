from fractions import Fraction as F
import json
from pathlib import Path

BASE = Path(__file__).resolve().parent
COLUMNS = ("pair_lower", "pair_upper", "lower", "upper")
SEPARATIONS = tuple(map(F, ("1/2", "1", "2", "3", "4", "6", "8", "10")))

def build_rows(data):
    rows = data["results"]
    if tuple(F(row["delta"]) for row in rows) != SEPARATIONS:
        raise ValueError("Unexpected separation order or incomplete set of cases.")
    output = []
    for row in rows:
        left, right, lower, upper = (F(row[key]) for key in COLUMNS)
        if not (0 < left <= right <= 1 and 0 < lower <= upper <= 1):
            raise ValueError("An interval lies outside the probability scale.")
        if max(right - left, upper - lower) >= F(1, 10**6):
            raise ValueError("An exported enclosure is too wide.")
        if left > upper:
            raise ValueError("The best pair cannot exceed the global optimum.")
        delta = F(row["delta"])
        if (lower > right) != (delta <= 3):
            raise ValueError("Review the strictness comparison in Section 6.")
        if delta == 1 and lower - right < F(648, 10000):
            raise ValueError("The 6.48 percentage point claim needs review.")
        label = "0.5" if delta == F(1, 2) else str(delta)
        output.append(" & ".join([label] + [row[key] for key in COLUMNS]) + r"\\")
    return "\n".join(output) + "\n"

def main():
    doc = json.loads((BASE / "fine.json").read_text(encoding="utf-8"))
    table = BASE.parent / "table1_rows.tex"
    table.write_text(build_rows(doc), encoding="ascii", newline="\n")
    print("Table 1 exported with 8 rows and 32 certified endpoints.")

if __name__ == "__main__":
    main()
