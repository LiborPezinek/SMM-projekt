"""
Spuštění všech příkladů: python main.py
Pouze první příklad: python main.py --case 0 --cells 200
"""

import argparse
from pathlib import Path

from euler_1d import CASES, plot_comparison, solve_first_order

def parse_args():
    """Parses command line arguments."""

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", type=int, choices=range(len(CASES)), help="číslo příkladu (výchozí: všechny)")
    parser.add_argument("--cells", type=int, default=200, help="počet fyzických buněk (výchozí: 200)")
    parser.add_argument("--output-dir", type=Path, default=Path("vysledky"), help="adresář pro obrázky")
    
    args = parser.parse_args()

    # sanity check: počet buněk musí být alespoň 2, jinak by se síť nedala vytvořit.
    if args.cells < 2:
        parser.error("počet buněk musí být alespoň 2")

    return args

def main():
    """Bez argumentů vypočítá příklady 0 až 5 a uloží obrázky do adresáře vysledky."""

    args = parse_args()

    # Proiteruji všechny případy, pokud nebyl zadán konkrétní. Vypočítám, porovnám, vykreslím.
    cases = range(len(CASES)) if args.case is None else [args.case]
    for number in cases:
        case = CASES[number]
        x, W = solve_first_order(case, args.cells)
        print(plot_comparison(number, case, x, W, args.output_dir))


if __name__ == "__main__":
    main()