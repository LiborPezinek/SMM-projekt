"""
Spuštění všech příkladů: python main.py
Pouze první příklad: python main.py --case 0 --cells 200
Druhý řád s centrální diferencí: python main.py --order 2 --b 0 --limiter on
"""

import argparse
import sys
from pathlib import Path

from common import CASES, plot_comparison
from euler_1d import solve_first_order
from euler_1d_second_order import NonphysicalStateError, solve_second_order

def parse_args():
    """Parses command line arguments."""

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--order", type=int, choices=(1, 2), default=1, help="řád metody (výchozí: 1)")
    parser.add_argument("--b", type=int, choices=(-1, 0, 1), help="diference pro druhý řád (výchozí: 0)")
    parser.add_argument("--limiter", choices=("on", "off"), help="limiter pro druhý řád (výchozí: on)")
    parser.add_argument("--case", type=int, choices=range(len(CASES)), help="číslo příkladu (výchozí: všechny)")
    parser.add_argument("--cells", type=int, default=200, help="počet fyzických buněk (výchozí: 200)")
    parser.add_argument("--output-dir", type=Path, default=Path("vysledky"), help="adresář pro obrázky")
    
    args = parser.parse_args()

    # sanity check: počet buněk musí být alespoň 2, jinak by se síť nedala vytvořit.
    if args.cells < 2:
        parser.error("počet buněk musí být alespoň 2")
    # sanity check: pokud je zvolen první řád, neměly by být zadány volby --b a --limiter.
    if args.order == 1 and (args.b is not None or args.limiter is not None):
        parser.error("volby --b a --limiter se používají s --order 2")
    if args.b is None:
        args.b = 0
    if args.limiter is None:
        args.limiter = "on"

    return args

def main():
    """Bez argumentů vypočítá příklady 0 až 5 a uloží obrázky do adresáře 'vysledky'."""

    args = parse_args()

    # Proiteruji všechny případy, pokud nebyl zadán konkrétní. Vypočítám, porovnám s teoretickým, vykreslím.
    cases = range(len(CASES)) if args.case is None else [args.case]
    status = 0
    for number in cases:
        case = CASES[number]
        if args.order == 1:
            x, W = solve_first_order(case, args.cells)
            print(plot_comparison(number, case, x, W, args.output_dir))
        else:
            use_limiter = args.limiter == "on"
            try:
                x, W = solve_second_order(case, args.cells, args.b, use_limiter=use_limiter)
            except NonphysicalStateError as error:
                print(f"Příklad {number}: {error}", file=sys.stderr)
                status = 1
                continue
            mode = "s limiterem" if use_limiter else "bez limiteru"
            print(plot_comparison(
                number, case, x, W, args.output_dir,
                method_label=f"Rusakovův tok, 2. řád, b={args.b}, {mode}",
                filename_suffix=f"_rad2_b{args.b}_limiter_{args.limiter}",
            ))
    return status


if __name__ == "__main__":
    sys.exit(main())
