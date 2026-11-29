# SMM-projekt
The  final project of the SMM subject

Přesné řešení počítá funkce `exact_riemann_solution` z [doprovodného kódu knihy *Riemann Problems and Jupyter Solutions*](https://github.com/clawpack/riemann_book/blob/5b171f11fd7a3e810ee7a74a4d9f2dff01d65a6e/exact_solvers/euler.py).
Numerická část je v `third_party/riemann_book/` s licencí BSD-3-Clause. Výsledek SciPy `fsolve` v ní převádíme na skalár pro kompatibilitu s NumPy 2.x.

Závislosti nainstaluj příkazem `python -m pip install -r requirements.txt`. Příkaz `python main.py` vykreslí všech šest případů.
