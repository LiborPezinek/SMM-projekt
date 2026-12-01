# SMM-projekt
Finalni projekt predmetu SMM

Přesné řešení počítá funkce `exact_riemann_solution` z [doprovodného kódu knihy *Riemann Problems and Jupyter Solutions*](https://github.com/clawpack/riemann_book/blob/5b171f11fd7a3e810ee7a74a4d9f2dff01d65a6e/exact_solvers/euler.py).

Obrázky dokončených výpočtů se ukládají do `vysledky/`.

## Spuštění všech případů

Ř.1:
```shell
python main.py --order 1
```

Ř.2:
```shell
python main.py --order 2 --b -1 --limiter on
python main.py --order 2 --b -1 --limiter off
python main.py --order 2 --b  0 --limiter on
python main.py --order 2 --b  0 --limiter off
python main.py --order 2 --b  1 --limiter on
python main.py --order 2 --b  1 --limiter off
```


## Druhý řád

Při rekonstrukci znamená `--b -1` pravou diferenci, `--b 0` průměr levé a pravé diference a `--b 1` levou diferenci. Přepínač `--limiter off` použije zvolenou diferenci v plné velikosti.  

Například pro porovnání vlivu limiteru na příklad 0 spusť oba příkazy.

```shell
python main.py --order 2 --case 0 --b -1 --limiter on
python main.py --order 2 --case 0 --b -1 --limiter off
```

Při 200 buňkách a CFL 0,9 dosáhly předepsaného času tyto příklady:

| Diference | S limiterem | Bez limiteru |
|---|---|---|
| b = −1 | 0, 1,    3, 4 | 0, 1  |
| b = 0  | 0, 1, 2, 3, 4 | žádný |
| b = 1  | 0, 1, 2, 3, 4 | žádný |

Ve všech ostatních kombinacích vznikl nepřípustný stav při rekonstrukci.
