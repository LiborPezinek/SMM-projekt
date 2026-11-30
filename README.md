# SMM-projekt
The  final project of the SMM subject

Přesné řešení počítá funkce `exact_riemann_solution` z [doprovodného kódu knihy *Riemann Problems and Jupyter Solutions*](https://github.com/clawpack/riemann_book/blob/5b171f11fd7a3e810ee7a74a4d9f2dff01d65a6e/exact_solvers/euler.py).
Numerická část je v `third_party/riemann_book/` s licencí BSD-3-Clause.

Závislosti nainstaluj příkazem `python -m pip install -r requirements.txt`. Příkaz `python main.py` vypočítá všech šest případů metodou prvního řádu s tokem HLLC3.

## Druhý řád

Příkaz `python main.py --order 2` spustí všech šest případů metodou MUSCL–Hancock s Rusakovovým tokem, na síti s 200 buňkami, s centrální diferencí (`--b 0`) a zapnutým limiterem (`--limiter on`).

Při rekonstrukci znamená `--b -1` pravou diferenci, `--b 0` průměr levé a pravé diference a `--b 1` levou diferenci. Přepínač `--limiter off` použije zvolenou diferenci v plné velikosti. Například pro porovnání vlivu limiteru na příklad 0 spusť oba příkazy.

```shell
python main.py --order 2 --case 0 --b -1 --limiter on
python main.py --order 2 --case 0 --b -1 --limiter off
```

Obrázky dokončených výpočtů se ukládají do `vysledky/`. Název souboru druhého řádu obsahuje číslo příkladu, diferenci i stav limiteru, například `priklad_0_rad2_b0_limiter_on.png`. 

Pokud během výpočtu vznikne nepřípustný stav, například záporný tlak, program ohlásí místo a fázi kroku a pokračuje dalším příkladem. Návratový kód 1 znamená, že alespoň jeden případ nedosáhl konečného času.

Při 200 buňkách a CFL 0,9 dosáhly předepsaného času tyto příklady:

| Diference | S limiterem | Bez limiteru |
|---|---|---|
| b = −1 | 0, 1,    3, 4 | 0, 1  |
| b = 0  | 0, 1, 2, 3, 4 | žádný |
| b = 1  | 0, 1, 2, 3, 4 | žádný |

Ve všech ostatních kombinacích vznikl nepřípustný stav při rekonstrukci. Například pro případ 5, b = 0 a zapnutý limiter vychází v buňce 163 při t ≈ 0,00023678 rekonstruovaný tlak −0,182. Omezení přírůstků jednotlivých konzervativních veličin samo o sobě nezaručuje kladný tlak vypočtený z jejich kombinace.
