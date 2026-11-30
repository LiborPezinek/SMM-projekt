"""Společné funkce pro 1D Eulerovy rovnice."""

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

from third_party.riemann_book.euler import exact_riemann_solution



GAMMA = 1.4
C_CFL = 0.9


@dataclass(frozen=True)
class RiemannCase:
    """Počáteční skok v x0. Obě strany mají pořadí (hustota, rychlost, tlak)."""

    final_time: float
    x0: float
    left: tuple
    right: tuple
    length: float = 1.0


# Čísla případů a primitivní veličiny podle tabulky na straně 3 zadání.
CASES = (
    RiemannCase(0.2, 0.5, (1, 0, 1), (0.125, 0, 0.1)),
    RiemannCase(0.2, 0.3, (1, 0.75, 1), (0.125, 0, 0.1)),
    RiemannCase(0.15, 0.5, (1, -2, 0.4), (1, 2, 0.4)),
    RiemannCase(0.012, 0.5, (1, 0, 1000), (1, 0, 0.01)),
    RiemannCase(0.035, 0.4, (5.99924, 19.5975, 460.894), (5.99942, -6.19633, 46.0950)),
    RiemannCase(0.012, 0.8, (1, -19.59754, 1000), (1, -19.59745, 0.01)),
)


def to_conservative(rho, u, p):
    """Z primitivních veličin sestaví stav W = (ρ, ρu, E)."""

    rho, u, p = np.broadcast_arrays(rho, u, p)
    energy = p / (GAMMA - 1) + 0.5 * rho * u**2
    
    return np.stack((rho, rho * u, energy), axis=-1)


def to_primitive(W):
    """Vrátí (ρ, u, p) pro jednu buňku nebo pro celé pole stavů."""

    rho, momentum, energy = np.moveaxis(W, -1, 0)
    u = momentum / rho
    p = (GAMMA - 1) * (energy - 0.5 * momentum * u)

    valid = (rho > 0) & (p > 0) & np.isfinite(rho) & np.isfinite(p) & np.isfinite(u)
    if not np.all(valid):
        i = np.flatnonzero(~valid)[0]
        raise ValueError(f"buňka {i}: ρ={rho.flat[i]:.8g}, u={u.flat[i]:.8g}, p={p.flat[i]:.8g}")
    
    return rho, u, p


def physical_flux(W):
    """Fyzikální tok f(W): tok hmotnosti, hybnosti a celkové energie."""

    _, u, p = to_primitive(W)
    momentum, energy = W[..., 1], W[..., 2]

    return np.stack((momentum, momentum * u + p, u * (energy + p)), axis=-1)


def max_wave_speed(W):
    """Pro každý stav vrátí největší absolutní charakteristickou rychlost |u| + a."""

    rho, u, p = to_primitive(W)
    return np.abs(u) + np.sqrt(GAMMA * p / rho)


def time_step(W, h, remaining):
    """CFL z buněčných stavů v čase n. Poslední krok končí přesně v zadaném T."""

    lambda_max = np.max(max_wave_speed(W[1:-1]))
    return min(C_CFL * h / lambda_max, remaining)


def extrapolate_on_boundary(W):
    """Extrapolace: v pomocných buňkách zopakujeme nejbližší fyzický stav."""

    W[0] = W[1]
    W[-1] = W[-2]


def initialize_net_and_W(case, n_cells):
    """Rovnoměrná síť a počáteční stav W."""
    
    if n_cells < 2:
        raise ValueError("Počet fyzických buněk musí být alespoň 2.")
    h = case.length / n_cells
    x = (np.arange(n_cells) + 0.5) * h

    # Vytvořím pole W - konzervativní stavy v každé buňce, v pomocných extrapolace.
    W = np.empty((n_cells + 2, 3))
    W[1:-1] = np.where((x < case.x0)[:, None],
                       to_conservative(*case.left), to_conservative(*case.right))
    extrapolate_on_boundary(W)

    return x, h, W


def exact_riemann(case, x, t_final):
    """Vyhodnotí přesné řešení Clawpacku v bodech x. Výstup má složky (ρ, u, p) - primitivní stavy."""

    x = np.asarray(x, dtype=float)
    if t_final < 0:
        raise ValueError("Čas musí být nezáporný.")

    # Pokud je čas nulový, vrátím počáteční podmínky.
    if t_final == 0:
        return np.where((x < case.x0)[..., None], case.left, case.right)

    # Knihovna přijímá konzervativní stavy a vrací funkci podobnostní souřadnice ξ.
    left = to_conservative(*case.left)
    right = to_conservative(*case.right)
    _, speeds, evaluate, _ = exact_riemann_solution(left, right, gamma=GAMMA)   # Vrátí rychlosti a funkci pro vyhodnocení v bodě ξ = x/t.
    xi = (x - case.x0) / t_final

    # V bodě kontaktní nespojitosti bereme pravou limitu, stejně jako při t = 0.
    contact = speeds[1]
    xi = np.where(xi == contact, np.nextafter(contact, np.inf), xi)

    # Vyhodnotím přesné řešení v každém bodě xi. Funkce evaluate vrací konzervativní stavy.
    W = np.stack(evaluate(xi), axis=-1)

    return np.stack(to_primitive(W), axis=-1)


def plot_comparison(case_number, case, x, W, output_dir, *, method_label="HLLC3", filename_suffix=""):
    """Uloží tři profily v čase T: body jsou středy buněk, čára je přesné řešení."""

    # spočítám přesné řešení v jemnější síti, abych měl hladkou čáru.
    fine_x = np.linspace(0, case.length, max(2001, 4 * len(x)))
    exact = exact_riemann(case, fine_x, case.final_time)

    # vykreslení: tři podgrafy (rho, u, p), sdílená osa x, popisky, legenda, mřížka.
    fig, axes = plt.subplots(3, 1, sharex=True, figsize=(8, 8), layout="constrained")
    fig.suptitle(f"Příklad {case_number}   ·   t = {case.final_time:g}   ·   N = {len(x)}")
    labels = ("Hustota ρ", "Rychlost u", "Tlak p")
    for i, values in enumerate(to_primitive(W)):
        ax = axes[i]
        ax.plot(fine_x, exact[:, i], color="black", linewidth=1.4, label="Přesné řešení")
        ax.plot(x, values, ".", color="tab:blue", markersize=3.5, label=method_label)
        ax.set_ylabel(labels[i])
        ax.grid(alpha=0.22)
    axes[0].legend()
    axes[-1].set(xlabel="Poloha x", xlim=(0, case.length))

    # Uložení obrázku do "vysledky".
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    path = output_dir / f"priklad_{case_number}{filename_suffix}.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)

    return path
