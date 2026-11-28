"""Úkol 1: 1D Eulerovy rovnice, konečné objemy prvního řádu a tok HLLC3.

Instalace: python -m pip install numpy matplotlib
Spuštění všech příkladů: python euler_1d.py
Jeden příklad: python euler_1d.py --case 0 --cells 200
"""

import argparse
import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np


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
    """Z primitivních veličin sestaví stav W = (ρ, ρu, E) na poslední ose."""

    rho, u, p = np.broadcast_arrays(rho, u, p)
    energy = p / (GAMMA - 1) + 0.5 * rho * u**2
    
    return np.stack((rho, rho * u, energy), axis=-1)


def to_primitive(W):
    """Vrátí (ρ, u, p) pro jednu buňku nebo pro celé pole stavů."""

    # Vytahnu jednotlivé konzeravativní složky z W.
    rho, momentum, energy = np.moveaxis(W, -1, 0)

    u = momentum / rho
    p = (GAMMA - 1) * (energy - 0.5 * momentum * u)

    # Sanity checks
    if np.any(rho <= 0) or not np.all(np.isfinite(W)):
        raise ValueError("Stav musí být konečný a hustota kladná.")
    if np.any(p <= 0) or not np.all(np.isfinite(p)):
        raise ValueError("Tlak vypočtený z energie musí být konečný a kladný.")
    if np.any(np.isnan(u)) or not np.all(np.isfinite(u)):
        raise ValueError("Rychlost vypočtená z hybnosti musí být konečná.")
    
    return rho, u, p


def physical_flux(W):
    """Fyzikální tok f(W): tok hmotnosti, hybnosti a celkové energie."""
    _, u, p = to_primitive(W)
    momentum, energy = W[..., 1], W[..., 2]
    return np.stack((momentum, momentum * u + p, u * (energy + p)), axis=-1)


def hllc3_flux(W_L, W_R):
    """Numerický tok H podle str. 2–3. Přijímá pár stavů nebo pole párů."""
    W_L, W_R = np.asarray(W_L), np.asarray(W_R)
    rho_L, u_L, p_L = to_primitive(W_L)
    rho_R, u_R, p_R = to_primitive(W_R)
    a_L = np.sqrt(GAMMA * p_L / rho_L)
    a_R = np.sqrt(GAMMA * p_R / rho_R)
    p_est = np.maximum(0, (p_L + p_R) / 2
                       + (u_L - u_R) * (rho_L + rho_R) * (a_L + a_R) / 8)

    # q_K je doslovný předpis ze zadání pro větev p_est > p_K.
    def q(p):
        return np.where(p_est <= p, 1, np.sqrt(1 + (GAMMA + 1) * p_est / (2 * GAMMA * p)))

    S_L = u_L - a_L * q(p_L)
    S_R = u_R + a_R * q(p_R)
    d_L = rho_L * (S_L - u_L)
    d_R = rho_R * (S_R - u_R)
    S_star = (p_R - p_L + d_L * u_L - d_R * u_R) / (d_L - d_R)
    p_LR = (p_L + p_R + d_L * (S_star - u_L) + d_R * (S_star - u_R)) / 2
    D_star = np.stack((np.zeros_like(S_star), np.ones_like(S_star), S_star), axis=-1)

    # Krajní větve používají přímo fyzikální tok z příslušné strany.
    f_L, f_R = physical_flux(W_L), physical_flux(W_R)
    H = np.where((S_L >= 0)[..., None], f_L, f_R)
    # Prostřední větve mají stejný tvar. Počítáme je jen na vybraných stěnách.
    middle = (S_L < 0) & (S_R > 0)
    for mask, S_K, W_K, f_K in (
        (middle & (S_star >= 0), S_L, W_L, f_L),
        (middle & (S_star < 0), S_R, W_R, f_R),
    ):
        speed = S_K[mask, None]
        contact = S_star[mask, None]
        H[mask] = (contact * (speed * W_K[mask] - f_K[mask])
                   + speed * p_LR[mask, None] * D_star[mask]) / (speed - contact)
    return H


def extrapolate_on_boundary(W):
    """Extrapolace: v pomocných buňkách zopakujeme nejbližší fyzický stav."""
    W[0] = W[1]
    W[-1] = W[-2]


def   initialize_net_and_W(case, n_cells):
    """Rovnoměrná síť a počáteční stav W."""
    
    h = case.length / n_cells
    x = (np.arange(n_cells) + 0.5) * h

    # Vytvořím pole W - konzervativní stavy v každé buňce, v pomocných extrapolace.
    W = np.empty((n_cells + 2, 3))
    W[1:-1] = np.where((x < case.x0)[:, None],
                       to_conservative(*case.left), to_conservative(*case.right))
    extrapolate_on_boundary(W)

    return x, h, W


def solve_first_order(case, n_cells=200):
    """Vrátí středy fyzických buněk a konzervativní stavy v čase case.final_time."""

    x, h, W = initialize_net_and_W(case, n_cells)
    time = 0.0

    while time < case.final_time:
        extrapolate_on_boundary(W)
        rho, u, p = to_primitive(W[1:-1])

        lambda_max = np.max(np.abs(u) + np.sqrt(GAMMA * p / rho))
        # min, abychom nepřekročili konečný čas.
        tau = min(C_CFL * h / lambda_max, case.final_time - time)

        # H[i] patří stěně mezi W[i] a W[i+1]. Všechny toky jsou z času n.
        H = hllc3_flux(W[:-1], W[1:])
        W[1:-1] -= (tau / h) * (H[1:] - H[:-1])

        time += tau

    to_primitive(W[1:-1])  # sanity check i po posledním kroku.
    
    return x, W[1:-1]


def _wave_curve(p, state):
    """Hodnota tlakové funkce jedné vlny v rovnici pro společný tlak."""
    rho, _, p0 = state
    if p > p0:  # Rázová vlna: skokové podmínky pro ideální plyn.
        A = 2 / ((GAMMA + 1) * rho)
        B = (GAMMA - 1) / (GAMMA + 1) * p0
        return (p - p0) * math.sqrt(A / (p + B))
    # Expanzní vlna: změna rychlosti podél izentropy.
    a0 = math.sqrt(GAMMA * p0 / rho)
    exponent = (GAMMA - 1) / (2 * GAMMA)
    return 2 * a0 / (GAMMA - 1) * ((p / p0) ** exponent - 1)


def _exact_star_state(left, right):
    """Najde tlak a rychlost společné oběma stranám kontaktní vlny."""
    def residual(p):
        return _wave_curve(p, left) + _wave_curve(p, right) + right[1] - left[1]

    # Funkce je rostoucí. Najdeme interval s kořenem, potom ho půlíme.
    low, high = 0.0, max(left[2], right[2])
    if residual(low) >= 0:
        raise ValueError("Počáteční rychlosti vedou ke vzniku vakua.")
    while residual(high) < 0:
        high *= 2
    while True:
        p = (low + high) / 2
        value = residual(p)
        if high - low <= 1e-12 * p or value == 0:
            break
        if value > 0:
            high = p
        else:
            low = p
    u = 0.5 * (left[1] + right[1] + _wave_curve(p, right) - _wave_curve(p, left))
    return p, u


def exact_riemann(case, x, t):
    """Přesné řešení bez vakua v bodech x. Poslední osa má složky (ρ, u, p).

    Při t > 0 závisí řešení pouze na podobnostní proměnné ξ = (x − x₀)/t.
    Levý a pravý mezistav odděluje kontaktní vlna s rychlostí u_star.
    """
    x = np.asarray(x, dtype=float)
    if t < 0:
        raise ValueError("Čas musí být nezáporný.")
    if t == 0:
        return np.where((x < case.x0)[..., None], case.left, case.right)
    p_star, u_star = _exact_star_state(case.left, case.right)
    xi = (x.ravel() - case.x0) / t
    result = np.empty((xi.size, 3))

    # Směr −1 míří z kontaktu doleva, +1 doprava. V souřadnici směr * ξ
    # tak na obou stranách leží původní stav za vnějším okrajem vlny.
    for direction, state in [(-1, case.left), (1, case.right)]:
        rho, u, p = state
        side = xi < u_star if direction == -1 else xi >= u_star
        outward = direction * xi
        a = math.sqrt(GAMMA * p / rho)
        ratio = p_star / p
        result[side] = state
        if p_star > p:
            beta = (GAMMA - 1) / (GAMMA + 1)
            rho_star = rho * (ratio + beta) / (1 + beta * ratio)
            # Přesná rychlost rázu ze skokových podmínek.
            shock = direction * u + a * math.sqrt(
                ((GAMMA + 1) * ratio + GAMMA - 1) / (2 * GAMMA)
            )
            result[side & (outward < shock)] = (rho_star, u_star, p_star)
        else:
            rho_star = rho * ratio ** (1 / GAMMA)
            a_star = math.sqrt(GAMMA * p_star / rho_star)
            head = direction * u + a
            tail = direction * u_star + a_star
            result[side & (outward <= tail)] = (rho_star, u_star, p_star)
            fan = side & (outward > tail) & (outward < head)
            # Uvnitř vějíře kombinujeme Riemannův invariant s ξ = u ± a.
            a_fan = (2 * a + (GAMMA - 1) * (outward[fan] - direction * u)) / (GAMMA + 1)
            result[fan, 0] = rho * (a_fan / a) ** (2 / (GAMMA - 1))
            result[fan, 1] = xi[fan] - direction * a_fan
            result[fan, 2] = p * (a_fan / a) ** (2 * GAMMA / (GAMMA - 1))
    return result.reshape(x.shape + (3,))

def plot_comparison(case_number, case, x, W, output_dir):
    """Uloží tři profily v čase T: body jsou středy buněk, čára je přesné řešení."""
    import matplotlib.pyplot as plt

    fine_x = np.linspace(0, case.length, max(2001, 4 * len(x)))
    exact = exact_riemann(case, fine_x, case.final_time)
    fig, axes = plt.subplots(3, 1, sharex=True, figsize=(8, 8), layout="constrained")
    fig.suptitle(f"Příklad {case_number}   ·   t = {case.final_time:g}   ·   N = {len(x)}")
    labels = ("Hustota ρ", "Rychlost u", "Tlak p")
    for i, values in enumerate(to_primitive(W)):
        ax = axes[i]
        ax.plot(fine_x, exact[:, i], color="black", linewidth=1.4, label="Přesné řešení")
        ax.plot(x, values, ".", color="tab:blue", markersize=3.5, label="HLLC3")
        ax.set_ylabel(labels[i])
        ax.grid(alpha=0.22)
    axes[0].legend()
    axes[-1].set(xlabel="Poloha x", xlim=(0, case.length))
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    path = output_dir / f"priklad_{case_number}.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def main():
    """Bez argumentů vypočítá příklady 0 až 5 a uloží obrázky do adresáře vysledky."""

    # Parsing argumentů z příkazové řádky.
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", type=int, choices=range(len(CASES)), help="číslo příkladu (výchozí: všechny)")
    parser.add_argument("--cells", type=int, default=200, help="počet fyzických buněk (výchozí: 200)")
    parser.add_argument("--output-dir", type=Path, default=Path("vysledky"), help="adresář pro obrázky")
    args = parser.parse_args()

    # sanity check: počet buněk musí být alespoň 2, jinak by se síť nedala vytvořit.
    if args.cells < 2:
        parser.error("počet buněk musí být alespoň 2")

    # Proiteruji všechny případy, pokud nebyl zadán konkrétní. Vypočítám a vykreslím.
    cases = range(len(CASES)) if args.case is None else [args.case]
    for number in cases:
        case = CASES[number]
        x, W = solve_first_order(case, args.cells)
        print(plot_comparison(number, case, x, W, args.output_dir))


if __name__ == "__main__":
    main()
