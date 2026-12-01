"""Úkol 2: Konečné objemy 2. řádu a Rusakovův numerický tok."""

import numpy as np

from common import (
    extrapolate_on_boundary, initialize_net_and_W, max_wave_speed,
    physical_flux, time_step, to_primitive,
)


class NonphysicalStateError(ValueError):
    """Výpočet dané varianty vytvořil stav mimo fyzikální obor Eulerových rovnic."""


def cell_slopes(W, b=0, use_limiter=True):
    """Změna (ρ, ρu, E) přes šířku buňky, včetně nul v pomocných buňkách.

    b = -1 používá pravou diferenci, b = 0 střední, b = 1 levou.
    Limiter se aplikuje na jednotlivé konzervativní složky samostatně.
    """
    
    if b not in (-1, 0, 1):
        raise ValueError("Parametr b musí být -1, 0 nebo 1.")

    # d_plus = W_j+1 - W_j, d_minus = W_j - W_j-1
    d_minus = W[1:-1] - W[:-2]
    d_plus = W[2:] - W[1:-1]
    delta = 0.5 * ((1 + b) * d_minus + (1 - b) * d_plus)

    # delta_hat
    slopes = np.zeros(W.shape, dtype=float)
    if use_limiter:
        # Nulový rozdíl nebo změna znaménka dává nulovou směrnici.
        # Podíl r tak počítáme jen tam, kde jsou oba rozdíly nenulové.
        # jinde necháme delta_hat = 0.
        monotone = ((d_minus > 0) & (d_plus > 0)) | ((d_minus < 0) & (d_plus < 0))
        r = d_minus[monotone] / d_plus[monotone]
        psi = np.minimum(2 * r / (1 + r), 2 / (1 - b + (1 + b) * r))

        # delta_hat vnitřní buňky je psi * delta, v pomocných buňkách je nula.
        interior = slopes[1:-1]
        interior[monotone] = psi * delta[monotone]
    else:
        slopes[1:-1] = delta
    return slopes


def predict_edge_states(W, slopes, tau, h):
    """Levý a pravý okraj každé buňky v čase n + ½ (obě pole včetně okrajů sítě)."""

    W_left = W - 0.5 * slopes
    W_right = W + 0.5 * slopes
    try:
        f_left = physical_flux(W_left)
        f_right = physical_flux(W_right)
    except ValueError as error:
        raise NonphysicalStateError(f"rekonstrukce: {error}") from error

    # Oba okraje jedné buňky dostanou stejný přírůstek podle bilance uvnitř buňky.
    correction = tau / (2 * h) * (f_left - f_right)
    left_half = W_left + correction
    right_half = W_right + correction
    try:
        # Ověřím, přípustnost stavů na okrajích. 
        to_primitive(left_half)
        to_primitive(right_half)
    except ValueError as error:
        raise NonphysicalStateError(f"půlkrok: {error}") from error
    
    return left_half, right_half


def rusakov_flux(W_L, W_R):
    """Tok přes stěnu, kde W_L a W_R jsou předpovězené stavy ze sousedních buněk."""

    speed = np.maximum(max_wave_speed(W_L), max_wave_speed(W_R))
    return 0.5 * (physical_flux(W_L) + physical_flux(W_R)
                  - speed[..., None] * (W_R - W_L))


def solve_second_order(case, n_cells=200, b=0, *, use_limiter=True):
    """Vrátí středy buněk a jejich konzervativní průměry v čase T.

    Při nepřípustném stavu ohlásí parametry, čas, fázi a index buňky
    (fyzické buňky mají indexy 1 až N). Režim limiteru určuje volající.
    """
    
    x, h, W = initialize_net_and_W(case, n_cells)
    time = 0.0

    while time < case.final_time:
        extrapolate_on_boundary(W)
        tau = time_step(W, h, case.final_time - time)

        # delta_hat
        slopes = cell_slopes(W, b, use_limiter)
        try:
            # W_hatL, W_hatR jsou předpovězené stavy na okrajích buněk v čase n + ½.
            left_half, right_half = predict_edge_states(W, slopes, tau, h)
            
            # H[i] sdílí pravý okraj buňky i a levý okraj buňky i+1.
            H = rusakov_flux(right_half[:-1], left_half[1:])
            W[1:-1] -= (tau / h) * (H[1:] - H[:-1])

            time += tau
            
            try:
                # Ověřím, že všechny stavy jsou přípustné.
                to_primitive(W)
            except ValueError as error:
                raise NonphysicalStateError(f"aktualizace průměrů: {error}") from error
        except NonphysicalStateError as error:
            mode = "on" if use_limiter else "off"
            raise NonphysicalStateError(f"b={b}, limiter={mode}, t={time:.9g}, {error}") from error
        
    return x, W[1:-1]
