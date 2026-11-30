"""Úkol 1: 1D Eulerovy rovnice, konečné objemy prvního řádu a tok HLLC3.
"""

import numpy as np

from common import (
    CASES, C_CFL, GAMMA, RiemannCase, exact_riemann, extrapolate_on_boundary,
    initialize_net_and_W, physical_flux, plot_comparison, time_step,
    to_conservative, to_primitive,
)


def hllc3_flux(W_L, W_R):
    """Numerický tok HLLC3. Přijímá pár stavů nebo pole párů."""

    W_L, W_R = np.asarray(W_L), np.asarray(W_R)
    rho_L, u_L, p_L = to_primitive(W_L)
    rho_R, u_R, p_R = to_primitive(W_R)
    a_L = np.sqrt(GAMMA * p_L / rho_L)
    a_R = np.sqrt(GAMMA * p_R / rho_R)
    p_est = np.maximum(0, (p_L + p_R) / 2
                       + (u_L - u_R) * (rho_L + rho_R) * (a_L + a_R) / 8)

    # q_K je doslovný předpis ze zadání pro větev p_est > p_K.
    def q(p):
        # vektorizovaný ternární operátor
        return np.where(p_est <= p, 1, np.sqrt(1 + (GAMMA + 1) * p_est / (2 * GAMMA * p)))

    S_L = u_L - a_L * q(p_L)
    S_R = u_R + a_R * q(p_R)
    d_L = rho_L * (S_L - u_L)
    d_R = rho_R * (S_R - u_R)
    S_star = (p_R - p_L + d_L * u_L - d_R * u_R) / (d_L - d_R)
    p_LR = (p_L + p_R + d_L * (S_star - u_L) + d_R * (S_star - u_R)) / 2
    D_star = np.stack((np.zeros_like(S_star), np.ones_like(S_star), S_star), axis=-1)
    f_L, f_R = physical_flux(W_L), physical_flux(W_R)

    # Případ: S_L >= 0 nebo S_R <= 0. Vektorově vyberu správný tok podle znaménka.
    H = np.where((S_L >= 0)[..., None], f_L, f_R)

    # Případ: S_L < 0 < S_R. Vektorově vyberu správný tok podle znaménka S_star.
    middle = (S_L < 0) & (S_R > 0)
    for mask, S_K, W_K, f_K in (
        (middle & (S_star >= 0), S_L, W_L, f_L),    # Případ: S_L < 0 <= S_star
        (middle & (S_star < 0), S_R, W_R, f_R),     # Případ: S_star < 0 <= S_R
    ):
        # Vymaskováním ošetřím oba případy v jednom cyklu.
        S_K_masked = S_K[mask, None]
        S_star_masked = S_star[mask, None]
        W_K_masked = W_K[mask]
        f_K_masked = f_K[mask]
        p_LR_masked = p_LR[mask, None]
        D_star_masked = D_star[mask]

        H[mask] = (S_star_masked * (S_K_masked * W_K_masked - f_K_masked)
                   + S_K_masked * p_LR_masked * D_star_masked) / (S_K_masked - S_star_masked)
        
    return H


def solve_first_order(case, n_cells=200):
    """Vrátí středy fyzických buněk a konzervativní stavy v čase case.final_time."""

    x, h, W = initialize_net_and_W(case, n_cells)
    time = 0.0

    while time < case.final_time:
        extrapolate_on_boundary(W)
        tau = time_step(W, h, case.final_time - time)

        # HLLC3. H[i] patří stěně mezi W[i] a W[i+1].
        H = hllc3_flux(W[:-1], W[1:])

        # obecné numerické schéma v 1D: W[i]^{n+1} = W[i]^n - (tau / h) * (H[i] - H[i-1])
        W[1:-1] -= (tau / h) * (H[1:] - H[:-1])

        time += tau

    to_primitive(W[1:-1])  # sanity check i po posledním kroku.
    
    return x, W[1:-1]
