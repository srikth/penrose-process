
import numpy as np
import matplotlib.pyplot as plt


def zamo_quantities(r, a):
    """Lapse alpha, frame dragging omega, sqrt(g_phiphi) on the equator."""
    D = r**2 - 2 * r + a**2
    A = (r**2 + a**2) ** 2 - a**2 * D
    return np.sqrt(r**2 * D / A), 2 * a * r / A, np.sqrt(A) / r


def radial_potential(r, E, L, a):
    D = r**2 - 2 * r + a**2
    return (E * (r**2 + a**2) - a * L) ** 2 - D * (r**2 + (L - a * E) ** 2)


def turning_point_L(r, a, E=1.0):
    """Angular momenta L for which r is a turning point (R(r) = 0)."""
    D = r**2 - 2 * r + a**2
    S = r**2 + a**2
    qa = a**2 - D
    qb = -2 * a * E * S + 2 * a * E * D
    qc = E**2 * S**2 - D * r**2 - D * a**2 * E**2
    if abs(qa) < 1e-12:                     # r = 2 exactly: equation is linear
        return [] if abs(qb) < 1e-12 else [-qc / qb]
    disc = qb**2 - 4 * qa * qc
    if disc < 0:
        return []
    return [(-qb + np.sqrt(disc)) / (2 * qa), (-qb - np.sqrt(disc)) / (2 * qa)]


def decay_energies(r, a, L, E0=1.0):
    """Energies at infinity of the two photons, or None if no timelike orbit."""
    alpha, omega, sg = zamo_quantities(r, a)
    gamma = (E0 - omega * L) / alpha          # Lorentz factor w.r.t. the ZAMO
    if gamma < 1:
        return None
    v = np.sign(L) * np.sqrt(1 - 1 / gamma**2)
    W = omega * sg
    E_plus = 0.5 * gamma * (1 + v) * (alpha + W)
    E_minus = 0.5 * gamma * (1 - v) * (alpha - W)
    return E_plus, E_minus


def max_efficiency(a, n=600):
    """Best efficiency over turning-point radius (and both L branches)."""
    rh = 1 + np.sqrt(1 - a**2)
    best, arg = 0.0, None
    for r in np.linspace(rh + 1e-4, 2.0, n):
        for L in turning_point_L(r, a):
            out = decay_energies(r, a, L)
            if out is None or out[1] >= 0:
                continue
            eta = out[0] - 1.0
            if eta > best:
                best, arg = eta, (r, L)
    return best, arg


def christodoulou_limit(a):
    """Maximum extractable fraction of the mass: 1 - M_irr / M."""
    return 1 - np.sqrt((1 + np.sqrt(1 - a**2)) / 2)


def run_checks():
    print("Negative-energy condition: retrograde photon energy factor (alpha - W)")
    for a in (0.5, 0.9, 0.99):
        r_lo, r_hi = 1 + np.sqrt(1 - a**2) + 1e-6, 5.0
        f = lambda r: zamo_quantities(r, a)[0] - zamo_quantities(r, a)[1] * zamo_quantities(r, a)[2]
        for _ in range(80):                    # bisection for sign change
            mid = 0.5 * (r_lo + r_hi)
            if f(mid) < 0:
                r_lo = mid
            else:
                r_hi = mid
        print(f"  a={a}: sign change at r = {0.5*(r_lo+r_hi):.6f}   (ergosphere r = 2)")
    eta, arg = max_efficiency(0.99999)
    print(f"Max efficiency at a=0.99999: {100*eta:.2f}%  (limit (sqrt2-1)/2 = {100*(np.sqrt(2)-1)/2:.2f}%)")
    print(f"Christodoulou-Ruffini limit at a=1: {100*christodoulou_limit(1.0):.2f}%")


def make_plot():
    fig, ax = plt.subplots(1, 2, figsize=(12, 5))
    for a in (0.5, 0.9, 0.99):
        rh = 1 + np.sqrt(1 - a**2)
        r = np.linspace(rh + 1e-3, 4, 400)
        al, om, sg = zamo_quantities(r, a)
        ax[0].plot(r, al - om * sg, label=f"a = {a}")
    ax[0].axhline(0, color="k", lw=0.8)
    ax[0].axvline(2, color="gray", ls="--", lw=0.8, label="ergosphere r = 2")
    ax[0].set(xlabel="r / M", ylabel=r"$E_-/\varepsilon = \alpha - \omega\sqrt{g_{\phi\phi}}$",
              title="Retrograde-photon energy factor (negative inside ergosphere)")
    ax[0].legend()
    ax[0].grid(alpha=0.3)

    spins = np.concatenate([np.linspace(0.1, 0.99, 25), [0.999, 0.9999, 0.99999]])
    eta = [100 * max_efficiency(a)[0] for a in spins]
    ax[1].plot(spins, eta, "o-", ms=3, label="Penrose decay (max efficiency)")
    sp = np.linspace(0.01, 1, 200)
    ax[1].plot(sp, 100 * christodoulou_limit(sp), "--", label="Christodoulou-Ruffini limit")
    ax[1].axhline(100 * (np.sqrt(2) - 1) / 2, color="gray", ls=":", lw=0.8)
    ax[1].set(xlabel="spin a/M", ylabel="efficiency (%)",
              title="Energy extraction vs spin")
    ax[1].legend()
    ax[1].grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig("penrose_process.png", dpi=150)
    print("Saved penrose_process.png")


if __name__ == "__main__":
    run_checks()
    make_plot()
