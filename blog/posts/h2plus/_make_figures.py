"""Figures for the H2+ prolate-spheroidal FEM-DVR blog post.

Run from anywhere:  python blog/posts/h2plus/_make_figures.py
Writes SVG files into blog/posts/h2plus/figures/.

The discretization is a NumPy port of buildGrid() in the h2plus demo (js/numerics.js):
  eta : Gauss-Jacobi(m, m) DVR
  xi  : FEM-DVR, first element Gauss-Radau-Jacobi(0, m) (no node at xi = 1),
        remaining elements Gauss-Lobatto-Legendre, last node dropped (Dirichlet).
The file name starts with "_" so that Quarto ignores it.
"""

import pathlib
import sys

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from matplotlib.colors import LinearSegmentedColormap
from numpy.polynomial import legendre as npleg
from scipy.special import eval_legendre, roots_jacobi

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
import palette as pal  # noqa: E402

OUT = HERE / "figures"
OUT.mkdir(exist_ok=True)

E_EXACT_R2 = -1.1026342144949  # H2+ 1s sigma_g, R = 2 bohr (electronic energy)

plt.rcParams.update({
    "font.size": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.edgecolor": pal.dark_blue,
    "axes.labelcolor": pal.dark_blue,
    "xtick.color": pal.dark_blue,
    "ytick.color": pal.dark_blue,
    "text.color": pal.dark_blue,
    "svg.hashsalt": "h2plus",
})
CMAP = LinearSegmentedColormap.from_list("palette_seq", [pal.cream, pal.blue, pal.dark_blue])


def save(fig, name):
    fig.savefig(OUT / name, bbox_inches="tight", metadata={"Date": None})
    plt.close(fig)
    print("wrote", OUT / name)


# ---------------------------------------------------------------------------
# quadrature and Lagrange machinery

def gll(n):
    """n Gauss-Lobatto-Legendre points on [-1, 1], endpoints included."""
    c = np.zeros(n)
    c[-1] = 1
    inner = np.sort(npleg.legroots(npleg.legder(c)))
    x = np.concatenate([[-1.0], inner, [1.0]])
    w = 2 / (n * (n - 1) * eval_legendre(n - 1, x) ** 2)
    return x, w


def radau_jacobi(nfree, beta):
    """nfree free nodes plus a fixed node at x = +1, weight (1+x)^beta."""
    xt, wt = roots_jacobi(nfree, 1, beta)
    w = wt / (1 - xt)
    x = np.concatenate([xt, [1.0]])
    w = np.concatenate([w, [2 ** (beta + 1) / (beta + 1) - w.sum()]])
    return x, w


def bary(x):
    return np.array([1 / np.prod([x[i] - x[j] for j in range(len(x)) if j != i]) for i in range(len(x))])


def deriv_matrix(x):
    """D[k, i] = l_i'(x_k)."""
    n, lam = len(x), bary(x)
    D = np.zeros((n, n))
    for k in range(n):
        for i in range(n):
            if i != k:
                D[k, i] = (lam[i] / lam[k]) / (x[k] - x[i])
        D[k, k] = -D[k].sum()
    return D


def lagrange_matrix(x, t):
    """M[n, i] = l_i(t_n) by the barycentric formula."""
    t = np.atleast_1d(t).astype(float)
    lam = bary(x)
    d = t[:, None] - x[None, :]
    exact = np.abs(d) < 1e-14
    d[exact] = 1.0
    M = lam / d
    M /= M.sum(axis=1, keepdims=True)
    hit = exact.any(axis=1)
    M[hit] = exact[hit].astype(float)
    return M


# ---------------------------------------------------------------------------
# grid and Hamiltonian blocks (port of buildGrid in js/numerics.js)

def build_grid(ZA=1.0, ZB=1.0, R=2.0, m=0, Neta=24, p=10, hr=4.0, rmax=100.0, h1r=None):
    a = R / 2
    eta, We = roots_jacobi(Neta, m, m)
    De = deriv_matrix(eta)
    Ke = (De.T * (We * (1 - eta**2))) @ De / np.sqrt(np.outer(We, We))

    h1 = (h1r if h1r is not None else min(hr, 2.5)) / a
    hx = hr / a
    nel = max(1, int(np.floor((rmax / a - 1 - h1) / hx + 0.5)))
    xi_max = 1 + h1 + nel * hx
    Nfull = p * (nel + 1) + 1
    xiF, WF, KF = np.zeros(Nfull), np.zeros(Nfull), np.zeros((Nfull, Nfull))
    rad, glq = radau_jacobi(p, m), gll(p + 1)
    Dr, Dg = deriv_matrix(rad[0]), deriv_matrix(glq[0])
    elems = []
    for e in range(nel + 1):
        first = e == 0
        (q, wq), D = (rad, Dr) if first else (glq, Dg)
        h = h1 if first else hx
        x0 = 1.0 if first else 1 + h1 + (e - 1) * hx
        off = e * p
        xl = x0 + h * (q + 1) / 2
        qq = xl**2 - 1
        if first:
            wM = (h / 2) ** (m + 1) * wq * (xl + 1) ** m
        else:
            wM = (h / 2) * wq * qq**m
        wK = wM * qq
        xiF[off:off + p + 1] = xl
        WF[off:off + p + 1] += wM
        KF[off:off + p + 1, off:off + p + 1] += (D.T * wK) @ D * (2 / h) ** 2
        elems.append(dict(x0=x0, h=h, nodes=q, off=off, radau=first))
    Nx = Nfull - 1
    xi, Wx = xiF[:Nx], WF[:Nx]
    Ax = KF[:Nx, :Nx] / np.sqrt(np.outer(Wx, Wx)) / (2 * a * a) - (ZA + ZB) / a * np.diag(xi)
    Ae = Ke / (2 * a * a) - (ZB - ZA) / a * np.diag(eta)
    return dict(a=a, m=m, ZA=ZA, ZB=ZB, p=p, Nx=Nx, Ne=Neta, xi=xi, eta=eta, Wx=Wx, We=We,
                Ax=Ax, Ae=Ae, xi_max=xi_max, h1=h1, hx=hx, nel=nel, elems=elems,
                bounds=np.array([el["x0"] for el in elems] + [xi_max]))


def ground_state(g, sigma=-1.5):
    Nx, Ne = g["Nx"], g["Ne"]
    H = sp.kron(sp.csr_matrix(g["Ax"]), sp.identity(Ne)) + sp.kron(sp.identity(Nx), sp.csr_matrix(g["Ae"]))
    S = (g["xi"][:, None] ** 2 - g["eta"][None, :] ** 2).ravel()
    E, V = spla.eigsh(H.tocsc(), k=1, M=sp.diags(S).tocsc(), sigma=sigma, which="LM")
    c = V[:, 0].reshape(Nx, Ne)
    c /= np.sqrt(np.sum(S.reshape(Nx, Ne) * c**2))
    if c[np.unravel_index(np.abs(c).argmax(), c.shape)] < 0:
        c = -c
    return E[0], c


def xi_interp(g, X):
    """P[n, i]: value of the i-th xi basis function (unnormalized Lagrange) at X[n]."""
    X = np.asarray(X, float)
    P = np.zeros((len(X), g["Nx"]))
    e_idx = np.where(X <= 1 + g["h1"], 0,
                     np.minimum(g["nel"], 1 + np.floor((X - 1 - g["h1"]) / g["hx"]).astype(int)))
    for e, el in enumerate(g["elems"]):
        sel = np.nonzero(e_idx == e)[0]
        if len(sel) == 0:
            continue
        t = np.clip(2 * (X[sel] - el["x0"]) / el["h"] - 1, -1, 1)
        vals = lagrange_matrix(el["nodes"], t)
        cols = el["off"] + np.arange(g["p"] + 1)
        keep = cols < g["Nx"]
        P[np.ix_(sel, cols[keep])] = vals[:, keep]
    return P


def u_on_rectangle(g, c, X, Y):
    """u(xi, eta) on the tensor grid X (xi values) by Y (eta values), normalized so that
    the full psi = u e^{i m phi} / sqrt(2 pi) has unit norm."""
    Cn = c / np.sqrt(np.outer(g["Wx"], g["We"])) / g["a"] ** 1.5
    G = xi_interp(g, X) @ Cn @ lagrange_matrix(g["eta"], Y).T
    m = g["m"]
    return G * (np.maximum(X**2 - 1, 0) ** (m / 2))[:, None] * (np.maximum(1 - Y**2, 0) ** (m / 2))[None, :]


def u_scattered(g, c, X, Y):
    Cn = c / np.sqrt(np.outer(g["Wx"], g["We"])) / g["a"] ** 1.5
    G = ((xi_interp(g, X) @ Cn) * lagrange_matrix(g["eta"], Y)).sum(axis=1)
    m = g["m"]
    return G * np.maximum(X**2 - 1, 0) ** (m / 2) * np.maximum(1 - Y**2, 0) ** (m / 2)


def to_spheroidal(z, x, a):
    rA = np.hypot(z + a, x)
    rB = np.hypot(z - a, x)
    return (rA + rB) / (2 * a), np.clip((rA - rB) / (2 * a), -1, 1)


def to_cartesian(xi, eta, a):
    """(z, rho) with rho >= 0."""
    return a * xi * eta, a * np.sqrt(np.maximum((xi**2 - 1) * (1 - eta**2), 0))


def draw_nuclei(ax, a, labels=True, size=60, zorder=6):
    ax.scatter([-a, a], [0, 0], s=size, color=pal.dark_red, zorder=zorder, edgecolor="white", linewidth=0.8)
    if labels:
        ax.annotate("A", (-a, 0), xytext=(-4, 7), textcoords="offset points", ha="right",
                    color=pal.dark_red, fontweight="bold")
        ax.annotate("B", (a, 0), xytext=(4, 7), textcoords="offset points", ha="left",
                    color=pal.dark_red, fontweight="bold")


# ---------------------------------------------------------------------------
# Figure 1: the coordinates

def fig_coordinates():
    a = 1.0
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(8.2, 3.5), gridspec_kw=dict(width_ratios=[1.45, 1]))

    xis = [1.15, 1.4, 1.8, 2.4, 3.2]
    etas = [-0.9, -0.7, -0.45, -0.2, 0.0, 0.2, 0.45, 0.7, 0.9]
    t = np.linspace(-1, 1, 400)
    s = np.linspace(1, 4.2, 400)
    for x_ in xis:
        z, r = to_cartesian(x_, t, a)
        ax1.plot(z, r, color=pal.blue, lw=1)
        ax1.plot(z, -r, color=pal.blue, lw=1)
    for e_ in etas:
        z, r = to_cartesian(s, e_, a)
        ax1.plot(z, r, color=pal.green, lw=0.9, alpha=0.8)
        ax1.plot(z, -r, color=pal.green, lw=0.9, alpha=0.8)
    # the molecular axis: xi = 1 between the nuclei, eta = -1 / +1 outside
    ax1.plot([-a, a], [0, 0], color=pal.red, lw=3, solid_capstyle="butt", zorder=4)
    ax1.plot([-4.2, -a], [0, 0], color=pal.dark_blue, lw=3, solid_capstyle="butt", zorder=4)
    ax1.plot([a, 4.2], [0, 0], color=pal.dark_green, lw=3, solid_capstyle="butt", zorder=4)
    draw_nuclei(ax1, a)
    # a sample point with r_A, r_B
    P = np.array([0.9, 1.55])
    ax1.plot([-a, P[0]], [0, P[1]], color=pal.dark_red, lw=1.2, ls=(0, (4, 2)), zorder=5)
    ax1.plot([a, P[0]], [0, P[1]], color=pal.dark_red, lw=1.2, ls=(0, (4, 2)), zorder=5)
    ax1.scatter(*P, s=18, color=pal.dark_red, zorder=6)
    ax1.text(-0.25, 0.95, r"$r_A$", color=pal.dark_red, ha="right")
    ax1.text(1.07, 0.6, r"$r_B$", color=pal.dark_red, ha="left")
    ax1.text(3.25, 2.55, r"$\xi=\mathrm{const}$", color=pal.blue, ha="left", fontsize=9)
    ax1.text(-3.15, 2.55, r"$\eta=\mathrm{const}$", color=pal.green, ha="right", fontsize=9)
    ax1.set_xlim(-4.2, 4.2)
    ax1.set_ylim(-2.9, 2.9)
    ax1.set_aspect("equal")
    ax1.set_xlabel(r"$z$  (units of $a=R/2$)")
    ax1.set_ylabel(r"$x$")
    ax1.set_title("physical plane (φ = 0 and π)", fontsize=10)

    # computational domain
    ax2.add_patch(plt.Rectangle((1, -1), 3.2, 2, color=pal.cream, zorder=0))
    for x_ in xis:
        ax2.axvline(x_, color=pal.blue, lw=1)
    for e_ in etas:
        ax2.axhline(e_, color=pal.green, lw=0.9, alpha=0.8)
    ax2.plot([1, 1], [-1, 1], color=pal.red, lw=3, solid_capstyle="butt", zorder=4)
    ax2.plot([1, 4.2], [-1, -1], color=pal.dark_blue, lw=3, solid_capstyle="butt", zorder=4, clip_on=False)
    ax2.plot([1, 4.2], [1, 1], color=pal.dark_green, lw=3, solid_capstyle="butt", zorder=4, clip_on=False)
    ax2.scatter([1, 1], [-1, 1], s=60, color=pal.dark_red, zorder=6, edgecolor="white", linewidth=0.8, clip_on=False)
    ax2.annotate("A", (1, -1), xytext=(6, 7), textcoords="offset points", ha="left", va="bottom",
                 color=pal.dark_red, fontweight="bold")
    ax2.annotate("B", (1, 1), xytext=(6, -7), textcoords="offset points", ha="left", va="top",
                 color=pal.dark_red, fontweight="bold")
    xi_P, eta_P = to_spheroidal(P[0], P[1], a)
    ax2.scatter(xi_P, eta_P, s=18, color=pal.dark_red, zorder=6)
    ax2.text(1.1, 0.0, "internuclear\nsegment", color=pal.red, fontsize=8.5, va="center", rotation=90)
    ax2.text(2.6, -0.92, "axis beyond A", color=pal.dark_blue, fontsize=8.5, ha="center", va="bottom")
    ax2.text(2.6, 0.92, "axis beyond B", color=pal.dark_green, fontsize=8.5, ha="center", va="top")
    ax2.set_xlim(0.8, 4.2)
    ax2.set_ylim(-1.15, 1.15)
    ax2.set_xlabel(r"$\xi = (r_A + r_B)/R$")
    ax2.set_ylabel(r"$\eta = (r_A - r_B)/R$")
    ax2.set_title(r"computational domain $(\xi,\eta)$", fontsize=10)
    fig.tight_layout()
    save(fig, "coordinates.svg")


# ---------------------------------------------------------------------------
# Figure 2: the ground state in three views

def fig_ground_state():
    g = build_grid(R=2.0, m=0, Neta=24, p=10, hr=4.0, rmax=40.0)
    E, c = ground_state(g)
    print(f"ground state (rmax 40): E = {E:.12f}, error {E - E_EXACT_R2:.2e}")
    a = g["a"]
    psi = lambda u: u / np.sqrt(2 * np.pi)  # m = 0

    fig = plt.figure(figsize=(8.2, 6.4))
    gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.05], hspace=0.45, wspace=0.3)
    ax0 = fig.add_subplot(gs[0, :])
    ax1 = fig.add_subplot(gs[1, 0])
    ax2 = fig.add_subplot(gs[1, 1])

    # (a) physical plane
    zz = np.linspace(-4.5, 4.5, 541)
    xx = np.linspace(-2.2, 2.2, 265)
    Z, Xc = np.meshgrid(zz, xx)
    XI, ETA = to_spheroidal(Z.ravel(), Xc.ravel(), a)
    F = psi(u_scattered(g, c, XI, ETA)).reshape(Z.shape)
    vmax = F.max()
    levels = np.linspace(0, vmax, 13)
    ax0.contourf(Z, Xc, F, levels=levels, cmap=CMAP)
    ax0.contour(Z, Xc, F, levels=levels[1:-1], colors=pal.dark_blue, linewidths=0.4, alpha=0.6)
    draw_nuclei(ax0, a, size=30)
    ax0.set_aspect("equal")
    ax0.set_xlabel(r"$z$ (bohr)")
    ax0.set_ylabel(r"$x$ (bohr)")
    ax0.set_title(r"(a)  $\psi$ in the $xz$ plane", loc="left", fontsize=10)

    # (b) on the axis
    zin = np.linspace(-a, a, 201)
    zout = np.linspace(a, 4.5, 300)
    u_in = u_on_rectangle(g, c, np.array([1.0]), zin / a)[0]
    u_right = u_on_rectangle(g, c, zout / a, np.array([1.0]))[:, 0]
    u_left = u_on_rectangle(g, c, zout / a, np.array([-1.0]))[:, 0]
    ax1.plot(zin, psi(u_in), color=pal.red, lw=2.2)
    ax1.plot(zout, psi(u_right), color=pal.dark_green, lw=2.2)
    ax1.plot(-zout, psi(u_left), color=pal.dark_blue, lw=2.2)
    for zn in (-a, a):
        ax1.axvline(zn, color=pal.dark_red, lw=0.8, ls=":")
    ax1.scatter([-a, a], [psi(u_in[0]), psi(u_in[-1])], s=30, color=pal.dark_red, zorder=5,
                edgecolor="white", linewidth=0.8)
    ax1.set_xlim(-4.5, 4.5)
    ax1.set_ylim(0, None)
    ax1.set_xlabel(r"$z$ (bohr), on the axis")
    ax1.set_ylabel(r"$\psi$")
    ax1.set_title("(b)  cusps at the nuclei", loc="left", fontsize=10)

    # (c) computational domain
    X = np.linspace(1, 4.5, 351)
    Y = np.linspace(-1, 1, 201)
    U = psi(u_on_rectangle(g, c, X, Y)).T
    ax2.contourf(X, Y, U, levels=levels, cmap=CMAP)
    ax2.contour(X, Y, U, levels=levels[1:-1], colors=pal.dark_blue, linewidths=0.4, alpha=0.6)
    ax2.plot([1, 1], [-1, 1], color=pal.red, lw=3, solid_capstyle="butt", clip_on=False, zorder=4)
    ax2.plot([1, 4.5], [-1, -1], color=pal.dark_blue, lw=3, solid_capstyle="butt", clip_on=False, zorder=4)
    ax2.plot([1, 4.5], [1, 1], color=pal.dark_green, lw=3, solid_capstyle="butt", clip_on=False, zorder=4)
    ax2.scatter([1, 1], [-1, 1], s=30, color=pal.dark_red, zorder=6, edgecolor="white", linewidth=0.8, clip_on=False)
    ax2.set_xlim(1, 4.5)
    ax2.set_ylim(-1, 1)
    ax2.set_xlabel(r"$\xi$")
    ax2.set_ylabel(r"$\eta$")
    ax2.set_title(r"(c)  the same function of $(\xi,\eta)$", loc="left", fontsize=10)
    save(fig, "ground_state.svg")


# ---------------------------------------------------------------------------
# Figure 3: the grid

def fig_grid():
    g = build_grid(R=2.0, m=0, Neta=12, p=6, hr=2.0, rmax=12.0)
    a = g["a"]
    print(f"grid figure: Nx = {g['Nx']}, Ne = {g['Ne']}, xi_max = {g['xi_max']:.2f}, nel = {g['nel']}")
    XI, ETA = np.meshgrid(g["xi"], g["eta"], indexing="ij")
    n_rad = g["p"]  # Radau nodes of the first element (its last node is shared)
    first = np.zeros_like(XI, bool)
    first[:n_rad] = True

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(8.2, 3.6), gridspec_kw=dict(width_ratios=[1, 1.5]))

    # (a) computational domain, xi up to 6
    xlim = 6.2
    ax1.add_patch(plt.Rectangle((1, -1), xlim - 1, 2, color=pal.cream, zorder=0))
    for b in g["bounds"]:
        if b <= xlim:
            ax1.axvline(b, color=pal.dark_blue, lw=0.8, ls=(0, (3, 2)), alpha=0.7)
    ax1.scatter(XI[~first], ETA[~first], s=7, color=pal.dark_blue, zorder=3, lw=0)
    ax1.scatter(XI[first], ETA[first], s=7, color=pal.red, zorder=3, lw=0)
    ax1.scatter([1, 1], [-1, 1], s=40, color=pal.dark_red, zorder=6, edgecolor="white", linewidth=0.8, clip_on=False)
    ax1.set_xlim(1, xlim)
    ax1.set_ylim(-1.05, 1.05)
    ax1.set_xlabel(r"$\xi$")
    ax1.set_ylabel(r"$\eta$")
    ax1.set_title("(a)  tensor-product grid", loc="left", fontsize=10)

    # (b) physical plane
    z, r = to_cartesian(XI, ETA, a)
    for sgn in (1, -1):
        ax2.scatter(z[~first], sgn * r[~first], s=7, color=pal.dark_blue, zorder=3, lw=0)
        ax2.scatter(z[first], sgn * r[first], s=7, color=pal.red, zorder=3, lw=0)
    t = np.linspace(-1, 1, 400)
    for b in g["bounds"][1:]:
        zb, rb = to_cartesian(b, t, a)
        ax2.plot(zb, rb, color=pal.dark_blue, lw=0.8, ls=(0, (3, 2)), alpha=0.7)
        ax2.plot(zb, -rb, color=pal.dark_blue, lw=0.8, ls=(0, (3, 2)), alpha=0.7)
    draw_nuclei(ax2, a, size=40)
    ax2.set_xlim(-6.5, 6.5)
    ax2.set_ylim(-4.2, 4.2)
    ax2.set_aspect("equal")
    ax2.set_xlabel(r"$z$ (bohr)")
    ax2.set_ylabel(r"$x$ (bohr)")
    ax2.set_title("(b)  the same points in the $xz$ plane", loc="left", fontsize=10)
    fig.tight_layout()
    save(fig, "grid.svg")


# ---------------------------------------------------------------------------
# Figure 4: FEM-DVR basis functions in xi

def fig_basis():
    p, h1, h = 4, 1.5, 2.0
    rad, glq = radau_jacobi(p, 0), gll(p + 1)
    elems = [(1.0, h1, rad[0])] + [(1 + h1 + k * h, h, glq[0]) for k in range(2)]

    fig, ax = plt.subplots(figsize=(8.2, 3.3))
    for e, (x0, hh, q) in enumerate(elems):
        t = np.linspace(-1, 1, 300)
        L = lagrange_matrix(q, t)
        x = x0 + hh * (t + 1) / 2
        nodes = x0 + hh * (q + 1) / 2
        for i in range(len(q)):
            is_bridge = i == len(q) - 1 or (i == 0 and e > 0)
            if is_bridge:
                continue
            col = pal.red if e == 0 else pal.blue
            ax.plot(x, L[:, i], color=col, lw=1.4)
        ax.scatter(nodes, np.zeros_like(nodes), s=22, color=pal.red if e == 0 else pal.dark_blue,
                   zorder=5, clip_on=False)
        ax.axvline(x0, color=pal.dark_blue, lw=0.7, ls=":", alpha=0.6)
    # bridge functions across element boundaries
    for e in range(len(elems) - 1):
        (x0, hh, q), (y0, hh2, q2) = elems[e], elems[e + 1]
        t = np.linspace(-1, 1, 300)
        xl = x0 + hh * (t + 1) / 2
        xr = y0 + hh2 * (t + 1) / 2
        ax.plot(np.concatenate([xl, xr]),
                np.concatenate([lagrange_matrix(q, t)[:, -1], lagrange_matrix(q2, t)[:, 0]]),
                color=pal.dark_green, lw=2.2)
    xe = elems[-1][0] + elems[-1][1]
    ax.axvline(xe, color=pal.dark_blue, lw=0.7, ls=":", alpha=0.6)
    ax.axhline(0, color=pal.dark_blue, lw=0.6)
    ax.annotate(r"no node at $\xi=1$", xy=(1.0, 0.0), xytext=(1.25, -0.85), fontsize=9, color=pal.red,
                arrowprops=dict(arrowstyle="->", color=pal.red, lw=0.8))
    ax.text(1 + h1 / 2, 1.55, "Gauss–Radau", ha="center", color=pal.red, fontsize=9)
    ax.text(1 + h1 + h / 2, 1.55, "Gauss–Lobatto", ha="center", color=pal.dark_blue, fontsize=9)
    ax.text(1 + h1 + 1.5 * h, 1.55, "Gauss–Lobatto", ha="center", color=pal.dark_blue, fontsize=9)
    ax.text(1 + h1 + 0.05, 0.86, "bridge", color=pal.dark_green, fontsize=9, ha="left")
    ax.set_xlim(0.9, xe + 0.1)
    ax.set_ylim(-1.1, 1.7)
    ax.set_xlabel(r"$\xi$")
    ax.set_yticks([-1, 0, 1])
    fig.tight_layout()
    save(fig, "basis.svg")


# ---------------------------------------------------------------------------
# Figure 5: convergence of the ground-state energy

def fig_convergence():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(8.2, 3.3), sharey=True)
    floor = 1e-13

    orders = [6, 8, 10, 12]
    cols = [pal.blue, pal.green, pal.red, pal.dark_blue]
    nes = list(range(4, 31, 2))
    for p, col in zip(orders, cols):
        err = []
        for ne in nes:
            E, _ = ground_state(build_grid(R=2.0, m=0, Neta=ne, p=p, hr=4.0, rmax=40.0))
            err.append(max(abs(E - E_EXACT_R2), floor))
        ax1.semilogy(nes, err, "o-", color=col, ms=3.5, lw=1.4, label=f"$p={p}$")
    ax1.set_xlabel(r"$N_\eta$")
    ax1.set_ylabel(r"$|E - E_\mathrm{exact}|$ (hartree)")
    ax1.set_title(r"(a)  vs. $N_\eta$  (element size 4 bohr)", loc="left", fontsize=10)
    ax1.legend(frameon=False, fontsize=9, title=r"$\xi$ element order", title_fontsize=9)

    hrs = [2.0, 3.0, 4.0, 6.0]
    ps = list(range(3, 17))
    for hr, col in zip(hrs, cols):
        err, npts = [], []
        for p in ps:
            g = build_grid(R=2.0, m=0, Neta=28, p=p, hr=hr, rmax=40.0)
            E, _ = ground_state(g)
            err.append(max(abs(E - E_EXACT_R2), floor))
            npts.append(g["Nx"])
        ax2.semilogy(npts, err, "o-", color=col, ms=3.5, lw=1.4, label=f"{hr:g} bohr")
    ax2.set_xlabel(r"$N_\xi$ (box radius 40 bohr)")
    ax2.set_title(r"(b)  vs. $N_\xi$  ($N_\eta = 28$)", loc="left", fontsize=10)
    ax2.legend(frameon=False, fontsize=9, title="element size", title_fontsize=9)
    ax2.set_ylim(5e-14, 1)
    fig.tight_layout()
    save(fig, "convergence.svg")


if __name__ == "__main__":
    g = build_grid()
    E, _ = ground_state(g)
    print(f"demo default grid {g['Nx']} x {g['Ne']}: E = {E:.12f} (exact {E_EXACT_R2})")
    E1, _ = ground_state(build_grid(m=1), sigma=-0.6)
    print(f"m = 1: E = {E1:.10f}")
    fig_coordinates()
    fig_ground_state()
    fig_grid()
    fig_basis()
    fig_convergence()
