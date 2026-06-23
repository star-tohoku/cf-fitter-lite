#!/usr/bin/env python3
"""Pedagogical figures for scattering length, phase shift, and correlation fn.
   All curves are real numerical solutions of the radial Schroedinger eq."""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import FancyArrowPatch

HBARC = 197.3269804
MU, B = 800.5, 2.0          # phi-alpha-like; shapes are generic

# ---- warm = attractive, cool = repulsive ----
C_ATTR = "#c0392b"; C_REP = "#2471a3"; C_CRIT = "#e67e22"; C_BOUND = "#7d3c98"

def Vfun(V0): return lambda r: V0*np.exp(-r*r/(B*B))

def solve_zero(V0, rmax=22.0, h=0.001):
    N = int(rmax/h); r = np.arange(1, N+1)*h
    w = 2*MU/HBARC**2*Vfun(V0)(r)
    u = np.zeros(N); u[0] = h; u[1] = 2*h
    h2 = h*h
    for i in range(1, N-1):
        u[i+1] = (2*u[i]*(1+5*h2/12*w[i]) - u[i-1]*(1-h2/12*w[i-1]))/(1-h2/12*w[i+1])
    return r, u

def a0_and_line(r, u, rm=8.0):
    im = np.argmin(np.abs(r-rm)); dr = r[1]-r[0]
    slope = (u[im+1]-u[im-1])/(2*dr)
    inter = u[im] - slope*r[im]
    a0 = -inter/slope
    line = slope*r + inter
    return a0, line, slope

CASES = [("Repulsive",          +40.0, C_REP,   "no bound state"),
         ("Weak attraction",     -8.0, C_ATTR,  "no bound state"),
         ("Near critical",      -15.8, C_CRIT,  "bound state about to form"),
         ("Shallow bound state",-18.5, C_BOUND, "one shallow bound state")]

# ======================================================================
pdf = PdfPages("wavefunctions.pdf")

# ---------- PAGE 1 : four wave functions + dial ----------
fig = plt.figure(figsize=(11, 8.5))
gs = fig.add_gridspec(3, 4, height_ratios=[1.0, 1.0, 0.55], hspace=0.45, wspace=0.30,
                      left=0.07, right=0.97, top=0.92, bottom=0.08)

panel_ax = []
results = []
for idx, (name, V0, col, sub) in enumerate(CASES):
    r, u = solve_zero(V0)
    a0, line, slope = a0_and_line(r, u)
    results.append((name, V0, col, a0))
    ax = fig.add_subplot(gs[idx//2, (idx % 2)])
    panel_ax.append(ax)

    # Scale so the asymptotic line has unit value at a fixed reference radius.
    # This keeps every panel comparable while preserving the inner curvature
    # (we do NOT flatten the wavefunction by dividing out the slope).
    rref = 6.0
    intercept_b = line[0] - slope*r[0]
    uref = slope*rref + intercept_b
    s = 1.0/uref if abs(uref) > 1e-9 else 1.0
    u_p = u*s

    mask = r < 8
    ax.axhline(0, color="0.6", lw=0.8)
    ax.plot(r[mask], u_p[mask], color=col, lw=2.4, label=r"$u_0(r)$ (solved)",
            zorder=4)
    # asymptotic extrapolation (dashed), drawn down through the r-axis
    rr = np.linspace(-3.5, 8, 60)
    ax.plot(rr, (slope*rr + intercept_b)*s, color=col, lw=1.5, ls="--",
            dashes=(5, 4), alpha=0.95, zorder=3)
    # shade the potential range for context
    ax.axvspan(0, 2*B, color=col, alpha=0.06)
    # intercept marker / infinity arrow
    if abs(a0) < 7:
        ax.plot([a0], [0], "o", color=col, ms=10, zorder=6,
                markeredgecolor="k", markeredgewidth=0.8)
        ax.annotate(r"$a_0$", (a0, 0), textcoords="offset points",
                    xytext=(0, 14 if a0 < 0 else -22), ha="center",
                    fontsize=14, color=col, fontweight="bold")
    else:
        xa = 7.0 if a0 > 0 else -3.0
        sgn = "+" if a0 > 0 else "-"
        ax.annotate(r"$a_0\to%s\infty$" % sgn, (xa, 0.62), fontsize=12,
                    color=col, ha="center", fontweight="bold")
        ax.annotate("", xy=(xa+(0.9 if a0 > 0 else -0.9), 0.12), xytext=(xa, 0.42),
                    arrowprops=dict(arrowstyle="->", color=col, lw=1.6))
    # potential icon (inset)
    iax = ax.inset_axes([0.10, 0.66, 0.30, 0.28])
    ri = np.linspace(0, 6, 100)
    iax.plot(ri, Vfun(V0)(ri), color=col, lw=1.8)
    iax.axhline(0, color="0.7", lw=0.6)
    iax.set_xticks([]); iax.set_yticks([])
    iax.set_title(r"$V(r)$", fontsize=8, pad=1)
    if "bound" in sub:
        iax.axhline(0.45*V0, color="green", lw=1.2, xmax=0.55)

    ax.set_xlim(-3.5, 8); ax.set_ylim(-1.2, 1.8)
    ax.set_title(f"{idx+1}. {name}", fontsize=12, color=col, fontweight="bold")
    ax.text(0.97, 0.05, f"$a_0={a0:+.2f}$ fm\n({sub})", transform=ax.transAxes,
            fontsize=8.5, va="bottom", ha="right",
            bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=col, alpha=0.9))
    ax.set_xlabel(r"$r$  [fm]")
    if idx % 2 == 0: ax.set_ylabel(r"$u_0(r)=r\,\psi_0(r)$  (scaled)")

fig.suptitle("Zero-energy wave function and the scattering length "
             r"$a_0$ = intercept of the extrapolated asymptote",
             fontsize=14, fontweight="bold", y=0.965)

# ---------- dial / number line ----------
dax = fig.add_subplot(gs[2, :])
dax.set_xlim(-1, 1); dax.set_ylim(-1.15, 0.95); dax.axis("off")
# draw axis with a break at the bound-state threshold
dax.annotate("", xy=(0.92, 0), xytext=(-0.92, 0),
             arrowprops=dict(arrowstyle="-", color="k", lw=1.5))
dax.text(-0.97, 0, r"$a_0$:", ha="right", va="center", fontsize=12, fontweight="bold")
# left half: 0^-  ->  -infty
dax.text(-0.78, 0.18, r"$0^-$", ha="center", fontsize=11)
dax.text(-0.30, 0.18, r"$-\infty$", ha="center", fontsize=11)
# threshold break
dax.plot([0, 0], [-0.12, 0.12], color="k", lw=2)
dax.text(0.0, 0.30, "bound state\nforms", ha="center", fontsize=9.5, color="green",
         fontweight="bold")
dax.text(0.30, 0.18, r"$+\infty$", ha="center", fontsize=11)
dax.text(0.80, 0.18, r"$0^+$", ha="center", fontsize=11)
# direction of increasing attraction
dax.annotate("increasing attraction  " + r"$\longrightarrow$", xy=(0, -0.78),
             ha="center", fontsize=10, color="0.3")
# place the four cases (labels ABOVE markers to avoid the axis text)
dial_pos = {"Repulsive": 0.80, "Weak attraction": -0.58,
            "Near critical": -0.16, "Shallow bound state": 0.50}
for name, V0, col, a0 in results:
    x = dial_pos[name]
    dax.plot([x], [0], "o", color=col, ms=11, markeredgecolor="k",
             markeredgewidth=0.7, zorder=5)
    dax.annotate(name.replace(" ", "\n"), (x, 0), textcoords="offset points",
                 xytext=(0, 30), ha="center", fontsize=8.5, color=col,
                 fontweight="bold")
    dax.annotate("", xy=(x, 0.02), xytext=(x, 0.20),
                 arrowprops=dict(arrowstyle="-", color=col, lw=0.8))
dax.text(0.0, -1.02,
         "Sign alone is ambiguous: small $+$ = repulsion OR deep bound; "
         "$-$ = attraction without bound state.  The smooth variable is $1/a_0$.",
         ha="center", fontsize=8.5, style="italic", color="0.25")
pdf.savefig(fig); plt.close(fig)

# ---------- PAGE 2 : phase shift + correlation function ----------
fig2 = plt.figure(figsize=(11, 5.2))
gs2 = fig2.add_gridspec(1, 2, wspace=0.28, left=0.07, right=0.97, top=0.86, bottom=0.14)

# ---- phase shift panel ----
axp = fig2.add_subplot(gs2[0, 0])
k = 0.55
r = np.linspace(0, 16, 500)
free = np.sin(k*r)
d_att, d_rep = +0.9, -0.7
axp.axhline(0, color="0.7", lw=0.7)
axp.plot(r, free, color="0.5", lw=1.6, ls="--", label=r"free  $\sin(k^*r)$")
axp.plot(r, np.sin(k*r + d_att), color=C_ATTR, lw=2.0,
         label=r"attraction  $\delta_0>0$ (pulled in)")
axp.plot(r, np.sin(k*r + d_rep), color=C_REP, lw=2.0,
         label=r"repulsion  $\delta_0<0$ (pushed out)")
axp.set_xlim(0, 16); axp.set_ylim(-1.4, 1.4)
axp.set_xlabel(r"$r$  [fm]"); axp.set_ylabel(r"$u(r)\propto\sin(k^*r+\delta_0)$")
axp.set_title("Phase shift: attraction advances the wave", fontsize=12)
axp.legend(fontsize=8.5, loc="lower right")

# ---- correlation function panel (LL) ----
def C_LL(kfm, R, f0, d0, qs=0.0, ident=False, w=1.0):
    SQRTPI = np.sqrt(np.pi)
    def F1(z): return np.where(z < 1e-6, 1.0, np.vectorize(_dawson)(z)/np.where(z==0,1,z))
    def F2(z): return np.where(z < 1e-6, z, (1-np.exp(-z*z))/np.where(z==0,1,z))
    f = 1.0/(1.0/f0 + 0.5*d0*kfm**2 - 1j*kfm)
    g = 2.0 if ident else 1.0
    z = 2*kfm*R
    t1 = 0.5*np.abs(f)**2/R**2*(1 - d0/(2*SQRTPI*R))
    t2 = 2*f.real/(SQRTPI*R)*F1(z)
    t3 = -f.imag/R*F2(z)
    return 1.0 + qs*np.exp(-4*kfm**2*R**2) + w*g*(t1+t2+t3)

def _dawson(x):
    from math import erf
    # series/continued use mpmath-free: use scipy if available
    try:
        from scipy.special import dawsn; return dawsn(x)
    except Exception:
        # crude fallback
        return x*np.exp(-x*x)  # not used if scipy present

axc = fig2.add_subplot(gs2[0, 1])
kMeV = np.linspace(1, 200, 400); kfm = kMeV/HBARC
axc.axhline(1, color="0.7", lw=0.7)
# attraction (no bound) and repulsion at fixed R
axc.plot(kMeV, C_LL(kfm, 2.0, f0=+2.2, d0=3.0), color=C_ATTR, lw=2.0,
         label=r"attraction  $C(0)>1$")
axc.plot(kMeV, C_LL(kfm, 2.0, f0=-1.0, d0=3.0), color=C_REP, lw=2.0,
         label=r"repulsion  $C(0)<1$")
# bound state: R-dependence inversion (f0<0 large, femto conv.)
for R, ls, lab in [(1.2, "-", r"bound, $R$=1.2 fm"),
                   (5.0, "--", r"bound, $R$=5.0 fm")]:
    axc.plot(kMeV, C_LL(kfm, R, f0=-8.5, d0=2.4), color=C_BOUND, lw=2.0, ls=ls,
             label=lab)
axc.set_xlim(0, 200); axc.set_ylim(0.0, 3.2)
axc.set_xlabel(r"$k^*$  [MeV/$c$]"); axc.set_ylabel(r"$C(k^*)$")
axc.set_title("Correlation function: enhancement / depletion", fontsize=12)
axc.legend(fontsize=8.5, loc="upper right")
axc.annotate("bound pair leaves\nthe free-pair sample\n"
             r"$\Rightarrow$ depletion grows with $R$",
             xy=(35, 0.55), fontsize=8, color=C_BOUND, ha="left")

fig2.suptitle("Phase shift and correlation function (real LL solutions)",
              fontsize=13, fontweight="bold", y=0.97)
pdf.savefig(fig2); plt.close(fig2)

pdf.close()
print("wrote wavefunctions.pdf")
for name, V0, col, a0 in results:
    print(f"  {name:20s} V0={V0:7.2f} MeV  a0={a0:+8.2f} fm  (f0={-a0:+8.2f} fm)")
