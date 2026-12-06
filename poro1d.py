"""
Simulation 1D : ecoulement en milieu poreux + precipitation A + B -> C(s)
Modele inspire de Nagatsu et al. (2014) "Hydrodynamic fingering instability
induced by a precipitation reaction", adapte en 1D (pas d'instabilite transverse).

Formulation adimensionnee (echelles : L, u0=k0*dp/L, A0, L/u0) :
  x=x/L, t=t u0/L, a=A/A0, b=B/A0, c=C/A0, u=u/u0, k=k/k0

  da/dt + d(u a)/dx = (1/Pe) d2a/dx2 - Da a b
  db/dt + d(u b)/dx = (1/PeB) d2b/dx2 - Da a b
  dc/dt = Da a b                      (precipite immobile, pas de transport)
  u = -k dp/dx ,  k(c) = exp(-gamma c)  (Darcy + colmatage)

Nombre sans dimension :
  Pe  = u0 L / D      (advection / diffusion)
  Da  = k_r A0 L / u0 (reaction / advection)
  PeB = Pe * D_A / D_B
  gamma = alpha * A0  (intensite du colmatage)

Conditions aux limites :
  - mode "dP" : pression imposee p(0)=1, p(1)=0 -> le debit EVOLUE quand k chute.
  - mode "Q"  : debit (vitesse) impose -> en 1D incompressible u est uniforme,
                le colmatage ne change PAS l'ecoulement.
  - transport : entree gauche = Dirichlet (a=a_in si u>0), sortie = gradient nul.

Numerique : volumes finis, Euler explicite pour le transport (upwind +
diffusion centree), cinetique de reaction EXACTE (solution analytique de
dA/dt=-kAB), splitting de Strang (transport-demi, reaction, transport-demi).
"""
import numpy as np


def _thomas(a, b, c, d):
    """Solveur tridiagonal (algorithme de Thomas). a: sous-diag, b: diag, c: sur-diag."""
    n = len(d)
    cp = np.empty(n); dp = np.empty(n)
    cp[0] = c[0] / b[0]; dp[0] = d[0] / b[0]
    for i in range(1, n):
        m = b[i] - a[i] * cp[i - 1]
        cp[i] = c[i] / m
        dp[i] = (d[i] - a[i] * dp[i - 1]) / m
    x = np.empty(n)
    x[-1] = dp[-1]
    for i in range(n - 2, -1, -1):
        x[i] = dp[i] - cp[i] * x[i + 1]
    return x


def darcy_velocity(k_cell, p_left, p_right, dx):
    """Resout -d(k dp/dx)/dx = 0 (u uniforme en 1D incompressible) et rend u aux faces."""
    N = len(k_cell)
    kf = 2 * k_cell[:-1] * k_cell[1:] / (k_cell[:-1] + k_cell[1:] + 1e-300)  # moyenne harmonique
    k_in, k_out = k_cell[0], k_cell[-1]
    # equations : k_w (p_i - p_{i-1}) = k_e (p_{i+1} - p_i)
    kw = np.concatenate([[k_in], kf])          # face ouest de la cellule i
    ke = np.concatenate([kf, [k_out]])         # face est
    a = np.zeros(N); a[1:] = -kw[1:]           # sous-diagonale (a[0] inutilise)
    b = kw + ke                                # diagonale
    c = np.zeros(N); c[:-1] = -ke[:-1]         # sur-diagonale (c[-1] inutilise)
    d = np.zeros(N)
    d[0] = k_in * p_left
    d[-1] = k_out * p_right
    p = _thomas(a, b, c, d)
    u = np.empty(N + 1)
    u[0] = -k_in * (p[0] - p_left) / dx
    u[1:-1] = -kf * (p[1:] - p[:-1]) / dx
    u[-1] = -k_out * (p_right - p[-1]) / dx
    return u, p


def react_exact(a, b, k, dt):
    """Solution analytique de dA/dt = dB/dt = -k A B sur un pas dt (ordre 2).
    Conserve exactement A-B et A+B-2*(produit)."""
    s = a - b
    out_a = np.zeros_like(a); out_b = np.zeros_like(b)
    pos = s > 1e-14; neg = s < -1e-14; eq = ~(pos | neg)
    # cas a0 > b0 : A(t) = s / (1 - (b0/a0) exp(-k s t))
    ap, bp, sp = a[pos], b[pos], s[pos]
    den = 1.0 - (bp / np.maximum(ap, 1e-300)) * np.exp(-k * sp * dt)
    out_a[pos] = np.clip(sp / den, 0.0, ap)
    out_b[pos] = np.maximum(out_a[pos] - sp, 0.0)
    # cas b0 > a0 : symetrique
    an, bn, sn = a[neg], b[neg], s[neg]
    den2 = 1.0 - (an / np.maximum(bn, 1e-300)) * np.exp(k * sn * dt)
    out_b[neg] = np.clip(-sn / den2, 0.0, bn)
    out_a[neg] = np.maximum(out_b[neg] + sn, 0.0)
    # cas a0 = b0 : A = A0/(1 + k A0 t)
    ae = a[eq]
    out_a[eq] = np.where(ae > 0, ae / (1.0 + k * ae * dt), 0.0)
    out_b[eq] = out_a[eq]
    return out_a, out_b


class PoroSim:
    def __init__(self, N=300, Pe=50.0, Da=5.0, gamma=10.0, mode="dP",
                 setup="injection", t_end=2.0, cfl=0.4, D_ratio=1.0,
                 a_in=1.0, b0=1.0, p_left=1.0, u_imp=1.0):
        self.N = N; self.dx = 1.0 / N
        self.Pe = Pe; self.Da = Da; self.gamma = gamma; self.mode = mode
        self.t_end = t_end; self.cfl = cfl
        self.PeB = Pe * D_ratio      # Pe de B (D_B = D_A / D_ratio)
        self.p_left, self.u_imp = p_left, u_imp
        self.a_in, self.b0 = a_in, b0
        self.x = (np.arange(N) + 0.5) * self.dx
        if setup == "injection":
            # milieu sature de B, on injecte A a l'entree (comme Nagatsu)
            self.a = np.zeros(N); self.b = np.full(N, b0)
        else:  # "contact" : A a gauche, B a droite
            self.a = np.where(self.x < 0.5, a_in, 0.0)
            self.b = np.where(self.x > 0.5, b0, 0.0)
        self.c = np.zeros(N)
        self.t = 0.0
        self.u = None
        self.hist = []           # (t, Q_entree, c_max, position du max de c)
        self.mass_audit = []      # (t, M_A = ∫(a+c)dx - flux entrant cumule)
        self._flux_a_in = 0.0

    def _transport(self, y, dt, invPe, u, y_in):
        """Euler explicite : upwind pour l'advection, centre pour la diffusion."""
        N, dx = self.N, self.dx
        f = np.empty(N + 1)
        f[1:N] = np.where(u[1:N] >= 0, u[1:N] * y[:-1], u[1:N] * y[1:])
        # face d'entree (gauche) : Dirichlet si injection, sinon gradient nul
        f[0] = u[0] * (y_in if u[0] > 0 else y[0])
        f[N] = u[N] * y[-1]          # sortie : gradient nul (u>0 attendu)
        fd = np.zeros(N + 1)
        fd[1:N] = -invPe * (y[1:] - y[:-1]) / dx   # flux de Fick : -D dy/dx
        ynew = y - dt * np.diff(f + fd) / dx
        return np.clip(ynew, 0.0, None)

    def _velocities(self):
        if self.mode == "dP":
            k_cell = np.exp(-self.gamma * self.c)
            u, _ = darcy_velocity(k_cell, self.p_left, 0.0, self.dx)
        else:
            u = np.full(self.N + 1, self.u_imp)
        return u

    def step(self, dt):
        u = self._velocities()
        half = 0.5 * dt
        a = self._transport(self.a, half, 1.0 / self.Pe, u, self.a_in)
        b = self._transport(self.b, half, 1.0 / self.PeB, u, 0.0)
        a2, b2 = react_exact(a, b, self.Da, dt)
        dc = a - a2                       # precipite forme pendant le pas
        self.a = self._transport(a2, half, 1.0 / self.Pe, u, self.a_in)
        self.b = self._transport(b2, half, 1.0 / self.PeB, u, 0.0)
        self.c = self.c + dc
        self._flux_a_in += u[0] * self.a_in * dt
        self.t += dt
        self.u = u

    def run(self, nrec=60):
        rec_every = max(1, int(np.ceil(self.t_end / (self.cfl * self.dx) / nrec)))
        it = 0
        while self.t < self.t_end - 1e-12:
            u = self._velocities()
            umax = max(np.abs(u).max(), 1e-12)
            dt = min(self.cfl * self.dx / umax,
                     0.45 * self.dx ** 2 * min(self.Pe, self.PeB),
                     self.t_end - self.t)
            self.step(dt)
            it += 1
            if it % rec_every == 0 or self.t >= self.t_end - 1e-12:
                Q = u[0]
                imax = int(np.argmax(self.c))
                self.hist.append((self.t, Q, self.c.max(), self.x[imax]))
                M_A = np.sum(self.a + self.c) * self.dx - self._flux_a_in
                self.mass_audit.append((self.t, M_A))
            self.last_it = it
        return self


def run(**kw):
    return PoroSim(**kw).run()
