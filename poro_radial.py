"""
Simulation RADIALE 2D : reproduction de la geometrie de Nagatsu et al. (PRL 113, 024502, 2014).
Injection de A au centre d'un disque sature de B ; precipitation A+B->C(s) ; k(c)=exp(-gamma c).
En geometrie radiale a debit impose, la vitesse decroit comme 1/r : le front RALENTIT,
la dispersion peut alimenter la bande de precipitation, et la digitation peut se developper.

Coordonnees polaires (r, theta) : annulus [r_min, R], periodicite en theta.
Equations (volumes finis) :
  V_ij dc/dt = -dtheta*[F_r(i+1/2) - F_r(i-1/2)] - dr*[F_theta(j+1/2) - F_theta(j-1/2)]
  F_r  = r_f dtheta * ( u_r c_up - D (c_{i+1}-c_i)/dr )
  F_th = dr * ( u_th c_up - D (c_{j+1}-c_j)/(r dtheta) )
  V_ij = r_i dr dtheta
Darcy polaire : u = -k grad p, div u = 0 ; u_r = u_in impose au bord interne, p=0 a R.
Reaction exacte + splitting de Strang. Adimensionne.
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from poro1d import react_exact


class RadialSim:
    def __init__(self, Nr=128, Nth=64, r_min=0.15, R=1.0, Pe=50.0, Da=50.0,
                 gamma=10.0, u_in=0.3, t_end=8.0, cfl=0.35, noise=0.05, seed=0, a_in=2.0):
        self.Nr, self.Nth = Nr, Nth
        self.r_min, self.R = r_min, R
        self.dr = (R - r_min) / Nr
        self.dth = 2 * np.pi / Nth
        self.Pe, self.Da, self.gamma = Pe, Da, gamma
        self.u_in, self.t_end, self.cfl = u_in, t_end, cfl
        self.a_in = a_in   # concentration injectee (exces stoichiometrique : a_in > b0)
        self.D = 1.0 / Pe
        rng = np.random.default_rng(seed)
        self.r = r_min + (np.arange(Nr) + 0.5) * self.dr
        self.rf = np.concatenate([[r_min], r_min + np.arange(1, Nr + 1) * self.dr])
        self.th = (np.arange(Nth) + 0.5) * self.dth
        # CI : B partout ; bruit en modes de Fourier theta (grandes longueurs d'onde)
        pert = np.zeros(Nth)
        for m in range(1, 13):
            pert += rng.standard_normal() * np.cos(m * self.th + rng.uniform(0, 2 * np.pi))
        pert = noise * pert / (np.abs(pert).max() + 1e-300)
        self.a = np.zeros((Nr, Nth))
        self.b = np.ones((Nr, Nth)) * (1.0 + pert[None, :])
        self.c = np.zeros((Nr, Nth))
        self.t = 0.0

    def solve_pressure(self, k):
        Nr, Nth, dr, dth = self.Nr, self.Nth, self.dr, self.dth
        N = Nr * Nth
        kh = 2 * k[:-1] * k[1:] / (k[:-1] + k[1:] + 1e-300)      # faces r internes
        kth = 2 * k * np.roll(k, -1, axis=1) / (k + np.roll(k, -1, axis=1) + 1e-300)  # faces theta
        Gr = kh * self.rf[1:-1][:, None] * dth / dr             # (Nr-1, Nth)
        Gth = kth * dr / (self.r[:, None] * dth)                 # (Nr, Nth)
        Gr_in = k[0] * self.r_min * dth / dr
        Gr_out = k[-1] * self.R * dth / dr
        I = np.arange(N).reshape(Nr, Nth)
        Jp = np.roll(I, -1, axis=1)
        Jm = np.roll(I, 1, axis=1)
        diag = np.zeros((Nr, Nth))
        diag += np.concatenate([Gr, np.zeros((1, Nth))]) + np.concatenate([np.zeros((1, Nth)), Gr])
        diag += Gth + np.roll(Gth, 1, axis=1)
        # face interne : flux impose (pas de Dirichlet, Gr_in jamais dans la diagonale) ;
        # le debit u_in*r_min*dth passe au second membre
        rhs = np.zeros(N)
        rhs[0:Nth] += self.u_in * self.r_min * dth
        # face externe : p=0 -> Gr_out entre dans la diagonale (Dirichlet)
        diag[-1] += Gr_out
        rows, cols, vals = [], [], []
        # couples r
        v = -Gr
        rows += [I[:-1].ravel(), I[1:].ravel()]
        cols += [I[1:].ravel(), I[:-1].ravel()]
        vals += [v.ravel(), v.ravel()]
        # couples theta : une seule paire symetrique par face (est : j -> j+1).
        # Les faces ouest sont les memes faces vues de la cellule voisine : ne pas
        # les ajouter une seconde fois (sinon extradiagonales dupliquees).
        v1 = -Gth
        rows += [I.ravel(), Jp.ravel()]
        cols += [Jp.ravel(), I.ravel()]
        vals += [v1.ravel(), v1.ravel()]
        rows.append(np.arange(N)); cols.append(np.arange(N)); vals.append(diag.ravel())
        A = sp.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                          shape=(N, N))
        p = spla.splu(A).solve(rhs).reshape(Nr, Nth)
        ur = np.empty((Nr + 1, Nth))
        ur[0] = self.u_in
        ur[1:-1] = -kh * (p[1:] - p[:-1]) / dr
        ur[-1] = -k[-1] * (0.0 - p[-1]) / dr
        uth = -(kth / self.r[:, None]) * (np.roll(p, -1, axis=1) - p) / dth
        return ur, uth

    def _transport(self, y, dt, ur, uth, y_in):
        Nr, Nth, dr, dth, D = self.Nr, self.Nth, self.dr, self.dth, self.D
        r, rf = self.r, self.rf
        V = r[:, None] * dr * dth
        # ---- flux totaux aux faces r (par unite de hauteur) ----
        Fr = np.empty((Nr + 1, Nth))
        Fr[1:-1] = np.where(ur[1:-1] >= 0, ur[1:-1], ur[1:-1]) * rf[1:-1][:, None] * dth * \
            np.where(ur[1:-1] >= 0, y[:-1], y[1:])
        Fr[1:-1] += -D * rf[1:-1][:, None] * dth / dr * (y[1:] - y[:-1])
        Fr[0] = ur[0] * self.r_min * dth * y_in          # injection imposee
        Fr[-1] = ur[-1] * self.R * dth * y[-1]           # sortie libre (gradient nul)
        # ---- flux totaux aux faces theta ----
        Fth = dr * (np.where(uth >= 0, uth * y, uth * np.roll(y, -1, axis=1))
                    - D / (r[:, None] * dth) * (np.roll(y, -1, axis=1) - y))
        ynew = y - dt * dth * (Fr[1:] - Fr[:-1]) / V - dt * dr * (Fth - np.roll(Fth, 1, axis=1)) / V
        return np.clip(ynew, 0.0, None)

    def step(self, dt):
        ur, uth = self.solve_pressure(np.exp(-self.gamma * self.c))
        half = 0.5 * dt
        a = self._transport(self.a, half, ur, uth, self.a_in)
        b = self._transport(self.b, half, ur, uth, 0.0)
        a2, b2 = react_exact(a, b, self.Da, dt)
        dc = a - a2
        self.a = self._transport(a2, half, ur, uth, self.a_in)
        self.b = self._transport(b2, half, ur, uth, 0.0)
        self.c = self.c + dc
        self.t += dt

    def front_radius(self):
        out = np.zeros(self.Nth)
        for j in range(self.Nth):
            idx = np.where(self.a[:, j] > 0.5)[0]
            out[j] = self.r[idx[-1]] if len(idx) else self.r_min
        return out

    def run(self, verbose_every=1.0):
        dt_dif = 0.45 / (self.D * (1.0 / self.dr**2 + 1.0 / (self.r_min**2 * self.dth**2)))
        last = -1e9
        while self.t < self.t_end - 1e-12:
            dt = min(self.cfl * self.dr / self.u_in, dt_dif, self.t_end - self.t)
            self.step(dt)
            if self.t - last >= verbose_every:
                last = self.t
                fr = self.front_radius()
                print(f"t={self.t:6.2f}  R_front={fr.mean():.3f}  std_theta={fr.std():.4f} "
                      f"ampl={fr.max()-fr.min():.4f}  cmax={self.c.max():.3f}")
        return self
