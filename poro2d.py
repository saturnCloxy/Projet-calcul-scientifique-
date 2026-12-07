"""
Reproduction 2D (qualitative) de Nagatsu, Ishii, Tada & De Wit, PRL 113, 024502 (2014).
Injection rectiligne de A dans un milieu 2D sature de B ; precipitation A+B->C(s) ;
le precipite reduit la permeabilite k(c)=exp(-gamma c) -> gradient de mobilite adverse
au front -> instabilite de digitation (fingering).

Darcy 2D incompressible + transport reactif (advection-diffusion-reaction).
Volumes finis, upwind, reaction exacte, splitting de Strang, pression implicite
(matrice creuse 5 points, moyenne harmonique, periodique en y, assemblage vectorise).
Adimensionne : x/L, t u0/L, a=A/A0... Parametres : Pe, Da, gamma.
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from poro1d import react_exact


class PoroSim2D:
    def __init__(self, Nx=192, Ny=96, Pe=100.0, Da=10.0, gamma=15.0,
                 t_end=1.0, cfl=0.35, noise=1e-3, seed=0, mode="flux"):
        self.Nx, self.Ny = Nx, Ny
        self.dx, self.dy = 1.0 / Nx, 1.0 / Ny
        self.Pe, self.Da, self.gamma = Pe, Da, gamma
        self.t_end, self.cfl = t_end, cfl
        rng = np.random.default_rng(seed)
        self.x = (np.arange(Nx) + 0.5) * self.dx
        self.y = (np.arange(Ny) + 0.5) * self.dy
        # CI : milieu sature de B. Amorcage de l'instabilite : quelques modes de
        # Fourier LONGUEUR D'ONDE GRANDE (un bruit blanc cellule serait tue par la
        # diffusion avant d'avoir pu croitre, cf. Tan & Homsy 1987).
        pert = np.zeros(Ny)
        for m in range(2, 9):
            pert += (rng.standard_normal() * np.cos(2 * np.pi * m * self.y + rng.uniform(0, 2 * np.pi)))
        pert /= np.abs(pert).max() + 1e-300
        self.pert = pert
        self.a = np.zeros((Nx, Ny))
        self.b = np.ones((Nx, Ny)) * (1.0 + noise * pert[None, :])
        self.c = np.zeros((Nx, Ny))
        self.t = 0.0
        self.ux_in = 1.0
        self.mode = mode  # "flux" : debit impose (experience Nagatsu) ; "dp" : pression imposee

    def solve_pressure(self, k):
        """-div(k grad p) = 0 ; p=1 entree, p=0 sortie, periodique en y.
        Rend ux (Nx+1,Ny) et uy (Nx,Ny) aux faces."""
        Nx, Ny, dx, dy = self.Nx, self.Ny, self.dx, self.dy
        N = Nx * Ny
        kx = np.empty((Nx + 1, Ny))
        kx[0] = k[0]; kx[-1] = k[-1]
        kx[1:-1] = 2 * k[:-1] * k[1:] / (k[:-1] + k[1:] + 1e-300)
        ky = 2 * k * np.roll(k, -1, axis=1) / (k + np.roll(k, -1, axis=1) + 1e-300)

        I = np.arange(N).reshape(Nx, Ny)
        rows, cols, vals = [], [], []
        diag = (kx[:-1] + kx[1:]) / dx**2 + (ky + np.roll(ky, 1, axis=1)) / dy**2
        rhs = np.zeros(N)
        # bords x.
        # mode "dp"   : p=1 entree (noeud fantome), p=0 sortie.
        # mode "flux" : vitesse u=1 imposee a l'entree (injection a debit constant,
        #               comme l'experience de Nagatsu), p=0 a la sortie. La pression
        #               d'entree s'ajuste (monte quand le milieu se colmate).
        if self.mode == "dp":
            rhs[:Ny] += kx[0] / dx**2 * 1.0
        else:  # flux impose : u_in = 1 sur toute la face d'entree
            diag[0] -= kx[0] / dx**2          # la face ouest n'est plus une inconnue Dirichlet
            rhs[:Ny] += 1.0 / dx              # kx1*(p0-p1)/dx = u_in -> rhs = u_in/dx
        # faces x internes (entre i et i+1)
        v = -kx[1:-1] / dx**2
        r, c = I[:-1].ravel(), I[1:].ravel()
        rows += [r, c]; cols += [c, r]; vals += [v.ravel(), v.ravel()]
        # faces y internes (entre j et j+1, j=0..Ny-2)
        v = -ky[:, :-1] / dy**2
        r, c = I[:, :-1].ravel(), I[:, 1:].ravel()
        rows += [r, c]; cols += [c, r]; vals += [v.ravel(), v.ravel()]
        # face y periodique (entre j=Ny-1 et j=0)
        v = -ky[:, -1] / dy**2
        r, c = I[:, -1].ravel(), I[:, 0].ravel()
        rows += [r, c]; cols += [c, r]; vals += [v.ravel(), v.ravel()]
        # diagonale
        rows.append(np.arange(N)); cols.append(np.arange(N)); vals.append(diag.ravel())
        A = sp.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                          shape=(N, N))
        p = spla.splu(A).solve(rhs).reshape(Nx, Ny)
        ux = np.empty((Nx + 1, Ny))
        ux[0] = 1.0 if self.mode == "flux" else -kx[0] * (p[0] - 1.0) / dx
        ux[1:-1] = -kx[1:-1] * (p[1:] - p[:-1]) / dx
        ux[-1] = -kx[-1] * (0.0 - p[-1]) / dx
        uy = -ky * (np.roll(p, -1, axis=1) - p) / dy
        return ux, uy

    def _transport(self, y, dt, invPe, ux, uy, y_in):
        Nx, Ny, dx, dy = self.Nx, self.Ny, self.dx, self.dy
        fx = np.empty((Nx + 1, Ny))
        fx[1:-1] = np.where(ux[1:-1] >= 0, ux[1:-1] * y[:-1], ux[1:-1] * y[1:])
        fx[0] = np.where(ux[0] > 0, ux[0] * y_in, ux[0] * y[0])
        fx[-1] = ux[-1] * y[-1]
        dfx = np.zeros((Nx + 1, Ny))
        dfx[1:-1] = -invPe * (y[1:] - y[:-1]) / dx
        fy = np.where(uy >= 0, uy * y, uy * np.roll(y, -1, axis=1))
        dfy = -invPe * (np.roll(y, -1, axis=1) - y) / dy
        ynew = y - dt * ((fx[1:] + dfx[1:]) - (fx[:-1] + dfx[:-1])) / dx \
                   - dt * (fy - np.roll(fy, 1, axis=1)) / dy \
                   - dt * (dfy - np.roll(dfy, 1, axis=1)) / dy
        return np.clip(ynew, 0.0, None)

    def step(self, dt):
        ux, uy = self.solve_pressure(np.exp(-self.gamma * self.c))
        half = 0.5 * dt
        invPe = 1.0 / self.Pe
        a = self._transport(self.a, half, invPe, ux, uy, 1.0)
        b = self._transport(self.b, half, invPe, ux, uy, 0.0)
        a2, b2 = react_exact(a, b, self.Da, dt)
        dc = a - a2
        self.a = self._transport(a2, half, invPe, ux, uy, 1.0)
        self.b = self._transport(b2, half, invPe, ux, uy, 0.0)
        self.c = self.c + dc
        self.t += dt
        self.ux_in = ux[0].mean()

    def run(self, nrec=6, verbose=False):
        recs = []
        rec_times = np.linspace(0, self.t_end, nrec + 1)[1:]
        rec_i = 0
        D = 1.0 / self.Pe
        dt_dif = 0.45 / (D * (1.0 / self.dx**2 + 1.0 / self.dy**2))
        nsteps = 0
        while self.t < self.t_end - 1e-12:
            dt = min(self.cfl * self.dx / max(self.ux_in, 1e-12), dt_dif, self.t_end - self.t)
            self.step(dt)
            nsteps += 1
            if verbose and nsteps % 50 == 0:
                print(f"  t={self.t:.3f} ux_in={self.ux_in:.3f} cmax={self.c.max():.3f}")
            if rec_i < len(rec_times) and self.t >= rec_times[rec_i] - 1e-12:
                recs.append((self.t, self.c.copy()))
                rec_i += 1
        self.nsteps = nsteps
        return recs
