"""Comparaison de lois de reaction : r = Da*ab (base, Nagatsu) vs r = Da*(ab - Kt)_+ (sursaturation, type BaSO4).
Resultats (Da=5, gamma=10, Pe=50, mode dP, t=2) :
  Kt=0.00 : Q=0.0831  cmax=0.353  int_c=0.190
  Kt=0.02 : Q=0.1567  cmax=0.255  int_c=0.161
  Kt=0.10 : Q=0.5252  cmax=0.072  int_c=0.064"""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from poro1d import PoroSim

class SimSeuil(PoroSim):
    """Loi de sursaturation r = Da*(a*b - Kt)_+. Reaction explicite (dt*Da*ab << 1 : stable)."""
    def __init__(self, *a, Ktilde=0.0, **kw):
        super().__init__(*a, **kw); self.Kt = Ktilde
    def step(self, dt):
        u = self._velocities(); half = 0.5*dt
        a = self._transport(self.a, half, 1/self.Pe, u, self.a_in)
        b = self._transport(self.b, half, 1/self.PeB, u, 0.0)
        r = self.Da*np.maximum(a*b - self.Kt, 0.0)
        dc = r*dt
        a2 = np.clip(a-dc, 0, None); b2 = np.clip(b-dc, 0, None)
        self.a = self._transport(a2, half, 1/self.Pe, u, self.a_in)
        self.b = self._transport(b2, half, 1/self.PeB, u, 0.0)
        self.c = self.c + dc
        self._flux_a_in += u[0]*self.a_in*dt; self.t += dt

def run_seuil(Kt):
    s = SimSeuil(N=300, Pe=50, Da=5, gamma=10, mode="dP", setup="injection", t_end=2.0, Ktilde=Kt)
    h = []
    while s.t < s.t_end - 1e-12:
        u = s._velocities(); dt = min(s.cfl*s.dx/max(np.abs(u).max(),1e-12),
                                     0.45*s.dx**2*min(s.Pe,s.PeB), s.t_end-s.t)
        s.step(dt); h.append((s.t, u[0]))
    return s, np.array(h)

if __name__ == "__main__":
    fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.6))
    for Kt, lbl in [(0.0, "r = Da·ab (base)"), (0.02, "K̃=0.02"), (0.1, "K̃=0.1")]:
        s, h = run_seuil(Kt)
        ax[0].plot(s.x, s.c, label=lbl); ax[1].plot(h[:,0], h[:,1], label=lbl)
        print("Kt=%.2f  Q_final=%.4f  cmax=%.3f  int_c=%.4f" % (Kt, h[-1,1], s.c.max(), s.c.sum()*s.dx))
    ax[0].set_xlabel("x/L"); ax[0].set_ylabel("c"); ax[0].legend(fontsize=8)
    ax[0].set_title("Effet du seuil de sursaturation (Da=5, γ=10, Δp)")
    ax[1].set_xlabel("t"); ax[1].set_ylabel("u(0,t)/u0"); ax[1].legend(fontsize=8)
    ax[1].set_title("Débit")
    fig.tight_layout(); fig.savefig("figs/fig9_reactions.png", bbox_inches="tight")
    print("fig9 regeneree")
