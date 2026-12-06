"""Etude parametrique complete + figures. Execute reellement (resultats calcules)."""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from poro1d import run

plt.rcParams.update({"font.size": 10, "figure.dpi": 110,
                     "axes.grid": True, "grid.alpha": 0.3})
OUT = "/workspace/figs"
import os; os.makedirs(OUT, exist_ok=True)

def snapshots(s, times, attr):
    """re-run et capture profils aux instants demandes"""
    return None

# ---------- FIG 1 : cas de base, mode pression imposee ----------
s = run(N=400, Pe=50, Da=5, gamma=10, mode="dP", setup="injection", t_end=2.0)
fig, ax = plt.subplots(1, 3, figsize=(13, 3.6))
# re-runs pour snapshots propres
for t_snap, lbl in [(0.2, "t=0.2"), (0.5, "t=0.5"), (1.0, "t=1.0"), (2.0, "t=2.0")]:
    ss = run(N=400, Pe=50, Da=5, gamma=10, mode="dP", setup="injection", t_end=t_snap)
    ax[0].plot(ss.x, ss.a, label=lbl)
    ax[1].plot(ss.x, ss.b, label=lbl)
    ax[2].plot(ss.x, ss.c, label=lbl)
ax[0].set_title("Reactif injecté $a(x)$"); ax[1].set_title("Reactif resident $b(x)$")
ax[2].set_title("Précipité $c(x)$")
for a_ in ax: a_.set_xlabel("$x/L$"); a_.legend(fontsize=8)
fig.suptitle("Cas de base : mode Δp, Pe=50, Da=5, γ=10 — profils à différents instants", y=1.02)
fig.tight_layout(); fig.savefig(f"{OUT}/fig1_base_dP.png", bbox_inches="tight"); plt.close(fig)

fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.6))
h = np.array(s.hist)
ax[0].plot(h[:,0], h[:,1], 'b-')
ax[0].set_xlabel("t (adim.)"); ax[0].set_ylabel("Débit d'entrée $u(0,t)/u_0$")
ax[0].set_title("Chute de débit par colmatage (mode Δp)")
ax[1].semilogy(h[:,0], h[:,3], 'r-')
ax[1].set_xlabel("t"); ax[1].set_ylabel("$x$ du max de $c$")
ax[1].set_title("Position du front de précipitation")
fig.tight_layout(); fig.savefig(f"{OUT}/fig2_debit_colmatage.png", bbox_inches="tight"); plt.close(fig)
print("Base dP : Q(2.0)=%.4f  cmax=%.3f  ∫c=%.3f" % (s.hist[-1][1], s.c.max(), s.c.sum()*s.dx))

# ---------- FIG 3 : dP vs Q ----------
sQ = run(N=400, Pe=50, Da=5, gamma=10, mode="Q", setup="injection", t_end=2.0)
fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.6))
ax[0].plot(s.x, s.c, label="Δp imposé")
ax[0].plot(sQ.x, sQ.c, '--', label="débit imposé")
ax[0].set_xlabel("$x/L$"); ax[0].set_ylabel("$c$"); ax[0].legend()
ax[0].set_title("Précipité final : Δp vs débit imposé")
hQ = np.array(sQ.hist)
ax[1].plot(h[:,0], h[:,1], label="Δp : $u(0,t)$")
ax[1].plot(hQ[:,0], hQ[:,1], '--', label="Q : $u$ constant")
ax[1].set_xlabel("t"); ax[1].legend(); ax[1].set_title("Vitesse d'écoulement")
fig.tight_layout(); fig.savefig(f"{OUT}/fig3_dP_vs_Q.png", bbox_inches="tight"); plt.close(fig)
print("Mode Q : cmax=%.3f ∫c=%.3f (vs dP: %.3f / %.3f)" %
      (sQ.c.max(), sQ.c.sum()*sQ.dx, s.c.max(), s.c.sum()*s.dx))

# ---------- FIG 4 : sweep gamma ----------
fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.6))
for g in [0.0, 2.0, 5.0, 10.0, 30.0]:
    sg = run(N=300, Pe=50, Da=5, gamma=g, mode="dP", setup="injection", t_end=2.0)
    ax[0].plot(sg.x, sg.c, label=f"γ={g:g}")
    hg = np.array(sg.hist)
    ax[1].plot(hg[:,0], hg[:,1], label=f"γ={g:g}")
    print("gamma=%5.1f  Q_final=%.4f  cmax=%.3f  int c=%.3f" % (g, sg.hist[-1][1], sg.c.max(), sg.c.sum()*sg.dx))
ax[0].set_xlabel("$x/L$"); ax[0].set_ylabel("$c$"); ax[0].legend(fontsize=8)
ax[0].set_title("Précipité final, balayage de γ (mode Δp)")
ax[1].set_xlabel("t"); ax[1].set_ylabel("$u(0,t)$"); ax[1].legend(fontsize=8)
ax[1].set_title("Évolution du débit")
fig.tight_layout(); fig.savefig(f"{OUT}/fig4_gamma.png", bbox_inches="tight"); plt.close(fig)

# ---------- FIG 5 : sweep Da ----------
fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.6))
for Da in [0.5, 2.0, 5.0, 20.0]:
    sd = run(N=300, Pe=50, Da=Da, gamma=10, mode="dP", setup="injection", t_end=2.0)
    ax[0].plot(sd.x, sd.c, label=f"Da={Da:g}")
    hd = np.array(sd.hist)
    ax[1].plot(hd[:,0], hd[:,1], label=f"Da={Da:g}")
    print("Da=%5.1f  Q_final=%.4f  cmax=%.3f  x_max_c=%.3f" % (Da, sd.hist[-1][1], sd.c.max(), sd.x[np.argmax(sd.c)]))
ax[0].set_xlabel("$x/L$"); ax[0].set_ylabel("$c$"); ax[0].legend(fontsize=8)
ax[0].set_title("Précipité final, balayage de Da")
ax[1].set_xlabel("t"); ax[1].set_ylabel("$u(0,t)$"); ax[1].legend(fontsize=8)
ax[1].set_title("Débit")
fig.tight_layout(); fig.savefig(f"{OUT}/fig5_Da.png", bbox_inches="tight"); plt.close(fig)

# ---------- FIG 6 : sweep Pe ----------
fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.6))
for Pe in [5.0, 50.0, 500.0]:
    sp = run(N=300, Pe=Pe, Da=5, gamma=10, mode="dP", setup="injection", t_end=2.0)
    ax[0].plot(sp.x, sp.c, label=f"Pe={Pe:g}")
    hp = np.array(sp.hist)
    ax[1].plot(hp[:,0], hp[:,1], label=f"Pe={Pe:g}")
    print("Pe=%6.1f  Q_final=%.4f  cmax=%.3f" % (Pe, sp.hist[-1][1], sp.c.max()))
ax[0].set_xlabel("$x/L$"); ax[0].set_ylabel("$c$"); ax[0].legend(fontsize=8)
ax[0].set_title("Précipité final, balayage de Pe")
ax[1].set_xlabel("t"); ax[1].set_ylabel("$u(0,t)$"); ax[1].legend(fontsize=8)
ax[1].set_title("Débit")
fig.tight_layout(); fig.savefig(f"{OUT}/fig6_Pe.png", bbox_inches="tight"); plt.close(fig)

# ---------- FIG 7 : D_B != D_A ----------
fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.6))
for Dr in [0.1, 1.0, 10.0]:
    sr = run(N=300, Pe=50, Da=5, gamma=10, mode="dP", setup="injection", t_end=2.0, D_ratio=Dr)
    ax[0].plot(sr.x, sr.c, label=f"$D_A/D_B$={Dr:g}")
    print("D_ratio=%4.1f  Q_final=%.4f  cmax=%.3f  x_max=%.3f" %
          (Dr, sr.hist[-1][1], sr.c.max(), sr.x[np.argmax(sr.c)]))
ax[0].set_xlabel("$x/L$"); ax[0].set_ylabel("$c$"); ax[0].legend(fontsize=8)
ax[0].set_title("Effet de rapports de diffusion distincts")
# comparaison profil a et b quand D differents
sr1 = run(N=300, Pe=50, Da=5, gamma=10, mode="dP", setup="injection", t_end=1.0, D_ratio=0.1)
ax[1].plot(sr1.x, sr1.a, label="$a$ ($D_A$ grand)")
ax[1].plot(sr1.x, sr1.b, '--', label="$b$ ($D_B$ petit)")
ax[1].plot(sr1.x, sr1.c, 'k:', label="$c$")
ax[1].legend(fontsize=8); ax[1].set_xlabel("$x/L$")
ax[1].set_title("$D_A/D_B=10$ : b diffuse peu, c est piégé")
fig.tight_layout(); fig.savefig(f"{OUT}/fig7_Dratio.png", bbox_inches="tight"); plt.close(fig)

# ---------- FIG 8 : convergence numerique ----------
# reference fine vs grilles plus grossieres (comparaison du profil final de c, L1)
ref = run(N=1200, Pe=50, Da=5, gamma=10, mode="dP", setup="injection", t_end=2.0)
err_list, dx_list = [], []
for N in [75, 150, 300, 600]:
    sc = run(N=N, Pe=50, Da=5, gamma=10, mode="dP", setup="injection", t_end=2.0)
    cref = ref.c.reshape(N, -1).mean(axis=1)  # moyenne sur blocs pour comparer
    err = np.abs(sc.c - cref).sum() * sc.dx   # norme L1 discrete
    err_list.append(err); dx_list.append(1.0/N)
    print("N=%4d  L1(c)=%.5f" % (N, err))
fig, ax = plt.subplots(figsize=(4.8, 3.6))
ax.loglog(dx_list, err_list, 'o-', label="erreur L1 sur $c$")
ax.loglog(dx_list, [e*(dx_list[0]/dx_list[-1]) for e, dx in zip([err_list[-1]]*len(dx_list), dx_list)], ':', label=None)
p = np.polyfit(np.log(dx_list), np.log(err_list), 1)[0]
ax.loglog(dx_list, [err_list[-1]*(d/dx_list[-1])**1 for d in dx_list], 'k:', label=f"pente {p:.2f}")
ax.set_xlabel("Δx"); ax.set_ylabel("erreur L1 vs N=1200"); ax.legend(fontsize=8)
ax.set_title("Convergence en espace (ordre ~%.2f)" % p)
fig.tight_layout(); fig.savefig(f"{OUT}/fig8_convergence.png", bbox_inches="tight"); plt.close(fig)
print("Ordre de convergence observe : %.2f" % p)
print("TOUTES LES FIGURES DANS", OUT)
