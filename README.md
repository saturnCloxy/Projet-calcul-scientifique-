# Projet calcul scientifique — Précipitation chimique et écoulement de Darcy en milieu poreux 1D

**M1 Mécanique des Fluides** — simulation du couplage Darcy – transport réactif – colmatage,
inspirée de Nagatsu et al. (2014), *Hydrodynamic fingering instability induced by a precipitation reaction*, Phys. Rev. E 90, 013018, **adaptée en 1D**.

## Contenu

| Fichier | Description |
|---|---|
| `projet_1D_precipitation.ipynb` | **Notebook principal** (mini-rapport : modèle, méthode, validation, résultats, interprétation) — exécuté, toutes les sorties incluses |
| `compte_rendu.md` | Compte rendu scientifique en français, prêt à copier dans Google Docs (inclut questions pour le professeur + résumé oral de 2 min) |
| `poro1d.py` | Module de simulation (NumPy pur) : volumes finis, upwind, réaction exacte (splitting de Strang), Darcy tridiagonal (Thomas), mode Δp ou débit imposé |
| `experiments.py` | Étude paramétrique complète (γ, Da, Pe, D_A/D_B, convergence) → régénère toutes les figures |
| `figs/` | 8 figures légendées |

## Modèle

Injection de A dans un milieu poreux saturé par B ; réaction A + B → C(s) (ordre 2) ;
précipité **immobile** ; perméabilité $k(c)=k_0 e^{-\gamma c}$ (colmatage) ; loi de Darcy.
Adimensionné, le problème dépend de 4 paramètres : **Pe**, **Da**, **Pe_B = Pe·D_A/D_B**, **γ**.

## Résultat central

À **différence de pression imposée**, le colmatage au front de mélange fait chuter le débit
(u₀ → 0,085) et ralentit l'écoulement : le temps de séjour augmente, la précipitation
s'amplifie (rétroaction positive). À **débit imposé**, u est uniforme en 1D incompressible et
le couplage est invisible : 40 % de précipité en moins. La digitation de Nagatsu exige la 2D ;
la 1D en est le prérequis quantitatif.

## Validation (mesurée)

- transport pur vs solution analytique erfc : erreur L¹ relative **0,3 %** ;
- conservation de la matière : résidu ≤ **1,4×10⁻⁴** ;
- convergence en espace : ordre **≈ 1,2** (upwind).

## Reproduire

```bash
pip install numpy scipy matplotlib nbformat nbclient
jupyter notebook projet_1D_precipitation.ipynb   # ou exécuter experiments.py (~1 min)
```

## Limites (extrait)

Loi de colmatage exponentielle empirique ; diffusivité constante (pas de dispersivité ∝ u) ;
pas de seuil de sursaturation dans le cas de base (voir §7 du notebook pour l'adaptation BaSO₄) ;
précipité strictement immobile ; porosité constante. Liste complète : §9 du notebook, §8 du compte rendu.
