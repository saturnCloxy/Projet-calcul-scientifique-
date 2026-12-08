# FICHIER DE PASSATION — Projet "Milieux poreux 1D : précipitation et colmatage"
**À lire intégralement avant toute modification. Destiné à un assistant IA ou un repreneur humain.**
Dernière mise à jour : voir l'historique Git du dépôt `saturnCloxy/Projet-calcul-scientifique-`.

---

## 0. RÈGLES NON NÉGOCIABLES POUR LE REPRENEUR

1. **Ne jamais inventer de résultat numérique.** Tout chiffre dans un texte doit venir d'une exécution
   réelle du code. Distinguer explicitement "résultat calculé" et "attendu/prédit".
2. **Le projet principal est en 1D** (exigence du professeur). Les extensions 2D sont des bonus.
3. **Ne pas prétendre reproduire le fingering de Nagatsu avec le modèle actuel** : c'est impossible
   en 1D (incompressibilité) et non obtenu en 2D avec précipité immobile (voir §6 — cause identifiée).
4. Ne pas réécrire le code existant : il est validé. Étendre, ne pas casser.
5. Les unités : tout est **adimensionné** (voir §2). Ne jamais mélanger avec des grandeurs dimensionnelles.

---

## 1. CONTEXTE ET OBJECTIF

Étudiant M1 mécanique des fluides. Projet de calcul scientifique : écoulement en milieu poreux couplé
à une réaction de précipitation, inspiré de :
> Nagatsu, Ishii, Tada & De Wit, *Hydrodynamic fingering instability induced by a precipitation
> reaction*, **Phys. Rev. Lett. 113, 024502 (2014)** [PRL, pas PRE — expérience en cellule de
> Hele-Shaw radiale + simulations maison NON PUBLIÉES : aucun code public n'existe].

Problématique retenue (1D) : on injecte A dans un milieu saturé par B ; A+B→C(s) immobile ;
C réduit la perméabilité k = k₀e^(−γc) (loi de l'article) ; l'écoulement obéit à Darcy.
**Où, à quelle vitesse et avec quelle rétroaction sur l'écoulement se forme la zone colmatée,
selon que l'on impose une pression ou un débit ?**

Référence bibliographique utile pour la suite (identifiée, non exploitée) :
Sabet et al., *Water Resources Research* (2020) — modélise des précipités transportés + déposés.

---

## 2. LE MODÈLE (validé, ne pas modifier)

Adimensionné : x/L, t·u₀/L, a=A/A₀, b=B/A₀, c=C/A₀, u/u₀, k/k₀.
Quatre paramètres : **Pe = u₀L/D_A**, **Da = k_rA₀L/u₀**, **Pe_B = Pe·D_A/D_B**, **γ = αA₀**.

Équations :
- ∂ₜa + ∂ₓ(ua) = (1/Pe)∂ₓ²a − Da·ab
- ∂ₜb + ∂ₓ(ub) = (1/Pe_B)∂ₓ²b − Da·ab
- ∂ₜc = Da·ab  (C immobile : ni advection ni diffusion — hypothèse clé)
- u = −k(c)∂ₓp, k(c) = e^(−γc), ∂ₓu = 0 (incompressible)
- Conservation par la réaction : a−c et b−c conservés (stœchiométrie 1:1:1).

Deux modes hydrauliques : **"dP"** (p(0)=1, p(1)=0 → le débit évolue avec le colmatage) et
**"Q"** (débit imposé → u uniforme, couplage invisible en dynamique).

---

## 3. LE CODE (structure du dépôt)

| Fichier | Rôle | État |
|---|---|---|
| `poro1d.py` | CŒUR du projet : simulateur 1D (~180 lignes, NumPy pur) | **validé, figé** |
| `experiments.py` | Étude paramétrique 1D + figures 1–8 | **validé, figé** |
| `reactions_seuil.py` | Comparaison de lois de réaction (seuil de sursaturation, type BaSO₄) → fig. 9 | **validé, figé** |
| `poro2d.py` | Extension 2D cartésienne (débit ou Δp) | validé (4 tests), dynamique non concluante |
| `poro_radial.py` | Extension 2D radiale polaire (géométrie de l'expérience) | validé exactement, dynamique non concluante |
| `projet_1D_precipitation.ipynb` | Notebook pédagogique exécuté (mini-rapport) | **livrable principal** |
| `RAPPORT_FINAL.md` / `Rapport_final_projet_1D.docx` | Rapport complet (docx = à rendre) | **livrable principal** |
| `compte_rendu.md` | Version antérieure du rapport | archivé |
| `figs/fig1..fig13` | 13 figures légendées | générées par le code |

### 3.1 Méthode numérique de `poro1d.py` (à conserver telle quelle)
- Volumes finis ; advection **upwind** (ordre 1, positif) ; diffusion centrée ; Euler explicite.
- Contraintes de pas vérifiées à chaque itération : CFL = uΔt/Δx ≤ 0,4 et DΔt/Δx² ≤ 0,45.
- **Réaction résolue EXACTEMENT** (solution analytique de Ȧ=−k_rAB, 3 cas selon signe de a−b),
  insérée par **splitting de Strang** (transport Δt/2 → réaction → transport Δt/2).
  → aucune contrainte de stabilité dépendant de Da.
- Darcy en mode Δp : système **tridiagonal** (algorithme de Thomas, O(N)), k aux faces par
  **moyenne harmonique** (résistances en série — une moyenne arithmétique serait fausse).

### 3.2 API rapide
```python
from poro1d import run
s = run(N=300, Pe=50, Da=5, gamma=10, mode="dP", setup="injection", t_end=2.0)
# s.a, s.b, s.c : profils ; s.hist : [(t, Q, cmax, x_cmax), ...] ; s.mass_audit : conservation
from poro2d import PoroSim2D      # PoroSim2D(Nx, Ny, Pe, Da, gamma, mode="flux"|"dp", noise, seed)
from poro_radial import RadialSim # RadialSim(Nr, Nth, r_min=0.15, R=1, Pe, Da, gamma, u_in, a_in=2.0)
```

---

## 4. RÉSULTATS ACQUIS (tous calculés — reproductibles en ~1 min via `experiments.py`)

Cas de base (Pe=50, Da=5, γ=10, mode dP, t=2) : **Q chute de 1,0 à 0,085** (÷12), c_max≈0,35.

**Résultat central du projet — Δp vs débit imposé :**
| mode | c_max | ∫c dx |
|---|---|---|
| Δp imposé | 0,350 | **0,189** |
| débit imposé | 0,140 | 0,118 |
→ À Δp, le colmatage ralentit l'écoulement → temps de séjour ↑ → +60 % de précipité (rétroaction +).

Balayages (mode dP, t=2) :
- γ = 0/2/5/10/30 → Q = 0,997/0,765/0,443/0,083/**0,000** ; ∫c = 0,119/0,132/0,161/**0,190**/0,117
  (subtilité : γ=30 bloque tout et PRIVE le système de réactif → ∫c redescend).
- Da = 0,5/2/5/20 → position du max de c : 0,94/0,67/0,43/0,13 (grand Da = front mince près de l'entrée).
- Pe = 5/50/500 → c_max = 0,647/0,353/0,066 (grand Pe = peu de mélange = peu de précipité ;
  ATTENTION Da ∝ 1/u₀ si Pe varie via u₀).
- D_A/D_B = 10/1/0,1 → bouchon à l'entrée / front à 0,43 / front à 0,68 (trace 1D du paramètre R_D
  de Nagatsu qui contrôle le sens de déstabilisation en 2D).
- Seuil de sursaturation (type BaSO₄, `reactions_seuil.py`) : K̃=0/0,02/0,1 → Q=0,083/0,157/0,525 :
  le seuil atténue fortement le colmatage — la loi cinétique n'est pas un détail.

Validations (à citer telles quelles) :
1. transport pur vs ½erfc((x−t)/√(4Dt)) : **erreur L¹ relative 0,3 %** ;
2. conservation : |∫(a+c)dx − ∫u·a_in dt| ≤ **1,4×10⁻⁴** ;
3. convergence : erreurs L¹ = 0,030/0,016/0,0074/0,0026 pour N=75/150/300/600 → **ordre ≈ 1,2**.

Historique de développement (à raconter à l'oral) : deux bugs corrigés pendant le développement
(signe du flux diffusif → anti-diffusion explosive ; indexation du solveur de Thomas) — **détectés
par les validations**, jamais par chance. C'est l'argument "mes tests fonctionnent".

---

## 5. LIMITE FONDAMENTALE À CONNAÎTRE (question piège du jury)

En 1D incompressible, ∂u/∂x = 0 impose u **uniforme dans l'espace** à chaque instant : aucune
direction transverse, aucune déviation possible → **la digitation de Nagatsu est impossible en 1D**.
Le 1D mesure la dynamique du front, la rétroaction colmatage–temps de séjour (visible SEULEMENT en
mode Δp) et les régimes (Da, Pe, γ, D_A/D_B, K̃). Le 1D est le **prérequis quantitatif** de la 2D.

---

## 6. ÉTAT DES EXTENSIONS 2D (bonus) — LIRE AVANT DE CONTINUER

**poro2d.py** (cartésien, flux ou Δp) : solveur validé (uniforme, bipartite, contournement d'un
bouchon, test linéaire d'instabilité : bande à bord amont ondulé → **u=1,34 dans les protubérances
vs 0,74 dans les creux** : le mécanisme de rétroaction positive de Nagatsu EST présent et quantifié).
MAIS les simulations dynamiques restent stables, cause identifiée :
- grand Pe → B lessivé vers la sortie (<5 % converti), dépôt faible, gradient de mobilité FAVORABLE ;
- petit Pe → dépôt étalé partout, gradient favorable également.

**poro_radial.py** (polaire, géométrie de l'expérience) : validé EXACTEMENT (u=u_in·r_min/r à 10⁻¹⁴ ;
bande colmatée = valeurs analytiques des résistances en série). Dynamique :
- a₀=b₀ → zone de réaction **stationnaire** près de l'injection (back-diffusion de B équilibre
  l'arrivée advective de A — résultat classique des zones de mélange) ;
- a₀=2b₀ (excès, paramètre `a_in`) → le front avance mais le dépôt décroît vers l'avant → mobilité
  croissante le long de l'écoulement → gradient FAVORABLE → stable, pas de doigts.

**DIAGNOSTIC SCIENTIFIQUE CONCLUANT** : le régime de Nagatsu exige que le dépôt soit CONCENTRÉ À
L'INTERFACE MOBILE (creux de mobilité adverse local). Avec un précipité strictement immobile, le
dépôt forme un sillage décroissant (gradient favorable) — structurellement stable. Dans
l'expérience, le précipité est **transporté par l'écoulement sous forme de particules avant de se
déposer** (cf. description des auteurs ; Sabet et al. WRR 2020). D'où la feuille de route (§7).

---

## 7. FEUILLE DE ROUTE (si continuation)

**Priorité 1 — précipité colloïdal mobile (la piste identifiée).** Ajouter une fraction mobile de C :
- ∂ₜc_m + ∂ₓ(u c_m) = (1/Pe_c)∂ₓ²c_m + Da·ab·f − κ_dépôt·u·c_m   (formation + transport)
- ∂ₜc_d = κ_dépôt·u·c_m + Da·ab·(1−f)                            (dépôt immobile, fait chuter k)
Le dépôt ∝ vitesse (filtration) concentre le colmate aux interfaces où l'écoulement se focalise →
boucle positive à l'interface mobile. ~20 lignes dans `poro2d.py` ou `poro_radial.py`.
**Priorité 2 — diffusion implicite en 2D** (lever Δt ≤ Δx²/D ; pas Anglades : ADI ou Euler implicite).
**Priorité 3 — dispersivité ∝ |u|** (D = D_m + α_L|u|), plus réaliste à grand Pe.
Idées secondaires : Kozeny–Carman au lieu de e^(−γc) ; porosité φ(c) couplée ; BaSO₄ avec K̃ et ordre n.

**Sujets à éviter / pièges déjà traités** : moyenne harmonique obligatoire aux faces ; en 2D ne pas
doubler les paires symétriques dans la matrice (bug corrigé) ; ne pas utiliser de bruit blanc
cellule pour amorcer une instabilité (tué par la diffusion — utiliser des modes de Fourier longs) ;
à a₀=b₀ le front réactif radial se scelle (utiliser un excès a_in > b₀).

---

## 8. LIVRABLES & SOUTENANCE

- À rendre : `Rapport_final_projet_1D.docx` (rapport complet avec figures) + notebook.
- Résultat à mettre en avant à l'oral : **Δp vs débit imposé** (0,189 vs 0,118) — prouve la
  compréhension du rôle du couplage Darcy en 1D.
- Phrase-clé pour la question "pourquoi pas de fingering ?" : "En 1D incompressible ∂u/∂x=0
  interdit toute déviation transverse ; notre 1D est le prérequis quantitatif de la 2D, où nous
  avons validé le solveur et démontré le mécanisme d'instabilité (u=1,34 vs 0,74), et identifié
  l'ingrédient manquant pour la reproduction : le transport colloïdal du précipité."
- 5 questions préparées pour le professeur : §10 du rapport (φ(c) ? Kozeny–Carman ? loi BaSO₄ ?
  critères de validation ? solveur 2D recommandé ?).
- Résumé oral de 2 minutes : §11 du rapport.

---

## 9. REPRODUIRE L'ENVIRONNEMENT

Python ≥ 3.10. `pip install numpy scipy matplotlib` (+ `nbformat nbclient` pour exécuter le notebook).
`python3 experiments.py` régénère les figures 1–8 et imprime tous les chiffres (~1 min).
`python3 reactions_seuil.py` régénère la figure 9. Tout le reste (fig 10–13) est documenté dans le code.
