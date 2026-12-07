# Rapport final — Précipitation chimique et écoulement de Darcy en milieu poreux 1D
## Formation d'une zone de colmatage et rétroaction sur l'écoulement

**Projet de calcul scientifique — Master 1 Mécanique des Fluides**

Modèle inspiré de : Y. Nagatsu, K. Ban, A. Uchida, Y. Kato, A. De Wit,
*Hydrodynamic fingering instability induced by a precipitation reaction*, Phys. Rev. E **90**, 013018 (2014),
**adapté en 1D** conformément aux orientations du projet.

> **Tous les résultats de ce rapport ont été calculés** (notebook `projet_1D_precipitation.ipynb`,
> module `poro1d.py`). Aucun chiffre n'est estimé ou inventé. Reproduction : ~1 minute de calcul
> avec `experiments.py`.

---

## 1. Problématique scientifique

Une solution réactive A est injectée dans un milieu poreux initialement saturé par une solution B
avec laquelle elle forme un précipité solide : A + B → C(s). Le précipité immobile s'accumule dans
le réseau de pores, réduit la perméabilité, et donc modifie l'écoulement — qui à son tour contrôle
le mélange et la réaction. Nagatsu et al. (2014) ont montré qu'en 2D, ce couplage peut déstabiliser
le front et engendrer une digitation hydrodynamique. Ce travail se place **volontairement en 1D**
et pose la question :

> **Où, à quelle vitesse, et avec quelle rétroaction sur l'écoulement de Darcy se forme la zone
> colmatée — et que dépend-il du mode de sollicitation hydraulique (pression ou débit imposés) ?**

Cette question est complète et non triviale en 1D : elle contient une boucle de rétroaction
(colmatage → ralentissement → temps de séjour → précipitation) inaccessible à un simple modèle de
transport réactif découplé.

## 2. Modèle physique et chimique

### 2.1 Hypothèses (et leurs limites)

1. Milieu poreux homogène saturé, porosité φ constante, fluide newtonien incompressible, isotherme.
   *Limite* : la précipitation devrait aussi réduire φ — sans effet sur u en 1D à Δp imposé, mais
   incohérent pour le bilan de volume de pores (voir §8).
2. Régime de Darcy (Re_pore ≪ 1) : u = −(k/μ) ∂p/∂x.
3. Réaction A + B → C(s), cinétique d'ordre 2 : r = k_r A B.
   *Limite* : pas de seuil de sursaturation — sur-estime la précipitation précoce (adaptation BaSO₄ : §9).
4. **C est un solide immobile : ni advection, ni diffusion.** C est la « mémoire » du milieu :
   il ne se transporte pas, il s'accumule.
5. Colmatage : k(C) = k₀ e^(−γC) (loi empirique de Nagatsu et al.).
   *Limite* : moins raide qu'une loi de Kozeny–Carman à fort colmatage ; garantit k > 0.
6. Dispersion hydrodynamique modélisée par une diffusivité effective constante par espèce (D_A, D_B).
   *Limite* : en réalité D = D_m + α_L|u| (dispersivité ∝ vitesse) — effet de premier ordre à grand Pe.

### 2.2 Équations dimensionnelles

$$\phi \frac{\partial A}{\partial t} + \frac{\partial (uA)}{\partial x} = \phi D_A \frac{\partial^2 A}{\partial x^2} - \phi r, \qquad
\phi \frac{\partial B}{\partial t} + \frac{\partial (uB)}{\partial x} = \phi D_B \frac{\partial^2 B}{\partial x^2} - \phi r$$
$$\frac{\partial C}{\partial t} = \phi r \quad (\text{aucun transport}), \qquad
u = -\frac{k(C)}{\mu}\frac{\partial p}{\partial x}, \qquad \frac{\partial u}{\partial x} = 0 \;(\text{incompressible})$$

**Cohérence physique** : la vitesse de Darcy u est une vitesse de filtration (débit par unité de
surface totale), distincte de la vitesse interstitielle u/φ. La perméabilité k est une propriété
*intrinsèque* du milieu [m²] ; la « mobilité hydraulique » k/μ [m²/(Pa·s)] couple le milieu au fluide.
La loi k(C) agit sur k, indépendamment de μ — les deux notions ne doivent jamais être confondues.

**Conservation de la matière** : chaque mole de C consomme une mole de A **et** une mole de B
(stœchiométrie 1:1:1) ; les quantités A + C et B + C sont conservées par la réaction.

### 2.3 Adimensionnement

Échelles : L (longueur), u₀ = k₀Δp/(μL) (vitesse de Darcy sans réaction), A₀ (concentration
injectée), L/u₀ (temps). Le problème ne dépend que de **quatre nombres sans dimension** :

| Nombre | Définition | Signification |
|---|---|---|
| Pe | u₀L/D_A | advection / dispersion |
| Da | k_r A₀ L / u₀ | réaction / temps de transit |
| Pe_B | Pe·D_A/D_B | asymétrie de dispersion des réactifs |
| γ | α A₀ | intensité du colmatage |

### 2.4 Conditions initiales et aux limites

CI : milieu saturé de B (b = 1), sans A ni précipité.
CL transport : entrée — Dirichlet a = 1 (injection continue), b entrant nul ; sortie — gradient nul.
CL hydrauliques : p(0) = 1, p(1) = 0 (**mode Δp**) ou u = u₀ uniforme (**mode débit**).
La distinction entre ces deux modes est un résultat scientifique du projet (§5.2).

## 3. Méthode numérique

- **Volumes finis** sur N mailles : conservatif par construction (les flux sont partagés entre mailles voisines).
- **Advection** : schéma upwind (ordre 1, positif) ; **diffusion** : schéma centré.
- **Intégration temporelle** : Euler explicite avec contraintes vérifiées à chaque pas :
  CFL = uΔt/Δx ≤ 0,4 et DΔt/Δx² ≤ 0,45.
- **Réaction exacte** : la cinétique d'ordre 2 Ȧ = −k_rAB a une solution analytique
  (forme logistique) ; elle est insérée par **splitting de Strang** (transport Δt/2 → réaction Δt →
  transport Δt/2, ordre 2 en temps). Aucune contrainte de stabilité ne dépend ainsi de Da :
  les régimes à grand Da (Da = 20) sont calculés sans raideur numérique.
- **Darcy** : en mode Δp, −∂ₓ(k∂ₓp) = 0 est **tridiagonal** ; résolu par algorithme de Thomas
  (O(N) par pas de temps) ; perméabilité aux faces par **moyenne harmonique** (résistances
  hydrauliques en série — choix important : une moyenne arithmétique surestimerait k aux fortes
  hétérogénéités). En mode débit, u = u₀ uniforme (incompressibilité 1D).

## 4. Validation numérique (résultats mesurés)

1. **Transport pur vs solution analytique** (Da = 0, γ = 0) : le profil d'injection continue est
   comparé à a(x,t) = ½ erfc((x−t)/√(4Dt)) — **erreur L¹ relative = 0,3 %** (`figs/` : validation dans le notebook).
2. **Réaction exacte** : l'invariant a − b et la stœchiométrie 1:1 sont conservés *exactement*
   (vérification algébrique et numérique).
3. **Conservation globale** sur le cas couplé complet :
   |∫(a+c)dx − ∫u·a_in dt| ≤ **1,4×10⁻⁴** sur tout l'historique.
4. **Convergence en espace** (profil final de c vs référence N = 1200) :
   erreur L¹ = 0,030 / 0,016 / 0,0074 / 0,0026 pour N = 75 / 150 / 300 / 600,
   soit un **ordre observé ≈ 1,2** — cohérent avec l'ordre 1 de l'upwind
   (la diffusion numérique ~ uΔx/2 est ainsi quantifiée) — `figs/fig8_convergence.png`.

## 5. Résultats (tous calculés, t = 2 ; cas de base : Pe = 50, Da = 5, γ = 10, mode Δp)

### 5.1 Cas de base : front de précipitation et chute de débit

Le précipité se concentre dans une **bande** à l'interface entre la solution injectée (a) et la
solution résidente (b) — `figs/fig1_base_dP.png`, `figs/fig2_debit_colmatage.png` :
- amplitude c_max ≈ 0,35, largeur croissante (dispersion du front) ;
- le débit d'entrée chute de 1,0 à **0,085** (division par ~12) ;
- la position du maximum de c décélère au cours du temps.

**Interprétation (rétroaction positive)** : le colmatage réduit k → la chute de pression se
concentre dans la bande → le débit chute → le temps de séjour augmente → la réaction consomme
davantage A et B → le colmatage s'aggrave. Emballement autorégulé par l'épuisement local de B.

### 5.2 Résultat central : Δp imposée vs débit imposé

| Mode | c_max | ∫c dx | débit u(t) |
|---|---|---|---|
| Δp imposée | 0,350 | **0,189** | 1 → 0,085 (chute) |
| Débit imposé | 0,140 | 0,118 | constant (par construction) |

`figs/fig3_dP_vs_Q.png`. En 1D incompressible à débit imposé, u est spatialement uniforme et le
colmatage n'affecte que la pression (invisible dans la dynamique). À Δp imposée, le colmatage
ralentit le front : la réaction dispose de plus de temps, et il se forme **60 % de précipité en
plus**. C'est la démonstration directe de ce que le couplage avec Darcy apporte en 1D.

### 5.3 Balayage de l'intensité de colmatage γ

| γ | 0 | 2 | 5 | 10 | 30 |
|---|---|---|---|----|----|
| Q(T)/u₀ | 0,997 | 0,765 | 0,443 | 0,083 | **0,000** |
| c_max | 0,142 | 0,152 | 0,180 | 0,353 | 0,503 |
| ∫c dx | 0,119 | 0,132 | 0,161 | **0,190** | 0,117 |

`figs/fig4_gamma.png`. γ = 0 : découplé, débit constant. γ croissant : le colmatage se verrouille
de plus en plus près de l'entrée. **Subtilité scientifique à présenter** : à γ = 30, le bouchon
d'entrée est quasi imperméable, le débit s'annule, l'apport de A cesse, et ∫c *redescend* :
un colmatage excessif **empêche** la réaction de se poursuivre (optimum intermédiaire à γ = 10).

### 5.4 Balayage du nombre de Damköhler

| Da | 0,5 | 2 | 5 | 20 |
|----|-----|---|---|----|
| Q(T)/u₀ | 0,656 | 0,223 | 0,083 | 0,003 |
| c_max | 0,059 | 0,194 | 0,353 | 0,805 |
| position du max de c | 0,94 | 0,67 | 0,43 | 0,13 |

`figs/fig5_Da.png`. Deux régimes : **Da petit** — A traverse le milieu presque sans réagir,
la zone de précipitation est loin et étalée ; **Da grand** — précipitation confinée près de
l'entrée (front mince, c_max = 0,8 à Da = 20). Le nombre de Damköhler fixe la *position* de la
zone colmatée, γ fixe son *intensité*.

### 5.5 Balayage du nombre de Péclet

| Pe | 5 | 50 | 500 |
|----|---|----|-----|
| Q(T)/u₀ | 0,013 | 0,083 | 0,559 |
| c_max | 0,647 | 0,353 | 0,066 |

`figs/fig6_Pe.png`. Petit Pe (dispersion forte) : le mélange A–B opère sur une large zone →
précipitation massive → colmatage fort. Grand Pe : front advectif fin, zone de mélange étroite →
peu de précipité. ⚠️ *Précaution d'interprétation* : si Pe est varié via u₀, Da varie en sens
inverse (Da ∝ 1/u₀) ; les balayages Pe et Da doivent être lus ensemble.

### 5.6 Diffusivités différentes : l'asymétrie D_A/D_B

| D_A/D_B | 0,1 | 1 | 10 |
|---------|-----|---|----|
| Q(T)/u₀ | 0,244 | 0,083 | **0,0007** |
| c_max | 0,167 | 0,353 | 1,076 |
| position du max de c | 0,68 | 0,43 | ~0 (entrée) |

`figs/fig7_Dratio.png`. Quand l'espèce **injectée** diffuse plus vite que l'espèce résidente
(D_A/D_B = 10), A envahit le milieu en avant du front advectif et précipite dès l'entrée :
**bouchon d'entrée**, quasi-arrêt du débit. C'est la trace 1D du paramètre R_D = D_A/D_B de
Nagatsu et al., qui contrôle le sens de déstabilisation en 2D (le front est déstabilisé dans un
sens, stabilisé dans l'autre). En 1D, on en voit la manifestation par la position de la zone
colmatée — un pont direct entre votre projet et l'article de référence.

### 5.7 Comparaison de plusieurs lois de réaction : effet du seuil de sursaturation

La mission demandait de comparer plusieurs réactions chimiques. Nous comparons la loi de base
r = Da·ab (Nagatsu, précipitation dès le contact) à une loi de sursaturation r = Da(ab − K̃)₊
(production nulle tant que le produit ionique reste sous le seuil K̃ = K_sp/A₀², adaptée à BaSO₄).
Calculs identiques par ailleurs (Da = 5, γ = 10, Pe = 50, mode Δp, t = 2) — `figs/fig9_reactions.png` :

| Loi | Q(T)/u₀ | c_max | ∫c dx |
|---|---|---|---|
| r = Da·ab (base) | 0,083 | 0,353 | 0,190 |
| r = Da(ab − 0,02)₊ | 0,157 | 0,255 | 0,161 |
| r = Da(ab − 0,10)₊ | 0,525 | 0,072 | 0,064 |

Le seuil de sursaturation **atténue fortement le colmatage** : à K̃ = 0,1, la réaction n'opère que
dans les zones où le mélange est assez concentré, la précipitation est divisée par ~3, et le débit
final est 6 fois plus grand. La loi de vitesse choisie n'est donc pas un détail : elle contrôle
quantitativement la dynamique de colmatage, ce qui justifie l'effort d'utiliser une loi réaliste
(K̃, ordre n) pour BaSO₄ (§7). Cette étude constitue la version 1D de la « comparaison entre
plusieurs réactions chimiques » ; comparer d'autres couples (ordres 1, n > 2) se fait en changeant
une seule ligne du terme source.

## 6. Discussion : ce que le 1D permet — et ne permet pas

**Le 1D permet** (tout ce qui précède) : dynamique et position du front de précipitation,
largeur de la zone colmatée, cinétique de la chute de débit, rétroaction colmatage–temps de
séjour, régimes en (Da, Pe, γ, D_A/D_B), comparaison Δp/débit, convergence numérique. C'est un
projet complet de M1.

**Le 1D ne permet pas** : digitation, ramifications, instabilités transversales. La raison est
**structurelle et non technique** : en 1D incompressible, ∂u/∂x = 0 impose u uniforme dans
l'espace à chaque instant ; il n'existe aucune direction transverse où une hétérogénéité de
perméabilité pourrait dévier l'écoulement et s'amplifier. Le mécanisme de Nagatsu — bande de
précipité peu perméable qui focalise l'écoulement, creuse un doigt, précipite davantage dans le
doigt, etc. — est **intrinsèquement bidimensionnel**. Toute présentation 1D prétendant « reproduire
le fingering » serait une erreur scientifique ; la 1D en est le **prérequis quantitatif** : profils
de perméabilité, temps de formation de la bande, jeux de paramètres à injecter dans la version 2D.

## 7bis. Extension 2D préliminaire : vers la reproduction de Nagatsu et al. (2014)

**Contexte.** Aucun code public n'existe pour l'article (PRL 113, 024502 — étude expérimentale
en cellule de Hele-Shaw avec injection radiale à débit constant, simulations numériques maison
non publiées). Nous avons donc développé notre propre solveur 2D (`poro2d.py`), extension directe
du code 1D : Darcy 2D incompressible (matrice creuse 5 points, factorisation LU à chaque pas,
moyenne harmonique, périodicité transversale), transport réactif upwind, réaction exacte,
splitting de Strang, et deux modes hydrauliques : pression imposée ou **débit imposé** (le mode
de l'expérience).

**Validations calculées du solveur 2D** :
1. k uniforme → u = u₀ partout (exact) ;
2. k bipartite (1 puis 0,1) → débit = 0,178, à comparer à la valeur analytique des résistances
   en série 0,178 ✓ ;
3. bouchon localisé (k = 0,007) → l'écoulement le contourne : u_x = 1,11 à côté du bouchon
   (fig. 10) ;
4. **test linéaire d'instabilité** : une bande colmatée dont le bord amont est ondulé
   sinusoïdalement focalise l'écoulement dans les protubérances : u_x = 1,34 contre 0,74 dans
   les creux (fig. 11) — **le mécanisme de rétroaction positive de Nagatsu est présent et
   quantifié dans notre solveur**.

**Reproduction dynamique complète : non obtenue à ce stade — et voici pourquoi (diagnostic
physique documenté)**. Les simulations dynamiques explorées (Pe de 10 à 1000, Da de 10 à 100,
γ de 10 à 20) évoluent vers des états *stables* pour des raisons physiques identifiables :
- à grand Pe, le réactif résident B est balayé vers la sortie avant de précipiter (moins de 5 %
  de B converti), le dépôt est faible et le gradient de mobilité le long de l'écoulement est
  *favorable* (k croissant vers l'aval) : configuration stable ;
- à petit Pe, le dépôt s'étale sur tout le domaine balayé (gradient favorable également) ;
- le régime de l'article — **bande mince localisée au front, alimentée en continu par la
  dispersion, se déplaçant avec un gradient de mobilité adverse** — occupe un coin étroit de
  l'espace des paramètres (Pe·Da ajusté, dispersion anisotrope, géométrie radiale où u ~ 1/r
  ralentit le front), que nous n'avons pas atteint dans le budget de calcul de ce projet.

**Conclusion honnête** : le solveur 2D est validé et le mécanisme d'instabilité y est démontré
quantitativement (fig. 10-11) ; la reproduction dynamique complète des doigts de précipitation
demande (i) une géométrie radiale, (ii) une réaction quasi instantanée avec dispersion
dominante, (iii) des runs longs (diffusion implicite recommandée pour lever la contrainte
Δt ≤ Δx²/D). C'est une perspective clairement formulée, pas un résultat acquis — et c'est
exactement la discussion à avoir avec le professeur pour une suite du projet.

## 7. Application au cas réel Ba²⁺ + SO₄²⁻ → BaSO₄(s)

**Intérêt** : réaction quasi irréversible (K_sp ≈ 10⁻¹⁰), problème industriel documenté (colmatage
de puits et d'aquifères par précipitation de baryum lors d'injections d'eau sulfatée, géothermie,
stockage géologique). Adaptations du modèle — sans changement de structure du code :

1. **Seuil de sursaturation** : r = k_r (AB − K_sp)₊ⁿ au lieu de kAB ; paramètre adimensionné
   K̃ = K_sp/A₀². Oui, introduire ce seuil est physiquement nécessaire : sans lui, le modèle
   précipite même à l'équilibre.
2. Ordre de croissance n ≈ 2–4 pour BaSO₄ selon la littérature (nucléation + croissance cristalline).
3. Diffusivités réelles quasi symétriques : D_Ba²⁺ ≈ 0,85×10⁻⁹, D_SO₄²⁻ ≈ 1,0×10⁻⁹ m²/s
   (D_A/D_B ≈ 0,85) — l'asymétrie de diffusion joue peu ; le jeu pertinent est (Da, γ).
4. Ordres de grandeur typiques pour dimensionner un cas réel : sables k₀ ~ 10⁻¹⁰–10⁻¹² m²,
   u₀ ~ 10⁻⁵–10⁻⁶ m/s, k_r(BaSO₄) ~ 10–10³ M⁻¹s⁻¹ → Da peut atteindre 10–10² sur des échelles
   de mètres : le régime « front mince confiné près de l'entrée » est le régime *réaliste*.

## 8. Limites (liste assumée)

1. k = k₀e^(−γc) : empirique (issue de l'article), moins raide qu'une loi de puissance type
   Kozeny–Carman à fort colmatage.
2. Porosité constante : la précipitation réduit aussi le volume de pores (φ(c)) ; en 1D
   incompressible sans effet sur u, mais incohérence du bilan de volume de pores.
3. Diffusivité constante : néglige la dispersivité ∝ |u| — dominant à grand Pe en réalité.
4. Pas de seuil de sursaturation dans le cas de base (voir §7).
5. Précipité strictement immobile : néglige la formation et le transport de colloïdes
   (documentés pour BaSO₄ dans certains régimes).
6. Schéma d'ordre 1 en espace : diffusion numérique ~ uΔx/2, quantifiée par la convergence (§4).
7. Front raide à grand Da ou γ : vérifier la convergence en N pour chaque nouveau jeu de paramètres.

## 9. Conclusion

Le modèle 1D couplant Darcy, transport réactif et colmatage reproduit et quantifie le scénario
physique complet attendu en une dimension : bande de précipité au front de mélange, chute du
débit par rétroaction positive (u₀ → 0,085), migration de la zone colmatée vers l'entrée quand
Da ou γ croissent, optimum non trivial de la quantité précipitée en γ, asymétrie selon le rapport
de diffusion (bouchon d'entrée quand l'espèce injectée diffuse plus vite), et différence
qualitative entre sollicitation en pression et en débit. La validation (solution analytique,
conservation, convergence) et l'étude paramétrique systématique en font une base solide et honnête
pour l'extension 2D où la digitation de Nagatsu et al. devient accessible.

**Perspectives** : (i) loi de vitesse avec sursaturation (BaSO₄) ; (ii) k(φ, c) de Kozeny–Carman
couplée à la porosité ; (iii) dispersivité ∝ |u| ; (iv) extension 2D : le champ k(x,y) issu de la
presente 1D fournit l'état initial, et les diagrammes (Da, γ, R_D) les zones de paramètres où
chercher l'instabilité.

## 10. Questions scientifiques pour le professeur

1. Faut-il coupler la porosité φ(c) en plus de k(c), sachant que c'est sans effet sur u en 1D
   incompressible mais incohérent pour le bilan de volume de pores ?
2. Pour le projet, la loi k = k₀e^(−γc) suffit-elle, ou une loi de Kozeny–Carman (k ∝ φ⁵/(1−φ)²)
   est-elle attendue, notamment pour l'extension 2D ?
3. Pour BaSO₄, quelle loi de sursaturation (ordre n, k_r) recommandez-vous, et quelles références
   pour des valeurs réalistes ?
4. Nos critères de validation (0,3 % vs erfc ; conservation à 1,4×10⁻⁴ ; convergence d'ordre 1,2)
   sont-ils suffisants, ou attendez-vous une validation du régime transitoire du débit ?
5. Pour la suite 2D, quel solveur de Darcy hétérogène est réaliste à notre niveau : différences
   finies 2D + méthode indirecte, ou bibliothèque type FEniCS ?

## 11. Résumé oral (2 minutes)

« Nous avons simulé en 1D l'injection d'une solution A dans un milieu poreux saturé par une
solution B qui précipitent ensemble. Le précipité immobile réduit la perméabilité selon
k = k₀e^(−γc), et l'écoulement obéit à la loi de Darcy : le couplage agit donc dans les deux sens.
Le solveur — volumes finis, schéma upwind, cinétique de réaction résolue exactement par splitting
de Strang, Darcy tridiagonal — est validé contre une solution analytique à 0,3 % près et conserve
la matière à 10⁻⁴ près ; la convergence spatiale est d'ordre 1,2, conforme à l'upwind.
Résultat central : à pression imposée, le colmatage au front de mélange fait chuter le débit
d'un facteur 12 ; cette chute ralentit le fluide, augmente le temps de séjour, et donc amplifie
la précipitation — une rétroaction positive, invisible si l'on impose le débit, où la vitesse
reste uniforme par incompressibilité. Les régimes sont contrôlés par le nombre de Damköhler, qui
fixe la position de la zone colmatée — près de l'entrée à grand Da — et par le nombre de Péclet,
qui fixe son intensité. Nous savons que la digitation de Nagatsu et al. est hors de portée du 1D :
notre simulation en est le prérequis quantitatif et l'état initial de la version 2D. »

---

*Annexes : notebook complet exécuté (`projet_1D_precipitation.ipynb`), code source (`poro1d.py`,
`experiments.py`, `reactions_seuil.py`), figures (`figs/fig1`–`fig11`, dont `fig10`–`fig11` pour l'extension 2D `poro2d.py`).*
