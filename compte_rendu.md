# Compte rendu scientifique
## Précipitation chimique et écoulement de Darcy en milieu poreux 1D : formation d'une zone de colmatage

**Projet de calcul scientifique — Master 1 Mécanique des Fluides**

---

## 1. Introduction et problématique

Lorsqu'on injecte une solution réactive A dans un milieu poreux saturé par une solution B avec
laquelle elle précipite (A + B → C(s)), le précipité immobile C s'accumule dans le réseau de pores
et réduit la perméabilité. Nagatsu et al. (2014) ont montré qu'en 2D, la bande de précipité
faiblement perméable qui se forme au front de mélange peut déstabiliser l'écoulement et engendrer
une digitation hydrodynamique (*fingering*). Cette étude se place **volontairement en 1D**, avec
la problématique suivante :

> **À quelle vitesse se forme la zone colmatée, où se situe-t-elle, et comment rétroagit-elle
> sur l'écoulement de Darcy selon que l'on impose une différence de pression ou un débit ?**

En 1D incompressible, la vitesse est spatialement uniforme *si le débit est imposé* ; le
couplage avec Darcy ne devient physique que si l'on impose une **pression**, auquel cas le
colmatage modifie la répartition de la vitesse et le débit global. Nous quantifions cette
rétroaction et les régimes contrôlés par les nombres de Péclet et Damköhler.

## 2. Modèle physique

### 2.1 Hypothèses

1. Milieu poreux homogène saturé, porosité φ constante, fluide incompressible newtonien, isotherme.
2. Régime de Darcy (Re_poreux ≪ 1) : u = −(k/μ) ∂p/∂x.
3. Réaction A + B → C(s), cinétique d'ordre 2, r = k_r A B.
4. C est un solide immobile : ni advection ni diffusion. (C joue le rôle de « mémoire » du milieu.)
5. Colmatage : k(c) = k₀ e^(−γc) (loi empirique de Nagatsu et al.).
6. Dispersion hydrodynamique modélisée par une diffusivité effective constante par espèce (D_A, D_B).

### 2.2 Équations (dimensionnelles)

- Conservation de A et B (advection – dispersion – réaction) :

  φ ∂A/∂t + ∂(uA)/∂x = φ D_A ∂²A/∂x² − φ r,  φ ∂B/∂t + ∂(uB)/∂x = φ D_B ∂²B/∂x² − φ r

- Précipité : ∂C/∂t = φ r (aucun transport).

- Darcy + incompressibilité : u = −(k(C)/μ) ∂p/∂x, ∂u/∂x = 0.

La conservation de la matière est assurée par la réaction : les quantités A + C et B + C sont
conservées (stœchiométrie 1:1:1), et chaque mole de précipité consomme une mole de A **et** une de B.

### 2.3 Adimensionnement

Échelles L (longueur), u₀ = k₀Δp/(μL) (vitesse sans réaction), A₀ (concentration injectée),
L/u₀ (temps). Le problème ne dépend que de quatre paramètres :

- **Pe = u₀L/D_A** (advection/dispersion),
- **Da = k_r A₀ L/u₀** (réaction/temps de transit),
- **Pe_B = Pe·D_A/D_B** (rapport de dispersion des deux réactifs),
- **γ = αA₀** (intensité du colmatage).

### 2.4 Conditions initiales et aux limites

CI : milieu saturé de B (b = 1), pas de A, pas de précipité.
CL transport : à l'entrée, Dirichlet a = 1 (injection continue de A, b entrant nul) ; à la
sortie, gradient nul. CL hydrodrauliques : soit p(0)=1, p(1)=0 (Δp imposé), soit u = 1 partout
(débit imposé).

## 3. Méthode numérique

- **Volumes finis** (conservatif) sur N mailles.
- **Advection** upwind (positivité), **diffusion** centrée ; Euler explicite.
- Contraintes de stabilité vérifiées à chaque pas : CFL = uΔt/Δx ≤ 0,4 et DΔt/Δx² ≤ 0,45.
- **Réaction résolue exactement** (solution analytique de Ȧ = −k_rAB, formule logistique
  A(t) = Δ/(1 − (B₀/A₀)e^(−kΔt))), insérée par **splitting de Strang** (ordre 2 en temps).
- **Darcy** : système tridiagonal −∇·(k∇p) = 0 résolu par algorithme de Thomas (O(N)) ;
  perméabilité aux faces par moyenne harmonique (résistances en série). En mode Δp, la vitesse
  aux faces est recalculée à chaque pas.

## 4. Validation numérique (résultats calculés)

1. **Transport pur vs solution analytique** (Da=0, γ=0, injection continue) : profil numérique
   comparé à a(x,t) = ½ erfc((x−t)/√(4Dt)) : **erreur L¹ relative = 0,3 %**.
2. **Réaction exacte** : a−b invariante, stœchiométrie 1:1 vérifiée exactement.
3. **Conservation globale** sur le cas complet couplé : |∫(a+c)dx − ∫u a_in dt| ≤ **1,4·10⁻⁴**.
4. **Convergence en espace** (profil final de c vs référence N=1200) : erreur L¹ décroissant
   comme Δx^1.2 — ordre 1 dominant, cohérent avec l'upwind (0,030 → 0,0026 pour N = 75 → 600).

## 5. Résultats (tous calculés, t = 2, mode Δp, cas de base Pe=50, Da=5, γ=10)

### 5.1 Cas de base

Le précipité se concentre dans une **bande** à l'interface entre la solution injectée (a) et la
solution résidente (b). Le débit d'entrée chute de 1,0 à **0,085** (division par ~12) : le
colmatage au front freine l'écoulement ; or ralentir l'écoulement **augmente** le temps de séjour
et donc la réaction : la rétroaction colmatage → ralentissement → précipitation est **positive**
(emballement partiel, autorégulé par l'épuisement de B).

### 5.2 Δp imposé vs débit imposé

| Mode | c_max | ∫c dx |
|------|-------|-------|
| Δp imposé | 0,350 | 0,189 |
| Débit imposé | 0,140 | 0,118 |

À débit imposé, u reste uniforme (1D incompressible) et seule la pression monte dans la zone
colmatée : le couplage est invisible dans la dynamique. À Δp imposé, le colmatage ralentit le
front : la réaction a plus de temps pour consommer A et B, et il se forme **60 % de précipité
en plus**. C'est l'illustration la plus claire de ce que le couplage avec Darcy apporte en 1D.

### 5.3 Balayage de γ (colmatage)

| γ | 0 | 2 | 5 | 10 | 30 |
|---|---|---|---|----|----|
| Q(T)/u₀ | 0,997 | 0,765 | 0,443 | 0,083 | **0,000** |
| ∫c dx | 0,119 | 0,132 | 0,161 | 0,190 | 0,117 |

γ=0 : pas de couplage, débit constant. γ croissant : colmatage de plus en plus proche de
l'entrée. À γ=30, bouchon quasi imperméable : Q → 0 et l'apport de A s'arrête, figeant ∫c à une
valeur plus faible que pour γ=10 (le colmatage excessif **empêche** la réaction de se poursuivre).

### 5.4 Balayage du nombre de Damköhler

| Da | 0,5 | 2 | 5 | 20 |
|----|-----|---|---|----|
| Q(T)/u₀ | 0,656 | 0,223 | 0,083 | 0,003 |
| position du max de c | 0,94 | 0,67 | 0,43 | 0,13 |

Faible Da : A traverse le milieu presque sans réagir (front de précipitation loin, diffus).
Fort Da : précipitation confinée près de l'entrée (régime à front mince, c_max = 0,8 pour Da=20).

### 5.5 Balayage du nombre de Péclet

| Pe | 5 | 50 | 500 |
|----|---|----|-----|
| Q(T)/u₀ | 0,013 | 0,083 | 0,559 |
| c_max | 0,647 | 0,353 | 0,066 |

Petit Pe (dispersion forte) : mélange efficace sur une large zone → précipitation massive →
colmatage fort. Grand Pe : front advectif fin, zone de mélange étroite → peu de précipité.
NB : si l'on fait varier Pe par la vitesse, Da varie en sens inverse (Da ∝ 1/u₀) — les deux
balayages doivent être interprétés ensemble.

### 5.6 Diffusivités différentes (D_A/D_B)

| D_A/D_B | 0,1 | 1 | 10 |
|---------|-----|---|----|
| Q(T)/u₀ | 0,244 | 0,083 | 0,0007 |
| position du max de c | 0,68 | 0,43 | ~0 |

Quand l'espèce injectée diffuse plus vite que l'espèce résidente (D_A/D_B = 10), A envahit le
milieu en avant du front advectif et précipite dès l'entrée : bouchon d'entrée, quasi-arrêt du
débit. Ce rapport de diffusion contrôle le sens de déstabilisation dans l'article de Nagatsu
(paramètre R_D) ; en 1D on en observe la trace par la position de la zone colmatée.

## 6. Discussion : que peut-on étudier en 1D, et pas en 1D

Le couplage avec Darcy en 1D donne accès à : la dynamique du front de précipitation, la
rétroaction colmatage–temps de séjour (visible seulement à Δp imposé), les régimes en Da et Pe,
l'asymétrie liée au rapport de diffusion, la comparaison Δp/Q — et fournit l'état initial et les
échelles d'une future étude 2D.

En revanche, **aucune instabilité transversale** (digitation, ramifications) ne peut apparaître
en 1D : l'incompressibilité impose ∂u/∂x = 0, il n'existe pas de direction transverse où une
hétérogénéité de perméabilité pourrait dévier l'écoulement. Le mécanisme de Nagatsu — bande de
précipité qui focalise l'écoulement, creuse un doigt, réinjecte — est intrinsèquement
**bidimensionnel**. Toute prétention de « reproduire le fingering en 1D » serait une erreur
scientifique.

## 7. Application au cas Ba²⁺ + SO₄²⁻ → BaSO₄(s)

La précipitation du sulfate de baryum est un excellent cas d'étude réaliste : K_sp ≈ 10⁻¹⁰
(réaction quasi irréversible), phénomène documenté de colmatage de puits (injection d'eau
sulfatée dans un aquifère contenant du baryum). Adaptations du modèle :

1. Loi de vitesse avec sursaturation : r = k_r (AB − K_sp)₊ⁿ au lieu de kAB — ajout d'un
   paramètre adimensionné K̃ = K_sp/A₀² ; empêche la précipitation impossible.
2. Ordre n ≈ 2–4 (nucléation + croissance cristalline) selon la littérature.
3. Diffusivités réelles quasi identiques (D_Ba ≈ 0,85·10⁻⁹, D_SO4 ≈ 1,0·10⁻⁹ m²/s) :
   l'asymétrie D_A/D_B est faible ; le jeu de paramètres pertinent est plutôt (Da, γ).
4. Structure du code inchangée : seul le terme source change.

## 8. Limites

1. k(c) = k₀e^(−γc) empirique (garantit k > 0 mais moins raide qu'une loi de puissance type
   Kozeny–Carman à fort colmatage).
2. Porosité constante alors que la précipitation réduit aussi le volume de pores.
3. Diffusivité constante (la dispersivité dépend en réalité de la vitesse : D = D_m + α_L|u|).
4. Pas de sursaturation seuil dans le cas de base (précipitation dès le contact A–B).
5. Précipité strictement immobile (néglige les colloïdes transportés).
6. Schéma upwind d'ordre 1 : diffusion numérique ≈ uΔx/2, quantifiée par l'étude de convergence.
7. γ et Da élevés : le front devient raide, la résolution exige N grand — la convergence doit
   être vérifiée pour chaque nouveau jeu de paramètres.

## 9. Conclusion

Le modèle 1D couplé Darcy–transport réactif–colmatage reproduit et quantifie le scénario
physique complet attendu en une dimension : bande de précipité au front de mélange, chute du
débit par rétroaction positive, migration de la zone colmatée vers l'entrée quand Da ou γ
croissent, asymétrie selon le rapport de diffusion, et différence qualitative entre sollicitation
en pression et en débit. La validation (solution analytique, conservation, convergence) et
l'étude paramétrique systématique en font une base solide et honnête pour une extension 2D
destinée à étudier la digitation de Nagatsu et al. (2014).

## 10. Questions pour le professeur

1. Faut-il coupler la porosité à la précipitation (φ(c)) en plus de la perméabilité, sachant
   qu'en 1D incompressible c'est sans effet sur la vitesse mais incohérent pour le bilan de volume ?
2. La loi exponentielle k = k₀e^(−γc) ou une loi de Kozeny–Carman (k ∝ φ³/(1−φ)²) sont-elles
   attendues pour le projet, ou l'exponentielle suffit-elle ?
3. Pour BaSO₄, quelle loi de sursaturation (ordre n, constante de vitesse) recommandez-vous,
   et où trouver des valeurs réalistes de k_r ?
4. Le critère de validation (erreur 0,3 % vs erfc, conservation 10⁻⁴) est-il suffisant, ou
   attendez-vous aussi une validation du régime transitoire du débit ?
5. Pour la suite 2D, quel solveur de Darcy recommandez-vous à notre niveau
   (différences finies + Thomas 2D, ou éléments finis type FEniCS) ?

## 11. Résumé oral (2 minutes)

« Nous avons simulé en 1D l'injection d'une solution A dans un milieu poreux saturé par une
solution B qui précipitent ensemble. Le précipité immobile réduit la perméabilité selon
k = k₀e^(−γc), et l'écoulement obéit à la loi de Darcy : le couplage est donc à double sens.
Le solveur — volumes finis, schéma upwind, cinétique de réaction résolue exactement par
splitting de Strang — est validé contre une solution analytique à 0,3 % et conserve la matière
à 10⁻⁴ près. Résultat central : à pression imposée, le colmatage au front de mélange fait
chuter le débit d'un facteur 12 ; cette chute ralentit le fluide, augmente le temps de séjour,
et donc amplifie la précipitation — une rétroaction positive que l'on ne voit pas si l'on
impose le débit. Les régimes sont contrôlés par les nombres de Damköhler — qui fixe la position
de la zone colmatée — et de Péclet, qui fixe son intensité. Nous savons que la digitation
étudiée par Nagatsu et al. est hors de portée du 1D : notre simulation en est le prérequis
quantitatif et l'état initial de la version 2D. »
