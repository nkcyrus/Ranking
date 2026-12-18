# PageRank : méthode des puissances et algorithme d'encadrement (C++)

Projet du cours « Méthodes de Ranking » (M1 Informatique, 2025-2026), réalisé avec Manal Bouzeggaoui.

Implémentation en C++ de trois variantes de l'algorithme PageRank et comparaison expérimentale sur des graphes web allant de 500 à 18,5 millions de nœuds.

## Variantes implémentées

| Variante | Fichier | Principe |
|----------|---------|----------|
| Méthode des puissances | `src/pagerank_classique.cpp` | Référence : itération x(k+1) = x(k) G jusqu'à ‖x(k+1) − x(k)‖₁ < ε |
| Encadrement, vecteurs séparés | `src/encadrement_separe.cpp` | Deux vecteurs X(k) et Y(k) encadrent la distribution stationnaire, construits à partir des bornes ∇ et Δ |
| Encadrement, vecteurs entrelacés | `src/encadrement_entrelace.cpp` | Même algorithme, avec ∇/Δ et X/Y entrelacés en mémoire pour améliorer la localité cache |

Les bornes de l'encadrement sont calculées par colonne de la matrice Google G :

```
∇[j] = min_i G[i, j]        Δ[j] = max_i G[i, j]
```

L'algorithme s'arrête quand ‖Y(k) − X(k)‖₁ < ε, quand le temps imparti est dépassé, ou après 1000 itérations.

## Choix techniques

- Stockage de la matrice au format CSC (Compressed Sparse Column), lecture des fichiers Matrix Market (`.mtx`)
- Gestion des nœuds sans lien sortant (dangling nodes)
- Parallélisation des produits vecteur-matrice avec OpenMP
- Deux organisations mémoire comparées : six tableaux distincts (∇, Δ, X et Y anciens et nouveaux) contre deux tableaux entrelacés (`nd[2j] = ∇[j]`, `nd[2j+1] = Δ[j]` ; `Z[2i] = Xi`, `Z[2i+1] = Yi`)

## Protocole expérimental

Graphes issus de la SuiteSparse Matrix Collection :

| Graphe | Nœuds | Liens |
|--------|-------|-------|
| Harvard500 | 500 | 2 636 |
| web-Google | 875 713 | 5 105 039 |
| uk-2002 | 18 520 486 | 298 113 762 |

Grille : α de 0,1 à 0,9 (17 valeurs), ε de 1e-6 à 1e-12 (7 valeurs), temps maximal de 1 à 100 s (7 valeurs), soit 833 configurations par graphe et par méthode (2 499 exécutions par graphe).

## Principaux résultats

- **Itérations** : l'encadrement demande plus d'itérations que la méthode classique (environ 16 % de plus sur uk-2002 pour α ≥ 0,7), car son critère d'arrêt ‖Y − X‖₁ est plus strict.
- **Temps** : l'encadrement effectue deux produits vecteur-matrice par itération. Sur web-Google, il est 2,73 fois plus lent que le classique en version séparée, et 1,73 fois en version entrelacée.
- **Entrelacement mémoire** : neutre sur Harvard500 (tout tient en cache), jusqu'à 37 % plus rapide sur web-Google, environ 3 % sur uk-2002 où les accès irréguliers aux indices de la matrice dominent.
- **Précision** : sur web-Google, l'encadrement donne des scores plus proches de la référence pour ε entre 1e-6 et 1e-8.
- **Classements** : Top 20 identique à 100 % entre les trois méthodes sur Harvard500, plus de 99 % de recouvrement sur web-Google, 96 à 98 % sur uk-2002.

L'analyse complète (figures, limites de l'invariant d'encadrement avec la normalisation séparée, structure retenue) est dans le [rapport](rapport/Rapport_BOUZEGGAOUI_NOUKPOZOUNKOU.pdf).

## Compiler et lancer

```bash
g++ -O2 -fopenmp src/main.cpp -o pagerank
./pagerank data/Harvard500.mtx
```

Le programme parcourt toute la grille (α, ε, temps maximal) pour les trois méthodes et écrit les résultats dans `results.csv`.

Les graphes web-Google et uk-2002 ne sont pas inclus (trop volumineux) : ils se téléchargent depuis la [SuiteSparse Matrix Collection](https://sparse.tamu.edu/) au format Matrix Market. Sous Windows, `scripts/run_experiments.ps1` lance les expériences sur les trois graphes.

## Structure

```
src/        code C++ (main.cpp, lecture de la matrice, trois variantes, export des résultats)
data/       Harvard500.mtx et une petite matrice de test
results/    résultats des expériences (results.csv, classements.csv)
scripts/    script PowerShell de lancement des expériences
rapport/    rapport du projet (PDF)
```
