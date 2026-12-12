# TP de mathématiques appliquées (Macs 2)

Travaux pratiques de deuxième année de la formation MACS (mathématiques appliquées et calcul scientifique) : probabilités numériques, actuariat, schémas aux différences finies et éléments finis.

## Contenu

### `calcul-stochastique/` (Python, Jupyter)
| TP | Sujet |
|---|---|
| `Tp1` | Simulation de lois : inversion, rejet, Box-Muller, vecteurs gaussiens |
| `TP2` | Mouvement brownien, pont brownien, Cholesky, intervalles de confiance |
| `TP3` | Monte Carlo et réduction de variance (variables antithétiques) |
| `TP4` | Monte Carlo et formule de Feynman-Kac |
| `TP5` | Pricing et couverture d'options : modèle CRR et Black-Scholes |

### `actuariat/` (R, Jupyter)
Modèle de Gompertz : estimation des paramètres par maximum de vraisemblance sur des données de survie censurées (`gompertz_n1000.csv`), puis prix d'une rente viagère immédiate à 65 ans.

### `algo-edp/` (GNU Octave / MATLAB)
- **TP3, équation de la chaleur 1D** : schémas d'Euler explicite et implicite et de Crank-Nicolson, conditions de Dirichlet et de Robin. Étude de stabilité par le rayon spectral, ordres de convergence, comparaison entre matrices pleines et creuses. Les fonctions sont rangées en paquets (`+heat1d`, `+fsftx1d`).
- **TP4, Poisson 2D par différences finies** : plusieurs assemblages du laplacien 5 points (bijection, vectorisé, par blocs), conditions de Dirichlet, ordre de convergence.

### `elements-finis/`
- `tp1-laplacien-1d/` (Octave) : éléments finis P1 pour -u'' = f, matrices de masse et de rigidité, validation de l'ordre.
- `tp1-poisson-2d/` (FreeFEM) : Poisson 2D avec l'élément non conforme de Crouzeix-Raviart P1.

## Lancer

- Notebooks Python : `pip install numpy scipy matplotlib jupyter`, puis `jupyter notebook`.
- Notebook d'actuariat : noyau R (IRkernel).
- Octave : se placer dans `algo-edp/TP3`, puis lancer par exemple `heat1d.implicit_DirichletCL`. Dans `algo-edp/TP4`, lancer `EDP2D01`.
- FreeFEM : `FreeFem++ elements-finis/tp1-poisson-2d/lpl_p1.edp`.

Chaque fichier commence par un commentaire qui décrit ce qu'il fait.
