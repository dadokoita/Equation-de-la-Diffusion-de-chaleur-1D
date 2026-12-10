# Équation de la Chaleur Instationnaire 1D — TP Méthodes Numériques 2

## Description

Ce projet regroupe les travaux pratiques du module LU3ME008 — Mathématiques/Méthodes numériques 2. Il porte sur la résolution numérique de l'équation de la chaleur instationnaire 1D adimensionnée :

du/dt = d²u/dx², pour 0 < x < 1 et t > 0

avec :
- Condition initiale : u(x,0) = 0
- Conditions aux limites : u(0,t) = 1 (Dirichlet) et du/dx(1,t) = 0 (Neumann)

Le projet couvre trois axes :
1. TP1 — Schéma explicite (différences finies, ordre 1 en temps, ordre 2 en espace)
2. TP2 — Schéma implicite résolu par factorisation LU (méthodes directes)
3. TP3 — Méthodes itératives (Jacobi, Gauss-Seidel, SOR) appliquées à l'équation de la chaleur stationnaire 1D périodique avec source

## Contenu des TP

### TP1 — Schéma explicite
- Algorithme : U(n+1) = C·U(n) + s_e
- Matrice C tridiagonale, paramètre mu = dt/h²
- Maillage : nx = 100, mu = 0.25 (puis étude pour mu = 0.5 et mu = 1)
- Simulation jusqu'à t = 2.5
- Tracés :
  - Profils u(x) aux instants t = 0.2, 0.4, 0.6, 0.8, 2.0
  - Évolution u(t) aux points x = 0.1, 0.2, 0.25, 0.5, 0.75
- Commentaire : discussion de la stabilité du schéma selon mu (condition CFL mu <= 0.5)

### TP2 — Schéma implicite et factorisation LU
- Programmation d'une factorisation LU (L à diagonale unité) pour matrice pleine
- Programmation de la résolution Ax = b via LU
- Application au schéma implicite : E·U(n+1) = U(n) + s_1
- Maillage : nx = 100, mu = 1
- Comparaison des résultats avec le TP1
- Bonus : résolution de systèmes tridiagonaux par LU avec stockage diagonal

### TP3 — Méthodes itératives
- Implémentation de Jacobi, Gauss-Seidel et SOR (omega = 1.06) sous forme de Richardson généralisée
- Contrôle de convergence sur la norme 2 du résidu (epsilon = 1e-15)
- Application à l'équation de la chaleur stationnaire périodique :
  -d²u/dx² = sin(2*pi*x), avec intégrale de 0 à 1 de u(x)dx = 0
- Discrétisation centrée d'ordre 2, condition de périodicité et contrainte intégrale via méthode des trapèzes
- Bonus : détermination de la valeur optimale de omega pour SOR à 0.1 près

## Structure du projet (à adapter)

Equation-de-la-Diffusion-de-chaleur-1D/
├── TP1/
│   ├── explicite.py
│   └── ...
├── TP2/
│   ├── lu_factorization.py
│   ├── lu_solve.py
│   ├── implicite.py
│   └── ...
├── TP3/
│   ├── iterative_methods.py
│   ├── stationnaire.py
│   └── ...
├── requirements.txt
├── LICENSE
└── README.md

## Installation et utilisation

### Prérequis
- Python 3.x
- numpy, matplotlib (et éventuellement scipy)

### Installation
git clone https://github.com/dadokoita/Equation-de-la-Diffusion-de-chaleur-1D.git
cd Equation-de-la-Diffusion-de-chaleur-1D
pip install -r requirements.txt

### Exécution
python TP1/explicite.py
python TP2/implicite.py
python TP3/iterative_methods.py

(Adaptez les chemins et noms de scripts à votre arborescence réelle.)

## Résultats attendus

- TP1 : diffusion progressive de la chaleur depuis x=0 vers x=1 ; mise en évidence de l'instabilité pour mu > 0.5
- TP2 : résultats cohérents avec le TP1 mais stabilité inconditionnelle ; comparaison des temps de calcul
- TP3 : convergence des méthodes itératives, influence de omega sur la vitesse de convergence

## Références

- Cours LU3ME008 — Méthodes numériques 2
- TD 2.1 (LU), TD 3.1 et 3.2 (méthodes itératives)
- Numerical Recipes — schémas aux différences finies

## Licence

Ce projet est distribué sous licence MIT. Voir le fichier [LICENSE](LICENSE) pour plus de détails.

Copyright (c) 2025 KOÏTA DADO 
