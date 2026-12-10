# Équation de la Chaleur 1D — TP Méthodes Numériques (LU3ME008)

## 📝 Description
Ce projet contient les codes sources des travaux pratiques du module **LU3ME008 — Mathématiques/Méthodes numériques 2**. 
L'objectif est de résoudre numériquement l'**équation de la chaleur instationnaire 1D** adimensionnée :
\[
 \frac{\partial u}{\partial t} = \frac{\partial^2 u}{\partial x^2} 
\]
avec les conditions initiales et aux limites spécifiques à chaque TP (Dirichlet, Neumann, conditions périodiques).

Le projet couvre trois grands axes :
1. **TP1** : Résolution par schéma explicite (différences finies).
2. **TP2** : Résolution par schéma implicite (factorisation LU, stockage plein et diagonal).
3. **TP3** : Résolution par méthodes itératives (Jacobi, Gauss-Seidel, SOR) pour l'équation stationnaire périodique.

Les programmes sont écrits en **Fortran 90**. Les résultats (fichiers `.dat`) sont tracés à l'aide de scripts **Gnuplot** (`.s`).

## 📂 Structure du projet

Le dépôt contient les fichiers suivants (classés par utilité) :

### 1. Programmes principaux (Fortran)
- **`TP1_explicite.f90`** (ou `tp1explicite.f90`) : Solveur du schéma explicite (TP1).
- **`TP2_decomposition_LU.f90`** : Procédure de factorisation LU pour matrices pleines.
- **`TP2_implicite.f90`** : Solveur du schéma implicite utilisant la factorisation LU (TP2).
- **`TP2_stockage_diagonal.f90`** : Solveur implicite avec stockage tridiagonal (TP2, question bonus).
- **`TP3_Methodes_Iter.f90`** : Implémentation de Jacobi, Gauss-Seidel et SOR.
- **`TP3_Periodique.f90`** : Résolution de l'équation stationnaire avec conditions périodiques (TP3).
- **`TP3_SOR.f90`** et **`TP3_omega_opt.f90`** : Recherche de la valeur optimale de \(\omega\) pour la méthode SOR.
- **`Gauss_Siedel.f90`**, **`testsor.f90`** : Programmes de test pour les méthodes itératives.

### 2. Modules partagés
- **`module_lineaire.f90`** : Module Fortran contenant les sous-programmes mathématiques (LU, résolutions).
- **`module_lineaire.c`** et **`module_lineaire.h`** : Équivalents ou interfaces en langage C.

### 3. Scripts de tracé (Gnuplot)
- **`plot_u_de_x.s`** : Trace les profils spatiaux \(u(x)\) aux instants donnés.
- **`plot_u_de_t.s`** : Trace l'évolution temporelle \(u(t)\) aux points d'observation.
- **`plot_norme2.s`** : Trace la convergence (norme 2 du résidu) des méthodes itératives.
- **`trace.s`**, **`test.s`**, **`U_num_TP3.s`** : Scripts de tracé auxiliaires.

### 4. Fichiers de données (générés par les programmes)
- **`explicit_u_de_x.dat`**, **`explicit_u_de_t.dat`** : Données du TP1.
- **`norme2_Jacobi.dat`**, **`norme2_GS.dat`**, **`norme2_SOR.dat`** : Historique de convergence (TP3).
- **`Unum_Jacobi.dat`**, **`Unum_GS.dat`**, **`Unum_SOR.dat`** : Solutions numériques (TP3).
- **`mailage.dat`**, **`fonction_de_omega.dat`** : Données de maillage et d'étude de \(\omega\).
- **`TP3_Q2.png`**, **`TP3_Q3.png`** : Captures d'écran des résultats tracés.

### 5. Exécutables et Archives
- Fichiers `.exe` (`TP1.exe`, `Iter.exe`, `SOR.exe`, etc.) : Binaires compilés (Windows).
- **`TP Num G2A 3805128.7z`** : Archive de sauvegarde du projet.

## 🛠️ Compilation et Exécution

### Prérequis
- Un compilateur **Fortran 90** (ex: `gfortran`).
- **Gnuplot** installé sur votre système pour visualiser les graphiques.
- (Optionnel) Un compilateur C (`gcc`) pour les fichiers `.c`.

### Compilation
Pour compiler les programmes, ouvrez un terminal à la racine du projet et utilisez `gfortran`. Par exemple :
```bash
# Compilation du TP1
gfortran module_lineaire.f90 TP1_explicite.f90 -o TP1.exe

# Compilation du TP2
gfortran module_lineaire.f90 TP2_decomposition_LU.f90 TP2_implicite.f90 -o TP2.exe

# Compilation du TP3
gfortran module_lineaire.f90 TP3_Methodes_Iter.f90 -o TP3.exe

./TP1.exe
./TP2.exe
./TP3.exe

gnuplot plot_u_de_x.s
gnuplot plot_u_de_t.s
gnuplot plot_norme2.s
```
## Références
Cours et TD LU3ME008 — Mathématiques/Méthodes numériques 2.
Numerical Recipes — Schémas aux différences finies.
Documentation Fortran 90 et Gnuplot.

##  Résultats
Les profils de température montrent la diffusion de la chaleur.

Les courbes de convergence (norme 2) illustrent l'efficacité des méthodes itératives (Jacobi, Gauss-Seidel, SOR) et l'influence du paramètre de relaxation ω

Les résultats numériques (TP1 vs TP2) sont comparés pour valider la stabilité et la précision des schémas.

## Licence

MIT License

Copyright (c) 2025 dadokoita

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
