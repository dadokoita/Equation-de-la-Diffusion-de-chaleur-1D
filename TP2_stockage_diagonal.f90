!! TP2 Q5 Programme principal pour le stockage diagonal
PROGRAM stockage_diagonal 

  USE lineaire
  IMPLICIT NONE

	INTEGER, PARAMETER :: n=4
	INTEGER :: i
	REAL(dp), DIMENSION(n):: b, y, x, u, v, l, a, c, d 
	
    !! Initialisation
  	a=0.0_dp ; l=0.0_dp ; u=0.0_dp ; b=0.0_dp; y=0.0_dp; x=0.0_dp
    v=0.0_dp ; d=0.0_dp ; c=0.0_dp 


  	b(1)=1.0_dp !! le vecteur b a une valeur à i=1

	c=(/-1.0_dp, -1.0_dp, -1.0_dp, 0.0_dp/) !! vecteur sur-diagonal
    a=(/0.0_dp, -1.0_dp, -1.0_dp, -1.0_dp/) !! vecteur sous-diagonal
    d=(/2.0_dp, 2.0_dp, 2.0_dp, 2.0_dp/) !! vecteur diagonal
    
	CALL decomp_stock_diag(a,d,c,u,v,l) !! Appel de la procédure de décomposition

	!! Affichage des vecteur
	PRINT*, "Soit le vecteur l :" !! sous diagonale de la matrice L
	CALL affiche_vec(l)

	PRINT*, "Soit le vecteur u :" !! u et v diagonales de la matrice tridiagonale supérieure U
	CALL affiche_vec(u)

    PRINT*, "Soit le vecteur v :"
	CALL affiche_vec(v)

	!! Résolution du système A*x=b par stockage diagonale
	CALL descente_stock_diag(l,y,b) !!  Soit la descente pour avoir y
	CALL remontee_stock_diag(u,v,y,x) !!  Soit la remontée  x

	!! Affichage des résultats
	PRINT*, "Soit le vecteur solution x :"
	CALL affiche_vec(x)

	
END PROGRAM stockage_diagonal

!!! gfortran -o stockage.exe module_lineaire.f90 TP2_stockage_diagonal.f90
!!! ./stockage.exe

