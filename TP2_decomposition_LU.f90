!! TP2 Q1 et Q2 Programme principal pour la décomposition A=LU et la résolution A.x=b
PROGRAM decomposition_LU

  USE lineaire
  IMPLICIT NONE


	INTEGER, PARAMETER :: n=4
	INTEGER :: i, j, ok
	REAL(dp), DIMENSION(n):: b, y, x
	REAL(dp), DIMENSION(n,n) :: A,L,U

  	A=0.0_dp ; L=0.0_dp ; U=0.0_dp ; b=0.0_dp; y=0.0_dp; x=0.0_dp

  	b(1)=1.0_dp !! le vecteur b a une valeur à i=1
	A = RESHAPE([2.0_dp, -1.0_dp,  0.0_dp,  0.0_dp,-1.0_dp,  2.0_dp, -1.0_dp,  0.0_dp, & 
    0.0_dp, -1.0_dp,  2.0_dp, -1.0_dp, 0.0_dp,  0.0_dp, -1.0_dp,  2.0_dp ], SHAPE=[n,n])
  
	!!A(1,1)=2.0_dp
	!!A(1,2)=-1.0_dp
	
	!!DO i=2,n-1 
		!!A(i,i)=2.0_dp  !!! Diagonale 
		!!A(i,i-1)=-1.0_dp ;  A(i,i+1)=-1.0_dp
	!!!END DO
	!!A(n,n-1)=-1.0_dp ; A(n,n)=2.0_dp
	
  
	CALL decomp (A,L,U) !! Appel de la procédure de décomposition

	!! Affichage des matrices
	PRINT*, "Soit la matrice L :"
	CALL affiche(L)

	PRINT*, "Soit la matrice U :"
	CALL affiche(U)

	!! Résolution du système A*x=b
	CALL descente(L,y,b) !!  Soit la descente L*y=b  pour avoir y
	CALL remontee(U,x,y) !!  Soit la descente U*x =y pour avoir x

	!! Affichage des résultats
	PRINT*, "Soit le système linéaire tel que:"
	PRINT*, "A : "
	CALL affiche(A)

	PRINT*, "x : "
	CALL affiche_vec(x)

	PRINT*, "b :"
	CALL affiche_vec(b)
	

END PROGRAM decomposition_LU

!!! gfortran -o decomp.exe module_lineaire.f90 TP2_decomposition_LU.f90
!!! ./decomp.exe