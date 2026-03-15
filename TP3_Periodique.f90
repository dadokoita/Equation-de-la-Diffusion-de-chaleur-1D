!! Programme principal pour la Q3 du TP3
PROGRAM periodique

	USE lineaire
	IMPLICIT NONE
	
	INTEGER :: i, j, ok,k
	REAL(dp) :: norme2, dw, w !! omega qu'on cherche à optimiser à 0.1 près
	REAL(dp), DIMENSION(nx):: U, U1, dU, b, r !! vecteurs Un, Uk+1, dUk+1, résidu et b
	REAL(dp), DIMENSION(nx,nx) :: A , M , D, E !!!, F !! Matrice tridiagonale pour résoudre le problème
	
	!! Initialisation
	M=0.0_dp ; E=0._dp; D=0.0_dp; A=0.0_dp; b=0.0_dp; !!F=0.0_dp; 
    U=0.0_dp ; U1=0.0_dp ; dU=0.0_dp ; r=0.0_dp


	CALL mat_tridiagonale(A,b,mu,"periodique")

	CALL vect_b(b)

	CALL affiche_vec(b)

	!! Ouverture de fichiers pour enregistrer 
	OPEN(55, file='Unum_Jacobi.dat',form='formatted',iostat=ok)
	OPEN(65, file='Unum_GS.dat',form='formatted',iostat=ok)
	OPEN(75, file='Unum_SOR.dat',form='formatted',iostat=ok)

		CALL mat_splitting(A,M,"Jacobi")

		DO k=0,kmax

			norme2=0.0_dp
			r=b-MATMUL(A,U) !! affectation du vecteur résidu t.q r=b-A*U
			norme2=SQRT(DOT_PRODUCT(r,r)) !! Norme 2 du résidu
			
			IF (norme2 < eps) EXIT !! test sur la norme du résidu 

			DO i=1 , nx

				dU(i)=r(i)/M(i,i) !! La résolution par descente se fait plus simplement car M est une mat diagonale
				
			END DO

	    	U1=U+dU !! Affectation U(k+1)=U(k) + dU(k+1)
			U=U1
	
    	END DO 

		DO i=1, nx 
			WRITE(55,fmt='(30E12.4)') i*h, U(i) !! Ecriture dans le fichier 
		END DO 
		!!PRINT*, "Soit pour la méthode de Jacobi, k itérations =",k ; CALL affiche_vec(U)

		CALL mat_splitting(A,M,"Gauss-Siedel") !! Appel procédure pour déterminer Matrice Splitting pour GS
		!!M=D+E !! Si la méthode en argument est Gauss_Siedel alors M_GS= D-E
		U=0.0_dp ; U1=0.0_dp ; dU=0.0_dp ; r=0.0_dp

		DO k=0,kmax

			norme2=0.0_dp
			r=b-MATMUL(A,U)
			norme2=sqrt(dot_product(r,r)) !! Norme 2 du résidu
			
			IF (norme2 < eps) EXIT

			
			CALL descente(M,dU,r)
	    	U1=U+dU
			U=U1
	
    	END DO 
		!!PRINT*, "Soit pour la méthode de Gauss-Siedel, k itérations =",k ; CALL affiche_vec(U)

		DO i=1, nx 
			WRITE(65,fmt='(30E12.4)') i*h, U(i) !! Ecriture dans le fichier 
		END DO 

		CALL mat_splitting(A,M,"SOR") !! Appel procédure pour déterminer Matrice Splitting pour SOR
		U=0.0_dp ; U1=0.0_dp ; dU=0.0_dp ; r=0.0_dp

		DO k=0,kmax

			norme2=0.0_dp
			r=b-MATMUL(A,U)
			norme2=sqrt(dot_product(r,r)) !! Norme 2 du résidu
			
			IF (norme2 < eps) EXIT !! Test sur la norme du résidu

			CALL descente(M,dU,r) !! résolution par descente M.dU(k+1)=r(k)
	    	U1=U+dU
			U=U1
	
    	END DO 
		!! PRINT*, "Soit pour la méthode de SOR, k itérations =",k ; CALL affiche_vec(U)

		!! Ecriture dans le fichier de données
		DO i=1, nx 
			WRITE(75,fmt='(30E12.4)') i*h, U(i) !! Ecriture dans le fichier 
		END DO 

	CLOSE(55); CLOSE(65); CLOSE(75)


END PROGRAM periodique 
!!! Instruction compilation et excécution des fichiers  
!! gfortran -o periodique.exe module_lineaire.f90 TP3_Periodique.f90
!!! ./periodique.exe

!!! Instruction traçage des courbes
!! gnuplot U_num_TP3.s