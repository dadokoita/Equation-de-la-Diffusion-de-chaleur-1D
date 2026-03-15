!! Programme principal pour la Q1 du TP3
PROGRAM methodes_iter

	USE lineaire
	IMPLICIT NONE
	INTEGER, PARAMETER :: n=3
	INTEGER :: i, j, ok, k
	!!INTEGER,DIMENSION(5) :: imon, nmon !! vecteurs indices sur xmon et tmon
	REAL(dp) :: norme2 !! 
	!!REAL(dp), DIMENSION(5):: xmon,tmon
	REAL(dp), DIMENSION(n):: U, U1, dU, b, r  !! vecteurs Un, Uk+1, dUk+1, résidu et b
	REAL(dp), DIMENSION(n,n) :: A , M , D, E, F !! Matrice tridiagonale pour résoudre le problème
	
	!! Initialisation
	M=0.0_dp; U=0.0_dp ; U1=0.0_dp ; dU=0.0_dp ; r=0.0_dp
	
    A=RESHAPE((/4.0_dp, -1.0_dp, 0.0_dp, -1.0_dp, 4.0_dp, -2.0_dp, 0.0_dp, -1.0_dp, 4.0_dp /), (/n,n/))
    b=(/3.0_dp , 4.0_dp , 6.0_dp/)
    b=b/16.0_dp

	!! Ouverture de fichiers pour enregistrer 
	OPEN(40, file='norme2_Jacobi.dat',form='formatted',iostat=ok)
	OPEN(50, file='norme2_GS.dat',form='formatted',iostat=ok)
	OPEN(60, file='norme2_SOR.dat',form='formatted',iostat=ok)

		CALL mat_splitting(A,M,"Jacobi")
		!!M=D

		DO k=0,kmax

			norme2=0.0_dp
			r=b-MATMUL(A,U) !! affectation du vecteur résidu t.q r=b-A*U
			norme2=SQRT(DOT_PRODUCT(r,r)) !! Norme 2 du résidu
			
			IF (norme2 < eps) EXIT !! test sur la norme du résidu 

			!!IF(MOD(k,kech)==0) THEN

	        	!!WRITE(40,fmt='(I6,E14.5)') k, norme2 ! norme2 (réel) désigne ici la norme du résidu
										   ! k (entier) désigne ici le nombre d'itérations
	    	!!END IF

			!!CALL descente(M,dU,r)

			DO i=1 , n

				dU(i)=r(i)/M(i,i) !! La résolution par descente se fait plus simplement car M est une mat diagonale
				
			END DO

	    	U1=U+dU !! Affectation U(k+1)=U(k) + dU(k+1)
			U=U1

			WRITE(40,fmt='(I6,E14.5)') k, norme2 ! norm_res désigne ici la norme du résidu
	
    	END DO 

		PRINT*, "Soit pour la méthode de Jacobi, k itérations =",k ; CALL affiche_vec(U)

		CALL mat_splitting(A,M,"Gauss-Siedel") !! Appel procédure pour déterminer Matrice Splitting pour GS
		!!M=D+E !! Si la méthode en argument est Gauss_Siedel alors M_GS= D-E
		U=0.0_dp ; U1=0.0_dp ; dU=0.0_dp ; r=0.0_dp

		DO k=0,kmax

			norme2=0.0_dp
			r=b-MATMUL(A,U)
			norme2=sqrt(dot_product(r,r)) !! Norme 2 du résidu
			
			IF (norme2 < eps) EXIT

			!!IF(MOD(k,kech)==0) THEN

	        	!!WRITE(50,fmt='(I6,E14.5)') k, norme2 ! norme2 (réel) désigne ici la norme du résidu
										   ! k (entier) désigne ici le nombre d'itérations
	    	!!ENDIF

			CALL descente(M,dU,r)
	    	U1=U+dU
			U=U1

			WRITE(50,fmt='(I6,E14.5)') k, norme2 ! norm_res désigne ici la norme du résidu
			!!PRINT*,"Soit la norme 2 de r =", norme2, "k itérations ",k
	
    	END DO 
		PRINT*, "Soit pour la méthode de Gauss-Siedel, k itérations =",k ; CALL affiche_vec(U)

		CALL mat_splitting(A,M,"SOR") !! Appel procédure pour déterminer Matrice Splitting pour SOR
		U=0.0_dp ; U1=0.0_dp ; dU=0.0_dp ; r=0.0_dp

		DO k=0,kmax

			norme2=0.0_dp
			r=b-MATMUL(A,U)
			norme2=sqrt(dot_product(r,r)) !! Norme 2 du résidu
			
			IF (norme2 < eps) EXIT

			!!IF(MOD(k,kech)==0) THEN

	        	!!WRITE(50,fmt='(I6,E14.5)') k, norme2 ! norme2 (réel) désigne ici la norme du résidu
										   ! k (entier) désigne ici le nombre d'itérations
	    	!!END IF

			CALL descente(M,dU,r) !! résolution par descente M.dU(k+1)=r(k)
	    	U1=U+dU
			U=U1

			WRITE(60,fmt='(I6,E14.5)') k, norme2 ! norm_res désigne ici la norme du résidu
	
    	END DO 
		PRINT*, "Soit pour la méthode de SOR, k itérations =",k ; CALL affiche_vec(U)

	CLOSE(40); CLOSE(50); CLOSE(60)

  

	
END PROGRAM methodes_iter

!!! Instruction compilation et excécution des fichiers 
!!! gfortran -o Iter.exe module_lineaire.f90 TP3_Methodes_Iter.f90
!!! ./Iter.exe

!!! Instruction traçage des courbes
!! gnuplot plot_u_de_t.s
!! gnuplot plot_u_de_x.s