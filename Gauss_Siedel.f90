PROGRAM gauss_siedel

	USE lineaire
	IMPLICIT NONE
	INTEGER, PARAMETER :: n=3
	INTEGER :: nmax, n, i, j, ok,profil
	!!INTEGER,DIMENSION(5) :: imon, nmon !! vecteurs indices sur xmon et tmon
	!!REAL(dp) :: mu , dt !! 
	!!REAL(dp), DIMENSION(5):: xmon,tmon
	REAL(dp), DIMENSION(n):: U, U1, dU, b, r, l  !! vecteurs Un, Uk+1, dUk+1, résidu et b
	REAL(dp), DIMENSION(n,n) :: A , M !!, D!!! , N, D, E, F !! Matrice tridiagonale pour résoudre le problème
	
	!! Initialisation
	M=0.0_dp !!; E=0._dp; F=0.0_dp,
    U=0.0_dp ; U1=0.0_dp ; dU=0.0_dp ; r=0.0_dp ; l=0.0_dp
	
    A=RESHAPE((/4.0_dp, -1.0_dp, 0.0_dp, -1.0_dp, 4.0_dp, -2.0_dp, 0.0_dp, -1.0_dp, 4.0_dp /), (/n,n/))
    b=(/3.0_dp , 4.0_dp , 6.0_dp/)
    b=b/16.0_dp


    CALL mat_splitting(A,M,"Gauss-Siedel")

	OPEN(50, file='norme2_GS.dat',form='formatted',iostat=ok)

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

			!!! WRITE(50,fmt='(I6,E14.5)') k, norme2 ! norm_res désigne ici la norme du résidu
	
    	END DO 

	CLOSE(50)
	
END PROGRAM gauss_siedel

!!! Instruction compilation et excécution des fichiers  
!! gfortran -o GS.exe module_lineaire.f90 Gauss_Siediel.f90
!!! ./GS.exe

!!! Instruction traçage des courbes
!! gnuplot plot_u_de_t.s
!! gnuplot plot_u_de_x.s