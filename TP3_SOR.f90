!! Programme principal pour la Q2 du TP3
PROGRAM SOR

	USE lineaire

	IMPLICIT NONE
	INTEGER, PARAMETER :: n=3
	INTEGER :: i, j, ok,k
	!!INTEGER,DIMENSION(5) :: imon, nmon !! vecteurs indices sur xmon et tmon
	REAL(dp) :: norme2 !! 
	!!REAL(dp), DIMENSION(5):: xmon,tmon
	REAL(dp), DIMENSION(n):: U, U1, dU, b, r !! vecteurs Un, Uk+1, dUk+1, résidu et b
	REAL(dp), DIMENSION(n,n) :: A , M !!, D!!! , N, D, E, F !! Matrice tridiagonale pour résoudre le problème
	
	!! Initialisation
	M=0.0_dp !!; E=0._dp; F=0.0_dp,
    U=0.0_dp ; U1=0.0_dp ; dU=0.0_dp ; r=0.0_dp ;
	
    !! A=RESHAPE((/4.0_dp, -1.0_dp, 0.0_dp, -1.0_dp, 4.0_dp, -2.0_dp, 0.0_dp, -1.0_dp, 4.0_dp /), (/n,n/))
    !!b=(/3.0_dp, 4.0_dp, 6.0_dp/)
    !b=b/16.0_dp
	A=RESHAPE((/1.0_dp, 1.0_dp, 1.0_dp, 2.0_dp, 4.0_dp, 9.0_dp, 3.0_dp, 8.0_dp, 27.0_dp /), (/n,n/))
    b=(/12.0_dp, 26.0_dp, 60.0_dp/)
   !! DO i=1,n 
       !! DO j=1,n
           !! A(i,j)=i**j
        !!END DO 
    !!END DO


    CALL mat_splitting(A,M,"SOR")

	OPEN(70, file='norme2_SOR_Q2.dat',form='formatted',iostat=ok)

		DO k=0,kmax

			norme2=0.0_dp
			r=b-MATMUL(A,U)
			norme2=sqrt(dot_product(r,r)) !! Norme 2 du résidu
			
			IF (norme2 < eps) EXIT

			!!IF(MOD(k,kech)==0) THEN

	        !!	WRITE(60,fmt='(I6,E14.5)') k, norme2 ! norme2 (réel) désigne ici la norme du résidu
										   ! k (entier) désigne ici le nombre d'itérations
	    	!!ENDIF

			CALL descente(M,dU,r)
	    	U1=U+dU
			U=U1

			WRITE(70,fmt='(I6,E14.5)') k, norme2 ! norm_res désigne ici la norme du résidu
	
    	END DO 

	CLOSE(70)
	
END PROGRAM SOR

!!! Instruction compilation et excécution des fichiers  
!! gfortran -o SOR.exe module_lineaire.f90 TP3_SOR.f90
!!! ./SOR.exe

!!! Instruction traçage des courbes
!! gnuplot plot_norme2.s