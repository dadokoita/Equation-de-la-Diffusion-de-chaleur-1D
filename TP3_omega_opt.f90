!! Programme principal pour la Q2 du TP3
PROGRAM omega_optimal

	USE lineaire

	IMPLICIT NONE
	INTEGER, PARAMETER :: n=3
   !! INTEGER :: n
	INTEGER :: i, j, ok,k
	!!INTEGER,DIMENSION(5) :: imon, nmon !! vecteurs indices sur xmon et tmon
	REAL(dp) :: norme2, dw, w !! omega qu'on cherche à optimiser à 0.1 près
	!!REAL(dp), DIMENSION(5):: xmon,tmon
	REAL(dp), DIMENSION(n):: U, U1, dU, b, r !! vecteurs Un, Uk+1, dUk+1, résidu et b
    !!REAL(dp), DIMENSION(n) :: 
	REAL(dp), DIMENSION(n,n) :: A , M , D, E, F !! Matrice tridiagonale pour résoudre le problème
	
	!! Initialisation
	M=0.0_dp ; E=0._dp; F=0.0_dp; D=0.0_dp
    U=0.0_dp ; U1=0.0_dp ; dU=0.0_dp ; r=0.0_dp ; dw= 0.01_dp ; w=0.0_dp
	
    A=RESHAPE((/1.0_dp, 1.0_dp, 1.0_dp, 2.0_dp, 4.0_dp, 9.0_dp, 3.0_dp, 8.0_dp, 27.0_dp /), (/n,n/))
    b=(/12.0_dp, 26.0_dp, 60.0_dp/)

   !! DO i=1,n 
       !! DO j=1,n
           !! A(i,j)=i**j
        !!END DO 
    !!END DO
	
    DO i = 1 , n
        D(i,i) = A(i,i) !! D la matrice diagonale
    END DO

    E(2,1) = A(2,1) ; F(1,2) = A(1,2) 
    DO i=2 , n-1
        E(i,i-1)= A(i,i-1) ; F(i,i+1)=A(i,i+1) !!-E matrice tridiagonale inférieure et -F la matrice tridiagonale supérieure
    END DO
    E(n,n-1)=A(n,n-1) ; F(n,n)=A(n,n) !! Ne pas oublier les premières valeurs et dernières

	OPEN(90, file="fonction_de_omega.dat",form='formatted',iostat=ok)


		DO WHILE (w < 2.0_dp )
            w = w + dw
            M=(D/w) + E !! 
            U=0.0_dp ; U1=0.0_dp ; dU=0.0_dp ; r=0.0_dp !! remise à zéro car il faut garder la même condition initiale

            DO k=0,kmax

			    norme2=0.0_dp
			    r=b-MATMUL(A,U)
			    norme2=sqrt(dot_product(r,r)) !! Norme 2 du résidu
			
			    IF (norme2 < 1.0_dp*10.0_dp**(-3)) EXIT

			    CALL descente(M,dU,r)
	    	    U1=U+dU
			    U=U1
	
            END DO 

            WRITE(90,fmt=*) w , k !! Soit k_eps = f(omega)


        END DO 

	CLOSE(90)
	
END PROGRAM omega_optimal


!!! Instruction compilation et excécution des fichiers  
!! gfortran -o omega_opt.exe module_lineaire.f90 TP3_omega_opt.f90
!!! ./omega_opt.exe

!!! Instruction traçage des courbes
!! gnuplot omega_optimal.s