PROGRAM explicite

	!!USE lineaire
	IMPLICIT NONE

	INTEGER :: nmax, n, i, j, ok,profil
	INTEGER,DIMENSION(5) :: imon, nmon !! vecteurs indices sur xmon et tmon
	REAL(dp) :: mu , dt !! 
	REAL(dp), DIMENSION(5):: xmon,tmon
	REAL(dp), DIMENSION(nx):: U, U1, se !! vecteurs Un, Un+1 et se de la résolution schéma explicite
	REAL(dp), DIMENSION(nx,nx) :: C !! Matrice tridiagonale pour résoudre le problème
	
	!! Initialisation
	se=0.0_dp; U=0.0_dp; U1=0.0_dp; C=0._dp; profil=0
	imon=0 ; nmon=0 
	xmon= (/0.1_dp, 0.2_dp, 0.25_dp, 0.5_dp, 0.75_dp/)
	tmon= (/0.2_dp, 0.4_dp, 0.6_dp, 0.8_dp, 2._dp/)
	
	!! Affectation des variable pour le maillage 
	READ* ,"Saisir le paramètre μ =",mu

	!! Pas temporel et ordre de temps nmax
	dt=mu*h*h ; nmax=NINT(tfin/dt)
	
	PRINT*,"Soit le maillage suivant : le pas d'espace h=",h,"et le pas de temps dt",dt
	
	DO i=1,5 !! D'après le pas d'espace xi=i*h et de temps tn=n*dt 

		imon(i)=NINT(xmon(i)/h)  !! indices en espace
		nmon(i)=NINT(tmon(i)/dt) !! indices en temps
	END DO
	
	!!PRINT*, "Soit le vecteur imon :"
	!!PRINT*, imon

	!!PRINT*, "Soit le vecteur nmon: "
  	!!PRINT*, nmon
	
	!! Appel de procédure qui donne : C la matrice tridiagonale d’ordre nx, et se le vecteur à nx composantes 
	!CALL mat_tridiagonale(C,se,mu,"explicite")
	se(1)=mu
	C(1,1)=1.0_dp-(2.0_dp*mu)
	C(1,2)=mu
	
	DO i=2,n-1 !! Soit la matrice tridiagonale pour la résolution du schéma explicite

		C(i,i)=1.0_dp-(2.0_dp*mu)
		C(i,i-1)=mu; C(i,i+1)=mu
	END DO

	C(n,n-1)=2.0_dp*mu ; C(n,n)=1.0_dp-(2.0_dp*mu)

	!!IF (nx==10) THEN
		!!PRINT*, "Soit la matrice C :"
		!!CALL affiche(C)

		!!PRINT*, "Soit le vecteur se :"
		!!CALL affiche_vec(se)
	!!END IF 
	
  !! Ouverture de fichier 
  
  
	OPEN(11, file='explicit_u_de_x.dat',form='formatted',access="stream") !! Pour tracer les profils de u (en fonction de x) aux instants tmon
	OPEN(10, file='explicit_u_de_t.dat',form='formatted',iostat=ok) !! Pour tracer l’évolution de u (en fonction de t) aux points xmon
	
		DO n=0,nmax-1 !! Boucle pour effectuer la résolution
		
			WRITE(10, fmt='(30E12.4)', iostat=ok) n*dt,(U(imon(i)),i=1,5) !! Ecriture dans le fichier données

			IF (ANY(n == nmon)) THEN
    			DO j = 1, nx
        			 WRITE(11,'(E12.5,1X,E12.5)') (j-1)*h, U(j) 
					!WRITE(11,'(1X,1P,E12.5,1X,E12.5)') (j-1)*h, U(j)
    			END DO
				!IF(n /= nmon(5)) THEN
    				WRITE(11,'(A)') ''

				!END IF 
				
			END IF

			U1=MATMUL(C,U) + se !! Affectation Un+1 t.q Un+1=C*U + se avec MATMUL pour le produit matriciel de C et U
			U=U1 !! Affectation de Un+1 à Un pour le tour suivant

		END DO
		
	CLOSE(10) ; CLOSE(11) !! Fermerture de fichiers

	
END PROGRAM explicite

!!! Instruction compilation et excécution des fichiers 
!!! gfortran -fdefault-real-8 -o TP1.exe TP1.f90 (à ne pas utiliser vu que nos vaariables sont déja déclarées en DP) 

!! gfortran -o TP1.exe module_lineaire.f90 TP1_explicite.f90
!!! ./TP1.exe

!!! Instruction traçage des courbes
!! gnuplot plot_u_de_t.s
!! gnuplot plot_u_de_x.s