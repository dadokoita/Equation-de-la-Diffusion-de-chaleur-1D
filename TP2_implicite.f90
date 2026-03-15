!! TP2 Q3, Q4 et Q5cProgramme principal pour la résolution schéma implicite
PROGRAM implicite

  USE lineaire
  IMPLICIT NONE

	INTEGER :: nmax, n, i, j, ok
	INTEGER,DIMENSION(5) :: imon, nmon
	REAL(dp) :: mu, dt
	REAL(dp), DIMENSION(5):: xmon, tmon
	REAL(dp), DIMENSION(nx):: U, U1, si, g, y, x
	REAL(dp), DIMENSION(nx,nx) :: E,UU,L
	
	!!! Initialisation 
	si=0._dp; U1=0._dp; e=0._dp; y=0._dp; x=0._dp; L=0._dp; U=0._dp; g=0_dp; UU=0._dp

	imon=0 ; nmon=0 
	xmon= (/0.1_dp, 0.2_dp, 0.25_dp, 0.5_dp, 0.75_dp/)
	tmon= (/0.2_dp, 0.4_dp, 0.6_dp, 0.8_dp, 2._dp/)
	
	!! Pas temporel et ordre de temps nmax
	dt=mu*h*h ; nmax=NINT(tfin/dt)
	
	PRINT*,"Soit le maillage suivant : le pas d'espace h=",h,"et le pas de temps dt",dt
	
	
	DO i=1,5 !!!! d'après le pas d'espace xi=i*h et de temps tn=n*dt
		imon(i)=NINT(xmon(i)/h)  ! indices en espace
		nmon(i)=NINT(tmon(i)/dt) ! indices en temps
	END DO
	
	!PRINT*, "Soit le vecteur imon :",imon
	

	!PRINT*, "Soit le vecteur nmon :", nmon
	

	CALL mat_tridiagonale(E,si,mu,"implicite")
	
	!!! Appel de procédure factorisation E = L*UU avec L matrice tridiagonale inférieure avec diagonale à l'unité et UU la matrice tridiagonale supérieure
	CALL decomp(E,L,UU)
	
	!! Ouverture de fichiers
  	!! Pour tracer l’évolution de u (en fonction de t) aux points xmon
  	!! Pour tracer les profils de u (en fonction de x) aux instants tmon
	OPEN(20, file='implicit_u_de_x.dat',form='formatted',iostat=ok)
	OPEN(30, file='implicit_u_de_t.dat',form='formatted',iostat=ok)
	
		DO n=0,nmax-1

			!!! Résolution du système par descente remontée de E*Un+1= g= Un+si
			g = U + si
			CALL descente(L,y,g)  !!!!descente L*y = g
			CALL remontee(UU,U1,y) !!! remontee U*x = y

    		!WRITE(*,fmt=*) (n+1)*dt,(u(imon(i)),i=1,5)
      		WRITE(30, fmt='(30E12.4)', iostat=ok) n*dt,(U(imon(i)),i=1,5)

			IF (ANY(n == nmon)) THEN
    			DO j = 1, nx
        			 WRITE(20,'(E12.5,1X,E12.5)') (j-1)*h, U(j) 
    			END DO
    			WRITE(20,'(A)') ''	
			END IF
        
      		U=U1
    	END DO
		
	CLOSE(20) ; CLOSE(30)
	
	
END PROGRAM implicite 
!!! gfortran -fdefault-real-8 -o TP2.exe modlin.f90 TP2.f90
!!! gfortran -fdefault-real-8 -o TP1.exe TP1.f90
!!! ./TP1.exe

!!! gfortran -o TP2.exe module_lineaire.f90 TP2_implicite.f90
!!! ./TP2.exe

!!  IF (ANY(n == tmon_idx)) THEN
     !! WRITE(30,*) ( (i-1)*h, U(i), i=1,nx )
!! END IF