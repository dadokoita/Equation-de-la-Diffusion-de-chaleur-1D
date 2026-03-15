MODULE lineaire
	IMPLICIT NONE
    !! Paramètres fixés dans le fichier module
    !! Définit double précision avec SELECTED_REAL_KIND, nous aurions pu déclarer les float avec REAL(8)
    INTEGER, PARAMETER :: dp = SELECTED_REAL_KIND(15, 307)  
    INTEGER, PARAMETER :: nx=100 , kmax=1000, kech=10 !! ordre nx, kmax nombre max itérations
    !! Déclaration temps final et pas spatial pour définir le maillage 
    REAL(dp), PARAMETER :: tfin=2.5_dp, h=1.0_dp/nx, mu =0.5_dp
    !! Déclaration en double précision du paramètre PI=ACOS(-1)
    REAL(dp), PARAMETER :: PI=ACOS(-1.0_dp) 
    !! Déclaration en double précision du paramètre epsilon et omega pour la résolution SOR
    REAL(dp), PARAMETER :: eps = 1.0_dp*10.0_dp**(-15) , omega = 1.06_dp !! Paramètre de relaxation t.q ω ∈]0;2[

	CONTAINS


    !! Ouverture d'un fichier maillage
   !! SUBROUTINE maillage_schema(n,tfinal,mu_p)
        !!INTEGER, INTENT(INOUT) :: n
        !!REAL(dp), INTENT(INOUT) :: tfinal,mu_p
        !!NTEGER :: iostat

       !! OPEN(30, file="maillage.dat",form='formatted',iostat=ok)
           !! READ(30, iostat=ok) n , tfinal,  mu_p
        !!CLOSE(30)

    !!END SUBROUTINE maillage_schema

    !! Procédure pour la matrice tridiagonale de la résolution instationnaire TP1 , TP2 & TP3
	SUBROUTINE mat_tridiagonale(M,s,mu,schema)
	REAL(dp), DIMENSION(:) , INTENT(INOUT):: s !! vecteur
	REAL(dp), DIMENSION(:,:), INTENT(INOUT) :: M !! Matrice tridiagonale
	REAL(dp), INTENT(IN) :: mu 
	INTEGER :: n,i,j
	CHARACTER(LEN=*), INTENT(IN) :: schema !! chaine de caractères qui donne le type de schéma

	n = SIZE(M,1) !! dimension de la matrice M
	s=0.0_dp
	IF(schema=="explicite") THEN !! Si schéma explicite on a C 
		s(1)=mu
		M(1,1)=1.0_dp-(2.0_dp*mu)
		M(1,2)=mu
	
		DO i=2,n-1 !! Soit la matrice tridiagonale pour la résolution du schéma explicite

			M(i,i)=1.0_dp-(2.0_dp*mu)
			M(i,i-1)=mu; M(i,i+1)=mu
		END DO

		M(n,n-1)=2.0_dp*mu ; M(n,n)=1.0_dp-(2.0_dp*mu)
	END IF

	IF(schema=="implicite") THEN !! si schéma implicite on a E
		s(1)=mu !!!! le vecteur s a une valeur à i=1
		M(1,1)=1.0_dp+(2.0_dp*mu)
		M(1,2)=-1.0_dp*mu
	
		DO i=2,n-1 !!!  Soit la matrice tridiagonale pour la résolution du schéma implicite

			M(i,i)=1.0_dp+(2.0_dp*mu)  !!! Diagonale 
			M(i,i-1)=-1.0_dp*mu;  M(i,i+1)=-1.0_dp*mu 
		END DO

		M(n,n-1)=-2.0_dp*mu ; M(n,n)=1.0_dp+(2.0_dp*mu) !!!! Nous n'oublions pas les 2 dernieres valeurs de la matrice
	END IF 


    IF (schema=="periodique") THEN 

        M(1,1)=4.0_dp ; M(1,2)=1.0_dp

	    
		M(1,3:nx)=2.0_dp
	    
	    DO i=2,n-1 !!!  Soit la matrice tridiagonale pour la résolution du schéma implicite

		M(i,i)=2.0_dp  !!! Diagonale 
		M(i,i-1)=-1.0_dp;  M(i,i+1)=-1.0_dp 
	    END DO

	    M(nx,1)=-1.0_dp; M(nx,nx-1)=-1.0_dp ; M(nx,nx)=2.0_dp
    END IF
	
	END SUBROUTINE mat_tridiagonale

    !! TP2 Q2 Résolution système A*x=b
    !! Procedure de factorisation A=LU
	SUBROUTINE decomp(A,L,U)
    REAL(dp), DIMENSION (:, :), INTENT(IN)    :: A !! Matrice A d'entrée
    REAL(dp), DIMENSION (:, :), INTENT(OUT)   :: L, U !! Matrice L diagonale inf et matrice U diagonale supérieure
    INTEGER         :: i, j, k, n
    REAL(dp)            :: s !! s la somme intermédiaire de pour L et U
    
    n = SIZE(A,1) !! dimension de la matrice A
    s = 0.0_dp 

    DO j=1,n
        L(j,j)=1.0_dp !! La diagonale de la matrice L à 1. d'où Ljj=1.

        DO i=1,j  
          s = 0.0_dp !! on remet la somme inter à 0

            DO k=1,i-1
                s=s+L(i,k)*U(k,j)
            END DO

            U(i,j)=A(i,j)-s !! Affection des Uij à la valeur de Aij-s avec s la somme inter
        END DO

        DO i=j+1,n ! ! Boucle sur les indice i=j+1 à n pour 
          s = 0.0_dp !! somme inter reintialisée

            DO k=1,j-1 ! Boucle sur les indice k=1 à j-1 dans la boucle sur les indice i=j+1 à n pour 
                s=s+L(i,k)*U(k,j)
            END DO

            L(i,j)=(A(i,j)-s)/U(j,j)
        END DO

    END DO
	END SUBROUTINE decomp


    !! Procédure de la descente t.q L*y=b
	SUBROUTINE descente(L,y,b)
    REAL(dp), DIMENSION (:, :), INTENT(IN)   :: L
    REAL(dp), DIMENSION (:), INTENT(IN)      :: b
    REAL(dp), DIMENSION (:), INTENT(OUT)     :: y
    INTEGER         :: i, j, n
    REAL(dp)           :: s
    
    n = SIZE(L,1)
    

    DO i = 1,n !! Boucle sur les lignes

         s = 0.0_dp ! initialisation de la somme intermédiaire à 0 
         DO j = 1, i-1 !! sur les colonnes des indices 1 à la (i-1)ème ligne de la matrice L 

            s = s + L(i,j) * y(j) 
         END DO

         y(i)= (b(i) - s) / L(i,i) !! Défintion du vecteur y par la descente

    END DO
	END SUBROUTINE descente
  
    !! Procédure de la remontée t.q U*x=y
	SUBROUTINE remontee(U,x,y)
    REAL(dp), DIMENSION (:, :), INTENT(IN)    :: U !! Matrice tridiagonale supérieur
    REAL(dp), DIMENSION (:), INTENT(IN)       :: y !! vecteur y définie par la descente
    REAL(dp), DIMENSION (:), INTENT(OUT)      :: x !! vecteur x à définir
    INTEGER         :: i, j, n
    REAL(dp)            :: s
    
    n = SIZE(U,1)
    DO i = n, 1, -1 !! boucle de n à 1 avec un pas -1

      s = 0.0_dp  ! initialisation de la somme intermédiaire à 0 
      DO j= i+1, n !! sur les colonnes des indices (i+1)ème à n ligne de la matrice U

        s = s + U(i,j) * x(j)
      END DO

        x(i)= (y(i) - s) / U(i,i) !! Affectaion de x(i) par remontée
    END DO
	END SUBROUTINE remontee



    !! Q5 Résolutions de systèmes tridiagonaux par décomposition LU stockage diagonal
    !! Procédure de décomposition stockage diagonal
    SUBROUTINE decomp_stock_diag(a,d,c,u,v,l)
        REAL(dp), DIMENSION(:),INTENT(IN) :: a,d,c
        REAL(dp), DIMENSION(:), INTENT(OUT) :: u, v,l
        INTEGER         :: i, n
        !REAL(dp)            :: s 
    
        n = SIZE(a,1) !! dimension de la matrice A
       ! s = 0.0_dp !!!! s la somme intermédiaire de pour L et U

        u(1)=d(1) ; v(1)=c(1)

        DO i=2 , n

            l(i)=a(i)/u(i-1)
            u(i)=d(i) - (l(i)*v(i-1))
            v(i)=c(i)
        END DO

    END SUBROUTINE decomp_stock_diag

    !! Procédure de la descente 
	SUBROUTINE descente_stock_diag(l,y,b)
    REAL(dp), DIMENSION (:), INTENT(IN)      :: b,l
    REAL(dp), DIMENSION (:), INTENT(OUT)     :: y
    INTEGER         :: i, n
    
    
    n = SIZE(l,1)

    y(1)=b(1) !! à i=1 y1 = b1
    DO i = 2,n 

        y(i)= b(i) - ( l(i)*y(i-1) ) !! Défintion du vecteur y par la descente

    END DO
    CALL affiche_vec(y)
	END SUBROUTINE descente_stock_diag


    !! Procédure de la remontée 
	SUBROUTINE remontee_stock_diag(u,v,y,x)
    REAL(dp), DIMENSION (:), INTENT(IN)      :: u,v,y
    REAL(dp), DIMENSION (:), INTENT(OUT)     :: x
    INTEGER         :: i, n
    
    n = SIZE(u,1)

    x(n)=y(n)/u(n) !! à i=n, x(n) = y(n)/u(n)
    !PRINT*,x(n)
    DO i = n-1 , 1 , -1 

        x(i)=( y(i) - ( v(i)*x(i+1) ) )/ u(i) !! Défintion du vecteur y par la descente
    
    END DO
    
	END SUBROUTINE remontee_stock_diag




    

    !! Affichage d'une matrice A de dimensions nl x nc
    SUBROUTINE affiche (M)
    REAL(dp), DIMENSION (:, :), INTENT(IN)	:: M
    INTEGER 		:: i, j, nl, nc 

	nl = SIZE(M,1)
	nc = SIZE(M,2)  
	DO i=1, nl

     WRITE (*,fmt='(30E12.4)') (M(i,j), j=1, nc)

	END DO
	PRINT *
    END SUBROUTINE affiche

    ! Affichage sur une ligne d'un vecteur x de dimension n 
    SUBROUTINE affiche_vec (x)
	REAL(dp), DIMENSION (:), INTENT(IN)	:: x
	INTEGER 		:: i,n
	n = SIZE(x)

	WRITE (*,fmt='(30E12.4)') (x(i), i=1, n)

	PRINT *
    END SUBROUTINE affiche_vec

!! ROUTINES POUR LE TP3 Méthodes Itératives

    SUBROUTINE mat_splitting(A,M,methode)
    CHARACTER(LEN=*), INTENT(IN) :: methode
    REAL(dp), DIMENSION(:,:), INTENT(IN) :: A
    REAL(dp), DIMENSION(:,:), INTENT(INOUT) :: M !! mat pour slitting t.q A=M-N
    REAL(dp),ALLOCATABLE, DIMENSION(:,:)  :: D, F,E !! D la mat diagonale, -E mat tridiagonale inférieure , -F mat tridiagonale supérieure t.q A=D-E-F
    INTEGER :: i, n

        M=0.0_dp !! remise à zéro à chaque appel de la routine
        n = SIZE(M,1)

        ALLOCATE( D(n,n),E(n,n), F(n,n) )
        D=0.0_dp ; F=0.0_dp ; E=0.0_dp 
        

        DO i = 1 , n
            D(i,i) = A(i,i) !! D la matrice diagonale
        END DO

        E(2,1) = A(2,1) ; F(1,2) = A(1,2) 
        DO i=2 , n-1
            E(i,i-1)= A(i,i-1) ; F(i,i+1)=A(i,i+1) !!-E matrice tridiagonale inférieure et -F la matrice tridiagonale supérieure
        END DO
        E(n,n-1)=A(n,n-1) ; F(n,n)=A(n,n) !! Ne pas oublier les premières valeurs et dernières

        IF (methode=="Jacobi") THEN
            M=D !! Si la méthode en argument est Jacobi alors M_Jacobi= D
        END IF

        IF (methode=="Gauss-Siedel") THEN
            M=D+E !! Si la méthode en argument est Gauss_Siedel alors M_GS= D-E
        END IF

         IF (methode=="SOR") THEN
            M=(D/omega)+E !! Si la méthode en argument est SOR alors M_SOR= (D/ω)-E où ω ∈]0;2[
        END IF

        DEALLOCATE(D,F,E)
    END SUBROUTINE mat_splitting

    SUBROUTINE vect_b(b)
    REAL(dp), DIMENSION (:), INTENT(INOUT)	:: b
    REAL(dp) :: f
    INTEGER :: i,n
    !!REAL(dp) :: hx
        n=SIZE(b)
        !!hx=1.0_dp/n
        DO i=1, n
            f=SIN(2*PI*(i*h))  !! f(xi)= SIN(2*PI*i*h) avec l'approximation xi=i*h
            b(i)=h**2*f !! vecteur b(x)=h**2*f(x)
        
        END DO

    END SUBROUTINE vect_b


END MODULE lineaire




!! Nous souhaitons compiler en double précision, nous avons utiliser un paramètre dp lors des déclaration de variables , paramètres et tableaux
!! Nous pouvons directement  écrire dans le terminal gfortran -o puissance_iteree_double -fdefault-real-8 -fdefault-double-8 TP1_mod_vp.f90 TP1_vp.f90
!! Or j'ai utilisé selected_real_kind(15, 307) que j'ai obtenu via une source sur la bibliothèque fortran qui n'est pas dans le memento 
!! Source : https://fortranwiki.org/fortran/show/Real+precision 

