#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "module_lineaire.h"


const double tfin=2.5;
const double h=1./NX;

void matrice_tridiagonale(double m[NX][NX],double s[NX], const char *schema, double mu) {


    for (int i = 0; i < NX; i++) {
        s[i] = 0.0;
        for (int j = 0; j < NX; j++) {
            m[i][j] = 0.0;
        }
    }

    if (strcmp(schema, "explicite") == 0) {
        s[0]=mu ;
		m[0][0]=1.0-(2.0*mu) ;
		m[0][1]=mu ;

        for (int i = 1; i < NX-1; i++) {
            m[i][i]=1.0-(2.0*mu);
		    m[i][i-1]=mu; 
            m[i][i+1]=mu;  
        }

       m[NX-1][NX-2]=2.0*mu ; 
       m[NX-1][NX-1]=1.0-(2.0*mu);
    }

    if (strcmp(schema, "implicite") == 0) {
        s[0]=-1.0*mu ;
		m[0][0]=1.0+(2.0*mu) ;
		m[0][1]=-1.0*mu ;

        for (int i=1; i < NX-1; i++) {
            m[i][i]=1.0+(2.0*mu);
		    m[i][i-1]=-1.0*mu; 
            m[i][i+1]=-1.0*mu;  
        }

       m[NX-1][NX-2]=-2.0*mu ; 
       m[NX-1][NX-1]=1.0+(2.0*mu);
    }	
	
}

void decomp(double a[NX][NX] , double l[NX][NX], double u[NX][NX]) {

    double s=0.0;

    for (int j = 0; j < NX; j++) {

        l[j][j] = 1.0;

        for (int i = 0; i < j; i++) {
            s=0.0;

            for (int k = 0; k < i ; k++) {
                s=s+l[i][k]*u[k][j];
            }
            
            u[i][j]=a[i][j]-s;
        }


        for (int i = j+1; i < NX; i++) {
            s=0.0;

            for (int k = 0; k < j; k++) {
                s=s+l[i][k]*u[k][j];
            }
            
            l[i][j]= (a[i][j]-s)/u[j][j];
    
        }
        
    }

}

void descente(double l[NX][NX] , double y[NX], double b[NX]) {

    double s;
    for ( int i = 0; i < NX; i++) {

        s = 0.0 ; /* initialisation de la somme intermédiaire à 0 */

        for (int j = 0; j < i; j++) {  /* sur les colonnes des indices 1 à la (i-1)ème ligne de la matrice L L[i][i]  Défintion du vecteur y par la descente*/
            s = s + L[i][j]  *  y[j];  
        }
        
        y[i]= (b[i] - s) / L[i][i] ; 
    }
    
         
}

void remontee(double u[NX][NX] , double x[NX], double y[NX]) { 

    double s;
    for (int i = NX-1; i >= 0; i--) /*boucle de n à 1 avec un pas -1*/
    {
        s = 0.0 ;/* initialisation de la somme intermédiaire à 0 */
        for (int j=i+1; j < NX; j++)
        {
            s = s + u[i][j]*x[j]; /*sur les colonnes des indices (i+1)ème à n ligne de la matrice U*/
        }
        
        x[i]= (y[i] - s) / u[i][i] /*Affectaion de x(i) par remontée*/
    }
    

}