#ifndef module_lineaire
#define module_lineaire

#define NX 100

extern const double tfin;
extern const double h;

void matrice_tridiagonale(double m[NX][NX],double s[NX], const char *schema, double mu); 

void decomp(double A[NX][NX] , double L[NX][NX], double U[NX][NX]);

void descente(double l[NX][NX] , double y[NX], double b[NX]);

void remontee(double u[NX][NX] , double x[NX], double y[NX]);


#endif
