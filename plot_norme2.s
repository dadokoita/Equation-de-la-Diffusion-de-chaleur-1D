set grid
set xlabel "k le nombre d'itérations"
set ylabel "Norme 2 du résidu"


set title "Norme 2 du résidu en fonction du nombre k d'itérations "


#plot 'norme2_SOR_Q2.dat' us 1:2 w l title "w opt = 1.06"

plot 'norme2_Jacobi.dat' w l title "Jacobi" 
replot 'norme2_GS.dat' w l title "Gauss-Siedel"
replot 'norme2_SOR.dat' w l title "SOR"

set term pngcairo
set output 'TP3_Q1.png'
rep
quit