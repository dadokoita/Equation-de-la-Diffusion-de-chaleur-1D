set grid
set ylabel "x"
set xlabel "u(x)"


set title "Solution numérique u(x) l'Equation de la chaleur stationnaire 1D avec source sinusoidale"


plot "Unum_Jacobi.dat" us 1:2 w l title "Jacobi"
replot "Unum_GS.dat" us 1:2 w l title "Gauss-Siedel"
replot "Unum_SOR.dat" us 1:2 w l title " SOR avec ω = 1.06"


set term pngcairo
set output 'TP3_Q3.png'
rep
quit