set grid
set ylabel "k le nombre d'itérations"
set xlabel "Paramètre de relaxation ω ∈]0;2["


set title "k en fonction de ω"


plot "fonction_de_omega.dat" us 1:2 w l title "ω optimal = 1.22"


set term pngcairo
set output 'TP3_Q2.png'
rep
quit