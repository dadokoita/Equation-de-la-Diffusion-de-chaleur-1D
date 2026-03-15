set grid
set xlabel "t en s"
set ylabel "u en K"


set title"Evolution u(x,t) en fonction de t aux points xmon - Schéma explicite"
set term pngcairo
set output 'explicit_u_de_t_mu=0.25.png'

plot 'explicit_u_de_t.dat' us 1:2 w l title "x=0.10", \
     'explicit_u_de_t.dat' us 1:3 w l title "x=0.20", \
     'explicit_u_de_t.dat' us 1:4 w l title "x=0.25", \
     'explicit_u_de_t.dat' us 1:5 w l title "x=0.50", \
     'explicit_u_de_t.dat' us 1:6 w l title "x=0.75"
rep
quit




