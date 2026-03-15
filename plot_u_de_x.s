set grid
set xlabel "x en m"
set ylabel "u en K"


set title "Evolution u(x,t) en fonction de x aux points tmon - Schéma explicite"
set term pngcairo
set output 'explicit_u_de_x_mu=0.25.png'

plot 'explicit_u_de_x.dat' index 0 using 1:2 with lines title "tmon=(0.2, 0.4, 0.6, 0.8, 2.)."
replot 'explicit_u_de_x.dat' index 1 using 1:2 with lines title "t = 0.4"
replot 'explicit_u_de_x.dat' index 2 using 1:2 with lines title "t = 0.6"
replot 'explicit_u_de_x.dat' index 3 using 1:2 with lines title "t = 0.8"
replot 'explicit_u_de_x.dat' index 4 using 1:2 with lines title "t = 2.0"

#plot for [i=0:4] 'explicit_u_de_x.dat' using 1:2:(strcol(3)==i ? $2 : 1/0) with lines title sprintf("t=%g", i*0.2)


rep
quit