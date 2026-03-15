set term pngcairo size 800,600
set output "profils.png"
set xlabel "x en m"
set ylabel "u en K"
set title "Profils de u(x) aux instants tmon"
plot 'explicit_ux.dat' index 0 using 1:2 with lines title "t=0.2", \
     '' index 1 using 1:2 with lines title "t=0.4"