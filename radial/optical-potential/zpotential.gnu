# Gnuplot version 5.0 patchlevel 3
# Plots results from DEMORAD and NUMPOTEN

reset

#Terminal to wxt, using Arial font
set terminal wxt size sqrt(2.)*750,750 enhanced \
  font 'Arial,14' dashlength 2.0

set encoding utf8  # Character encoding
set mouse
set zero 1.0e-99

set linetype  1 lw 2 lc rgb 29390     # UB blue
set linetype  2 lw 2 lc rgb 13382400  # soft red
set linetype  3 lw 2 lc rgb 39168     # dark green
set linetype  4 lw 2 lc rgb 10053171  # brown
set linetype  5 lw 2 lc rgb 16724940  # pink
set linetype 10 lw 2 lc rgb 0         # black
set linetype 11 lw 2 lc rgb 8421504   # 50 percent black
set xzeroaxis linestyle 11
set yzeroaxis linestyle 11

set dashtype 1 (8,3)       # dashed
set dashtype 2 (12,3,1,3)  # dot-dashed
set dashtype 3 (4,3)       # dotted

set tmargin at screen 0.90
set bmargin at screen 0.13
set rmargin at screen 0.94
set lmargin at screen 0.14

set size 1,1  # The plot fills the available canvas
set border lw 2.0
set pointsize 0.7

# set format xy "%.1te%+-3T" or "10^{%T}"
# set format cb "%.1te%+-3T"

#-----------------------------------------------------------------------

set format xy '%.1tE%+-3T'
set mxtics 10
set mytics 10

set title 'Potential functions (atomic units)'

set key inside at graph .97,.10 right Right samplen 5.5
set xlabel 'r'
set xrange [*:*]
set ylabel 'r*V(r), r*W(r)'
unset logscale x
plot 'pot-spline.dat' u 1:2 not  w l ls 1, \
     'pot-spline.dat' u 1:3 not w l ls 4, \
     'potential.dat' u 1:2 t "r*V(r)" w p ls 2, \
     'potential.dat' u 1:3 t "r*W(r)" w p ls 3
pause -1 'Press enter to continue'

set title 'Potential energy function (atomic units)'
set key right bottom right
set xlabel 'r'
set ylabel 'V(r), W(r)'
unset logscale x
plot 'pot-spline.dat' u 1:($2/$1) not w l ls 1, \
     'pot-spline.dat' u 1:($3/$1) not w l ls 4, \
     'potential.dat' u 1:($2/$1) t "V(r)" w p ls 2, \
     'potential.dat' u 1:($3/$1) t "W(r)" w p ls 3
pause -1 'Press enter to continue'

# end
