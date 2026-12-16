# Gnuplot version 5.0 patchlevel 3. Plots results from 'electronscat.f'
# Differential cross sections calculated with various methods

max(a,b)= a > b ? a : b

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

set xrange [1e-5:180.]
set logscale x; set mxtics 10
set format x "%.1te%+-3T"
set yrange [:]
set logscale y; set mxtics 10
set format y "%.1te%+-3T"

set key on left bottom Left reverse samplen 5.5 height +1 width +1
set title 'Differential cross section'
set xlabel '{/:Italic {/Symbol q}}  (deg)'
set ylabel "d{/:Italic {/Symbol s}} / d{/Symbol W}  (cm^2/sr)"

plot 'sdcs.dat' u 1:3 title 'Schrod.'  w l ls 2 dt 1, \
     'ddcs.dat' u 1:3 title 'Dirac'  w l ls 1

pause -1 'Press enter to continue'

#-----------------------------------------------------------------------

set xrange [10:180.]
unset logscale x
set format x "%g"
set yrange [*:*]
set logscale y; set mxtics 10

set key on left bottom Left reverse samplen 5.5 height +1 width +1
set title 'Differential cross section (large angles)'
set xlabel '{/:Italic {/Symbol q}}  (deg)'
set ylabel "d{/:Italic {/Symbol s}} / d{/Symbol W}  (cm^2/sr)"

plot 'sdcs.dat' u 1:3 title 'Schrod.'  w l ls 2 dt 1, \
     'ddcs.dat' u 1:3 title 'Dirac'  w l ls 1

pause -1 'Press enter to continue'

#-----------------------------------------------------------------------
