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
set pointsize 0.5

# set format xy "%.1te%+-3T" or "10^{%T}"
# set format cb "%.1te%+-3T"

#-----------------------------------------------------------------------

set format xy '%.1tE%+-3T'
set mxtics
set mytics

set title 'Optical potential. Real (V) and imaginary (W) parts.'

set key inside at graph .97,.20 right Right samplen 5.5
set xlabel '{/:Italic r}   (fm)'
set xrange [1.0e-4:100]
set ylabel '{/:Italic r*V}({/:Italic r} ), {/:Italic r*W}({/:Italic r} )   (fm*eV)'
set logscale x
plot 'voptical.dat' u 1:2 t 'V'  w lp ls 1, \
     'voptical.dat' u 1:3 t 'W'  w lp ls 2, \
     'voptical.dat' u 1:4 t 'V_{so}'  w l ls 3, \
     'voptical.dat' u 1:5 t 'W_{so}'  w l ls 4
pause -1 'Press enter to continue'

#-----------------------------------------------------------------------

set xrange [1.0e-1:100]
set ylabel '{/:Italic V}({/:Italic r} ), {/:Italic W}({/:Italic r} )   (eV)'
plot 'voptical.dat' u 1:($2/$1) t 'V'  w lp ls 1, \
     'voptical.dat' u 1:($3/$1) t 'W'  w lp ls 2, \
     'voptical.dat' u 1:($4/$1) t 'V_{so}'  w l ls 3, \
     'voptical.dat' u 1:($5/$1) t 'W_{so}'  w l ls 4
pause -1 'Press enter to continue'

#-----------------------------------------------------------------------

