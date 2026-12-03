rustorbitals for DOS
====================

Electron densities, difference densities and molecular orbitals of 16 small
molecules in 3D, calculated on the spot (Hartree-Fock, STO-3G) and drawn by
ray marching in VGA mode 13h. The same Rust code as the web version:
https://github.com/MarkusFlad/rustorbitals

Start
-----
  ORBITALS         interactive
  ORBITALS /D      demonstration: four pictures, then back to DOS
  ORBITALS /?      help

The options can also be given as an environment variable: SET ORBITALS=D

Keys
----
  Arrows        rotate
  + -           zoom
  PgDn PgUp     next / previous molecule
  M             electron density / difference density / orbital
  O P           next / previous orbital (in orbital mode)
  R             reset the view
  H             help
  Esc           quit

Every key gives a coarse preview at once; the full picture follows in bands
while no key is pressed. The first picture of a molecule takes longest: its
wave function is calculated then (quick for the small molecules, much longer
for the large ones such as sulfuric acid on an old PC). The results (energy, iterations) are
printed when the program ends.

Requirements
------------
  * Pentium or newer (the code is compiled for the Pentium instruction set)
  * VGA
  * 6 MB of extended memory or more (HIMEM.SYS, or none)
  * real mode: no EMM386, QEMM or Windows DOS box

In DOSBox: dosbox -conf dosbox.conf (in this folder).

Files
-----
  ORBITALS.COM   loader (switches to 32-bit protected mode)
  ORBITALS.BIN   the program
  README.TXT     this file
  dosbox.conf    DOSBox configuration
