# Making long DFT calculations shorter

Five ways to spend less time on the same answer, each measured on this machine (4 cores, 15 GB) with the script named next to it.
All results are in `results/*.json`; DFT Studio shows them on its **Speed** page.

@@TABLE@@

## 1. Which Quantum ESPRESSO settings matter?

`qe_scf_bench.py` runs the same self-consistent calculation with different solver, mixing and parallel settings, and checks that the energy
is the same every time. It is: all finished runs agree within 10⁻⁹ Ry per atom.

@@QE@@

## 2. Mixed precision

@@MIXED@@

## 3. Relaxations

@@RELAX@@

## 4. Adding up cheap calculations

@@COMPOSITE@@

## 5. Where the time goes

@@COST@@

## What DFT Studio does with this

@@STUDIO@@

## What was not tested

GPUs, more than four cores and more than one node. On a cluster the parallel settings behave differently: there k-point pools are the
first thing to use, because groups of k-points hardly talk to each other. The solver ranking can change with the number of bands per core.
