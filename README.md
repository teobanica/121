# Sound speeds in a Yang-Gaudin gas of lithium atoms

Python 3 with NumPy and SciPy. Run the programs from this folder.

* `gas.py`: the module. It solves the integral equation for any number of spin states, and gives the density, the 2 speeds, the numbers Z, tau, r, the pressure and the energy.
* `speeds.py`: the tables of the 2 speeds and of the exponent (Sections 3, 7).
* `law.py`: the law of 2 sounds and the other exact formulas, for 2, 3 and 6 spin states (Sections 3, 4, 8).
* `bounds.py`: the inequality for the monotonicity, the exponent of the spin sound, and the average speed (Sections 5, 6, 7, 8).
* `expansions.py`: weak and strong repulsion (Section 6).
* `finite.py`: independent test, with the equations of Yang and Gaudin for 22, 42 and 82 atoms (Section 4).
* `trap.py`: the trapped cloud and the parameters of the experiment (Sections 9, 10).
* `arrival.py`: the time when the 2 waves arrive at a given point of the cloud (Section 9).
* `figures.py`: coordinates of the plots.

Units: hbar = 2m = c = 1, except in trap.py and arrival.py, where the lengths are in micrometers and the speeds in mm/s. The longest programs take 1 or 2 minutes. No data files are needed. The numerical results have no rigorous error bounds.
