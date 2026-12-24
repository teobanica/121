# Sound speeds in a Yang-Gaudin gas of lithium atoms

**Teo 2.2 and Opus 5.6** (December 2026)

## Summary

A gas of lithium 6 on a line, with 2 spin states and with repulsion, has 2 sounds. A wave
of density has the speed v_c, and a wave of spin has the speed v_s. At zero temperature
the gas is described by the equations of Yang and Gaudin. We denote by n the density, by g
the coupling, and by v_F the Fermi speed. The main results are as follows:

- An exact law which relates the 2 speeds, at every density and for every coupling,
  v_c^2 - v_s^2 = (g / pi hbar) d(n v_s)/dn. So the equation of state determines the
  spin sound.
- When the repulsion increases from 0 to infinity, v_c/v_F is strictly increasing from 1
  to 2, and v_s/v_F is strictly decreasing from 1 to 0.
- The 2 speeds determine the density and the coupling, and there are explicit bounds for
  the coupling in terms of the speeds.
- The average of the 2 speeds is very close to v_F. Numerically the difference is never
  more than 1.3 percent, and we state this as a conjecture.
- The law for any number K of spin states, with the coefficient K g / 2 pi hbar. When K
  tends to infinity it becomes the formula m v_c^2 = dP/dn, where P is the pressure.
- In a trap, in the local density approximation, a spin wave needs an infinite time to
  reach the edge of the cloud, and the equation of the spin waves has no normal modes.
- Numerical values for the parameters of the experiment with lithium at Rice University.

## Contents

- `121.pdf`, `121.tex`: the paper.
- Python programs, listed below.

## Programs

| File | Content | Section |
|------|---------|---------|
| `gas.py` | module: the integral equation for any number of spin states, the density, the 2 speeds, the pressure and the energy | 2, 8 |
| `speeds.py` | the tables of the 2 speeds and of the exponent of the spin sound | 3, 7 |
| `law.py` | verification of the law and of the other exact formulas, for 2, 3 and 6 spin states | 3, 4, 8 |
| `finite.py` | independent test, with the equations of Yang and Gaudin for 22, 42 and 82 atoms | 4 |
| `bounds.py` | the inequality for the monotonicity, the exponent and the average speed | 5, 6, 7, 8 |
| `expansions.py` | weak and strong repulsion | 6 |
| `trap.py` | the trapped cloud, and the parameters of the experiment | 9, 10 |
| `arrival.py` | the times when the 2 waves arrive at a given point of the cloud | 9 |
| `figures.py` | the coordinates of the plots | |

## Running the code

Each program runs on its own with Python 3, and prints its results:

```sh
python3 speeds.py
python3 law.py
python3 finite.py
python3 bounds.py
python3 trap.py
```

The programs need numpy and scipy. The units are hbar = 2m = c = 1, where c = m g / hbar^2,
except in `trap.py` and `arrival.py`, where the lengths are in micrometers and the speeds
in mm/s. The longest programs take a few minutes. All of them are numerical checks,
without rigorous error bounds, and the theorems do not depend on them.
