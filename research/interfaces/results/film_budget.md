# Dark current from inside a CuFeS2 film (scripts/film_budget.py)

Goal 1.39e-05 holes per pixel and day, gap 0.55 eV, hole mobility 5 cm2/Vs in a poor film (assumed) and 1000 in a good crystal at 50 K (hole_range.py, upper value).

| film (um) | hole lifetime | depleted film | n-type film, 1e18 donors per cm3 | holes collected at 50 K, poor film | good crystal |
|---|---|---|---|---|---|
| 0.2 | 0.1 ns | 50 K | 56 K | 7 % | 77 % |
| 0.2 | 1 ns | 52 K | 58 K | 23 % | 97 % |
| 0.2 | 10 ns | 54 K | 61 K | 64 % | 100 % |
| 1.0 | 0.1 ns | 49 K | 56 K | 1 % | 21 % |
| 1.0 | 1 ns | 51 K | 58 K | 5 % | 60 % |
| 1.0 | 10 ns | 53 K | 61 K | 15 % | 93 % |
| 5.0 | 0.1 ns | 48 K | 56 K | 0 % | 4 % |
| 5.0 | 1 ns | 50 K | 58 K | 1 % | 13 % |
| 5.0 | 10 ns | 51 K | 61 K | 3 % | 41 % |

## Film on the walls of trenches (poor film, lifetime 1 ns)

| film on the walls (um) | trenches (um) | film per chip area (um) | holes collected at 50 K | collected film (um) | the same collected from a flat film of any thickness (um), at most | contact limit (step 0.50 eV, level 0.165 eV) |
|---|---|---|---|---|---|---|
| 0.05 | 20 deep, every 2 | 1.0 | 74 % | 0.74 | 0.05 | 59 K |
| 0.05 | 50 deep, every 2 | 2.5 | 74 % | 1.84 | 0.05 | 58 K |
| 0.1 | 20 deep, every 2 | 2.0 | 45 % | 0.90 | 0.05 | 59 K |
| 0.1 | 50 deep, every 2 | 5.0 | 45 % | 2.26 | 0.05 | 58 K |
| 0.2 | 20 deep, every 2 | 4.0 | 23 % | 0.93 | 0.05 | 59 K |
| 0.2 | 50 deep, every 2 | 10.0 | 23 % | 2.32 | 0.05 | 58 K |
