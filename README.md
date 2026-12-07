# Performance Analysis of a Positioning Algorithm Using Raw GPS Measurements

A basic reimplementation, in MATLAB, of the paper:

> A. Rakipi, E. Shytermeja, S. Cakaj, R. Miho, B. Kamo,
> "Performance Analysis of a Positioning Algorithm Using Raw Measurements Taken from a GPS Receiver",
> *8th International Conference on Broadband, Wireless Computing, Communication and Applications (BWCCA)*, 2013.

## What this project does

A GPS receiver measures its distance (**pseudorange**) to several satellites. With **4 or more satellites** we can solve for the receiver's position **X, Y, Z** and its **clock error** — 4 unknowns, so 4 satellites is the minimum.

The equations are non-linear, so they cannot be solved directly. The paper's method, **Iterative Least Squares (ILS)**, is:

1. Start with a rough guess of the position — the paper starts at the centre of the Earth, `[0 0 0 0]` (a **cold start**).
2. For every satellite, calculate the predicted distance from the guess.
3. Take the difference: `observed − predicted` pseudorange.
4. Build the **geometry matrix G** from the line-of-sight unit vectors (with a column of 1s for the clock error).
5. Solve the least-squares correction `dx = (G'WG)⁻¹ G'W · drho` and update the guess.
6. Repeat **5 times** — the paper tested 5 and 10 iterations and found 5 are enough.

Two versions are run and compared, exactly as in the paper:

- **Simple ILS** — every satellite counts equally (`W = I`).
- **Weighted ILS** — each satellite is weighted by its **C/N0** (signal strength), and satellites with `C/N0 ≤ 37 dB-Hz` are removed first. This improves the position, mostly in the vertical component.

The code also computes **GDOP** for every epoch, which measures how good the satellite geometry is (lower GDOP = better geometry = better position).

## Files

| File | What it is |
|---|---|
| `main_positioning.m` | The whole project. One file — settings, data, algorithm, results, plots. |
| `results/` | The four plots and the expected output, as produced by running the code. |

There are no other code files and no extra functions to learn.

## How to run

1. Open `main_positioning.m` in MATLAB.
2. Press **Run**.
3. The results print in the Command Window and four plots are saved in `results/`.

No toolboxes are needed.

## About the data — please read this

The paper collected 2,122 epochs of real data with a SAT-SURF receiver at Lingotto Campus, Turin. **That data file was never published**, so it cannot be downloaded.

Therefore this code **creates sample GPS measurements** — 2,122 epochs, pseudoranges with realistic noise (weaker signal = more noise), and a satellite count that changes with time just like in the paper: **minimum 6, mostly 7, maximum 13** (one count per block of 200 epochs, including a drop from 13 to 6, which makes GDOP jump up — the same effect the paper describes) — around the **same true position the paper used: Lat 45.0353°, Lon 7.6675°**. The positioning algorithm that runs on this data is the paper's algorithm, unchanged.

This part is clearly marked in the code ("Step 1: Create sample satellite data"). If a real receiver log is ever available, only that step changes — it would read the satellite positions and pseudoranges from the log (`SatPos` / `ObsL1CA` structures in the paper) instead of generating them. Everything after it stays the same.

## Results

Running the code gives approximately (exact values vary slightly with the random noise):

| Result | Value |
|---|---|
| Estimated position | Lat 45.0353°, Lon 7.6675° (true: 45.0353°, 7.6675°) |
| Mean error — simple ILS | ≈ 3.7 m |
| Mean error — weighted ILS | ≈ 3.6 m (slightly better, as in the paper) |
| Satellites per epoch | 6 to 13, mostly 7 (same as the paper) |
| Mean GDOP | ≈ 2.74 — about 1.9 with 13 satellites, about 3.4 with 6 |
| Cold start, epoch 1 | error falls 1,635 km → 90 km → 277 m → **4.0 m** in 5 iterations |

Plots (in `results/`):

1. `fig1_gdop_and_satellites.png` — GDOP and number of satellites vs time (paper Fig. 4)
2. `fig2_position_cloud.png` — cloud of estimated positions around the true position (paper Fig. 5)
3. `fig3_error_comparison.png` — position error, simple vs weighted ILS
4. `fig4_cold_start_convergence.png` — why 5 iterations are enough

For comparison, the paper's own final result with real data was Lat 45.0351°, Lon 7.6704° against a true position of 45.0353°, 7.6675°.

## Points to remember for viva / explanation

- **Why 4 satellites minimum?** There are 4 unknowns: X, Y, Z and the receiver clock error. With more than 4 satellites the system is over-determined, which is why *least squares* is used.
- **Why iterate?** The distance equations are non-linear (they contain square roots). We linearise them around our current guess, solve for a small correction, update the guess, and repeat.
- **Why does the cold start still work?** Even starting from the centre of the Earth, each correction is so large that the guess reaches the true position within about 4–5 iterations (see Plot 4).
- **Why weight by C/N0?** A satellite with a strong signal gives a more trustworthy measurement, so it should influence the answer more. Weak satellites below 37 dB-Hz are dropped completely.
- **What is GDOP?** A number that depends only on satellite geometry. Satellites spread out in the sky → low GDOP → small position error. Satellites clustered together → high GDOP → large error, even with perfect measurements.
- **Difference from the paper:** the paper subtracted a geoid height of 47.88 m (for Turin) from the final height. This code works with ellipsoidal height, so no geoid correction is applied.
