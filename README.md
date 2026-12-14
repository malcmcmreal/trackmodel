# trackmodel

An interactive forward model of fission track formation and annealing in a single apatite grain, built to run in the browser on GitHub Pages.

**Live app:** https://malcmcmreal.github.io/trackmodel/

The plan:

1. **Physics core** (done): Ketcham et al. (2007) annealing for Durango apatite, with equivalent-time stepping so tracks anneal correctly along any time–temperature path.
2. **3D grain and track simulation** (done): a grain with normally distributed U that produces spontaneous fission tracks through time, each with a birth time and an orientation to the c-axis.
3. **Interactive GUI** (done): scrub through time with a live temperature slider or a drawn t–T path, and watch tracks accumulate and anneal alongside a live confined mean track length (MTL) plot.
4. **Polished slice** (done): pick a slice plane to see semi-track lengths, track counts, surface density and apparent age.

## Physics core

`src/physics/annealing.js` has no dependencies and runs in Node or the browser.

| Piece | Source |
|---|---|
| Fanning curvilinear model, reference apatite B-5 (C0 = 0.39528, C1 = 0.01073, C2 = −65.12969, C3 = −7.91715, α = 0.04672) | Ketcham et al. (2007a), Am. Min. 92, 799–810 |
| rmr0 from Dpar, κ = 1.04 − rmr0 | Ketcham et al. (2007a) |
| Conversion to the modelled apatite, rc = ((rmr − rmr0)/(1 − rmr0))^κ | Ketcham et al. (1999), eq. 8 |
| Initial lengths from Dpar | Carlson et al. (1999), eqs. 1–2 |
| Relative density from rc | Ketcham et al. (2000), eqs. 7a–b |
| Mean length from c-axis projected length | Ketcham et al. (2003) |
| Length versus angle to c-axis (ellipse plus accelerated length reduction) | Donelick et al. (1999) |

Durango defaults: rmr0 = 0.79757 and κ = 0.22127, fitted directly to Durango in Ketcham et al. (2007a) Table 5a. These reproduce the paper's index temperatures (TF,10 = 112.7 °C, TA,10 = 132.6 °C) to within 0.1 °C. Dpar = 1.83 µm sets l0,c = 16.48 µm and l0,m = 16.15 µm. Choosing "From Dpar" uses the generic Dpar conversion instead, which gives rmr0 = 0.826 for Durango and anneals about 10 °C too easily.

Tracks are grouped into cohorts, one per time step. Each step converts a cohort's current reduced length into the equivalent time at the new temperature, adds the step, and re-evaluates. This forward form is what lets a temperature slider drive the model live. It is cross-checked against the classic youngest-first algorithm used by AFTSolve/HeFTy, pyFTracks and Thermochron.jl.

## Grain and track simulation

`src/physics/simulation.js` simulates one grain:

- **Grain**: a hexagonal prism (default 100 µm across flats, 200 µm along c) with c along z.
- **Uranium**: voxels (default 10 µm) each get a concentration drawn from a normal distribution (default 10 ± 2 ppm, truncated at 0). Setting the spread to 0 gives a homogeneous grain.
- **Uranium zoning** (`uZoning`): zones are shells parallel to the crystal faces, set by a point's depth below the surface. `'concentric'` shells follow all faces; `'radial'` shells follow the prism faces only, so zones are hexagonal tubes around c. Styles:
  - `'coreRim'`: `uRim` within `uZoneWidth` µm of the surface, `uMean` (the core) inside
  - `'linear'`: linear from `uRim` at the surface to `uMean` at the centre
  - `'oscillatory'`: bands `uZoneWidth` µm thick, alternating `uRim` (outermost) and `uMean`

  The normal spread is added on top as voxel noise. Zone edges are sharp (evaluated exactly, not on the voxel grid), and fission sites follow the zoned U. A slice's U is measured on the surface, but its semi-tracks come from U within half a track length either side of it, so a slice just inside a U-rich rim gives an age that is too old and one just inside a U-poor zone an age that is too young. For example, a 20 ppm core with a 10 µm, 150 ppm rim, held at 20 °C for 50 Myr, gives slice ages of 45–47 Ma through the core but 103 Ma for a prism slice 10 µm below the face.
- **Track formation**: in each time step the number of new tracks is Poisson distributed with mean λf · N(238U) · (e^{λt0} − e^{λt1}) / λ. Each track has a U-weighted position, an isotropic direction and joins that step's cohort. `trackScale` lets one simulated track stand for several real ones when counts get large.
- **Annealing**: each track's length is l(rc · l0,c, θ) from its cohort's rc and its angle θ to c. Tracks are centred on the fission site and clipped where they leave the grain.
- **Short tracks**: tracks shorter than 2.18 µm are never observed. That is the minimum detectable length used by AFTSolve (Ketcham et al. 2003), the shortest of over 38,000 tracks in Carlson et al. (1999). Between 2.18 and 4 µm a track's chance of still being seen falls steeply (cubically), because highly annealed high-angle tracks break up by segmentation rather than linger as short tracks (Ketcham et al. 1999). Both limits are adjustable in the app.
- **Segmentation**: once a cohort's c-axis length falls below 12.96 µm, tracks beyond the Donelick et al. (1999) accelerated-length-reduction angle θalr = 0.304·e^{0.439 lc} are treated as segmented (Ketcham et al. 1999). A segmented track still etches where a segment cuts a polished surface, so it counts towards surface density, but it can't be revealed as a confined track. Without this, those tracks formed a separate group of confined lengths near 5 µm. Segmented tracks are drawn as dashed grey lines.
- **Etching**: each track gets a fixed random number at birth and is etchable while that number is below an efficiency η(rc). η is set so that the geometric surface density on a prism face matches the Ketcham et al. (2000) length–density curve (`src/physics/etching.js`). Geometry alone already matches the curve to within a few per cent for rc ≥ 0.65, so η stays between 0.94 and 1. Below rc ≈ 0.65 the Donelick high-angle shortening removes more tracks than the empirical curve, and η is capped at 1.
- **Etchant**: choose 5.5 M or 5.0 M HNO3. A Dpar measured with 5.0 M is converted to the 5.5 M scale (Ketcham et al. 2007a) before the rmr0 and l0 calibrations. Durango is 1.83 µm at 5.5 M and 1.71 µm at 5.0 M, which give the same kinetics.
- **Scrubbing**: every step's cohort state is stored, so `snapshot(k)` rebuilds the grain exactly as it was at step k.
- **Confined lengths**: there are two models, chosen with `lengthModel`.
  - `'ketcham'` (default) draws each confined track's length from Ketcham's mean (non-projected) length for its cohort (Ketcham et al. 2003 conversion), with the matching spread and density weighting. This is how HeFTy and QTQt predict length distributions. It reproduces the population model to within 0.1 µm in MTL and 0.15 µm in SD, including the smooth short tail.
  - `'geometric'` uses each track's angle to c (Donelick ellipse plus segmentation) with length weighting (Laslett et al. 1982). Its MTL is within about 0.3 µm of the population model, but it has no tail below about 8 µm and an SD about 0.4 µm smaller.

```js
import { Simulation } from './src/physics/simulation.js';
const sim = new Simulation({ uMean: 30, uSd: 5, etchant: '5.5M' })
  .runPath([{ t: 100, T: 120 }, { t: 0, T: 20 }]);
const snap = sim.snapshot();             // track segments, lengths, etchability
const stats = Simulation.confinedStats(snap); // MTL, SD, histogram
```

Slider mode calls `sim.advance(tStart, dt, T)` once per step instead of `runPath`.

Each track also carries a fixed random deviate that sets its own length within its cohort, using the c-axis projected length spread of Ketcham et al. (2003). This gives unannealed tracks a spread of about 0.8 µm and keeps each track's identity as it anneals.

## Polished slice

`src/physics/slice.js` cuts the grain with a plane at any angle to c (0° = prism face, 90° = basal) and position. Material above the plane is polished away.

- **Semi-tracks**: each etchable track crossing the plane leaves a semi-track from the intersection point to its end below the surface. Both the true 3D length and the length projected on the surface are reported.
- **Counting area**: only intersections at least a set margin (default 10 µm) inside the grain edge are counted, because tracks near edges are truncated where fragments escaped the crystal.
- **Density and U**: surface density is counted semi-tracks over counting area. U is averaged over the counting area, as a spot analysis would measure it.
- **Slice age**: ρs = λf · N238 · Q · (e^{λt} − 1)/λ, where Q = E[l0(θ)·|n·d|] is the mean projected length of unannealed, randomly oriented tracks on a plane of that orientation. The error is Poisson counting only.

On a prism face the slice age matches the Ketcham pooled age within counting error (28.0 ± 0.7 against 28.1 Ma for Durango, and 57.8 ± 0.9 against 58.6 Ma for linear cooling from 120 °C). Basal slices of annealed grains give older ages (61.8 ± 1.3 Ma for the cooling path). That is because the anisotropic annealing removes high-angle tracks first, and the empirical density calibration applies to prism faces.

## Monazite

Choose **Monazite** in the app, or pass `mineral: 'monazite'` to `Simulation` (`src/physics/monazite.js`, `src/physics/minerals.js`).

- **Annealing**: Jones et al. (2021, Geochronology 3, 89–102) fanning model with T0 = ∞ (Eq. 11): r = 1.374 − T·(2.979×10⁻⁵ ln t + 1.105×10⁻³), with t in s and T in K. This reproduces their Table 4 annealing-zone limits to within 0.2 °C (r = 0.5 at 143.3 °C over 10 Myr, and r = 0.95 at −71.1 °C). The same equivalent-time stepping is used as for apatite.
- **Initial length**: l0 = 10.60 µm (252Cf tracks, 6 M HCl at 90 °C for 75 min), and you can override it.
- **Assumptions** (no published monazite calibration exists):
  - Tracks are isotropic, with no c-axis projection.
  - Total annealing is at r = 0.5.
  - Relative density is ρ = 2(r − 0.5), which falls to zero at total annealing (as in Thermochron.jl). This gives closure temperatures of about 45–52 °C at 1–10 °C/Myr, consistent with Jones et al.'s under 50 °C. The geometric option ρ = r is kept for comparison, but it puts closure near 100 °C, because tracks still count at half density at the moment they totally anneal.
  - Individual track lengths have a reduced SD of 0.08.
  - Radiation-enhanced (alpha) annealing is not included.
  - The grain is drawn as a prism like apatite.
- **Consequences**: monazite anneals noticeably even at surface temperatures. At 20 °C, tracks reach r ≈ 0.76 within 10 Myr. Young tracks also survive for a few hundred thousand years at 160 °C.

## Zircon

Choose **Zircon** in the app, or pass `mineral: 'zircon'` to `Simulation` (`src/physics/zircon.js`).

- **Annealing**: two zero-damage fits to the Yamada et al. (2007, Chem. Geol. 236, 75–91) annealing data, chosen with `zirconModel`:
  - `'guenthner2013'` (default): fanning curvilinear, in the same simplified Box-Cox form as Ketcham et al. (2007) apatite, re-fitted by Guenthner et al. (2013, Am. J. Sci. 313, 145–198). C0 = 6.24534, C1 = −0.11977, C2 = −314.93688, C3 = −14.2868, α = −0.0572069.
  - `'yamada2007'`: parallel curvilinear, ln(−ln r) = c0 + c1(ln t − b ln(1/T)), with c0 = −63.37 (t in hours), c1 = 0.212 and b = 43.
  
  The coefficients match Thermochron.jl. Over 10 Myr, r = 0.95 is reached at 149 °C (147 °C for Yamada) and total annealing at 358 °C (339 °C). The two fits agree to within 0.015 in r at laboratory conditions (1 h at 500–800 °C).
- **Density**: ρ = 1.25(r − 0.2) (Tagami et al. 1999), so tracks are fully annealed at r = 0.2.
- **Initial length**: l0 = 11.17 µm (Thermochron.jl default), and you can override it.
- **Assumptions**:
  - Tracks are isotropic. Zircon's anisotropic etching and annealing are not modelled.
  - Kinetics are zero-damage. Radiation damage, which makes zircon anneal at lower temperatures (Rahn et al. 2004), is not included.
  - Individual track lengths have a reduced SD of 0.07 (about 0.8 µm).
- **In the app**: choosing zircon switches to a 300 ppm grain and a t–T path through the zircon partial annealing zone. The t–T plot and the temperature slider extend to 500 °C.

## Using the app

`index.html` and `src/` are plain ES modules with no build step or dependencies. Serve the folder with any static server (for example `python3 -m http.server`) and open it in a browser.

- **Draw t–T path**: click the t–T plot to add a point, drag points to move them, and double-click to delete. The model reruns as you edit. Press play (or space) to watch the history unfold, or drag the time bar.
- **Live slider**: set the temperature with the slider while time runs forward. Pause, drag the time bar back, and press play to branch a new history from that point.
- **Readouts**: tracks formed and etchable, confined MTL ± SD (length-weighted), and the Ketcham pooled model age the grain would give if sampled at that moment. When the expected number of tracks exceeds 20,000, each drawn track stands for several real ones and the counts are scaled back up.
- **Kinetics**: choose 5.0 M or 5.5 M HNO3, set Dpar, or enter your own lab's l0,c.
- **Polished slice**: set the angle to c and the position of the surface. The plan view shows the semi-tracks as they would appear looking down on the surface. The histogram shows semi-track lengths, and the readouts give the count, density, slice U and slice age.

## Checks

```
npm test          # unit tests and benchmarks (Node 18+, no install needed)
npm run validate  # regenerates docs/validation.md
```

Benchmarks in the tests:

- Durango held at 20 °C since 31.4 Ma gives MTL 14.63 µm (observed 14.4–14.7) and an age 0.895 × true age (the standard Durango density reduction is 0.893).
- A 10 Myr isothermal hold is barely reset at 50 °C, partly reset at 90 °C and fully reset by 120 °C.
- Forward stepping agrees with the backward algorithm to within 0.005 in rc, and results converge with step size.
- Simulated track counts match the fission rate, the U field matches the requested mean and spread, and clipped tracks stay inside the grain.
- Simulated confined MTL matches the population model, and scrubbing back reproduces earlier states exactly.
- Slice areas are exact, unannealed semi-tracks average half a track length, and prism-face slice ages match the pooled model age.

See [docs/validation.md](docs/validation.md) for the full tables.
