# trackmodel

An interactive forward model of fission track formation and annealing in a single apatite grain, built to run in the browser on GitHub Pages.

The plan:

1. **Physics core** (this step): Ketcham et al. (2007) annealing for Durango apatite, with equivalent-time stepping so tracks anneal correctly along any time–temperature path.
2. **3D grain and track simulation**: a grain with normally distributed U that produces spontaneous fission tracks through time, each with a birth time and an orientation to the c-axis.
3. **Interactive GUI**: scrub through time with a live temperature slider or a drawn t–T path, and watch tracks accumulate and anneal alongside a live confined mean track length (MTL) plot.
4. **Polished slice**: pick a slice plane to see semi-track lengths, track counts, surface density and apparent age.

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

Durango defaults: Dpar = 1.83 µm, which gives rmr0 = 0.826, l0,c = 16.48 µm and l0,m = 16.15 µm.

Tracks are grouped into cohorts, one per time step. Each step converts a cohort's current reduced length into the equivalent time at the new temperature, adds the step, and re-evaluates. This forward form is what lets a temperature slider drive the model live. It is cross-checked against the classic youngest-first algorithm used by AFTSolve/HeFTy, pyFTracks and Thermochron.jl.

## Checks

```
npm test          # unit tests and benchmarks (Node 18+, no install needed)
npm run validate  # regenerates docs/validation.md
```

Benchmarks in the tests:

- Durango held at 20 °C since 31.4 Ma gives MTL 14.63 µm (observed 14.4–14.7) and an age 0.895 × true age (the standard Durango density reduction is 0.893).
- A 10 Myr isothermal hold is barely reset at 50 °C, partly reset at 90 °C and fully reset by 120 °C.
- Forward stepping agrees with the backward algorithm to within 0.005 in rc, and results converge with step size.

See [docs/validation.md](docs/validation.md) for the full tables.
