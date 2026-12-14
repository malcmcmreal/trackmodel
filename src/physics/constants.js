// Physical constants and Durango apatite defaults.
// Every value carries its source so it can be checked.

export const SEC_PER_MYR = 1e6 * 365.25 * 24 * 3600;

// Decay constants (per Myr)
export const LAMBDA_238_TOTAL = Math.log(2) / 4.4683e3; // Jaffey et al. (1971): 1.55125e-10 /yr
export const LAMBDA_238_FISSION = 8.46e-17 * 1e6; // spontaneous fission, Holden & Hoffman (2000) recommended 8.46e-17 /yr

export const AVOGADRO = 6.02214076e23;
export const U238_ATOMIC_FRACTION = 0.992745; // 238U / U (atom fraction, present day)
export const U_MOLAR_MASS = 238.02891; // g/mol, natural U

// Ketcham et al. (2007) fanning curvilinear model, simultaneous fit,
// c-axis projected lengths of the most resistant apatite (B-5).
// doi:10.2138/am.2007.2281, Table 5 ("FC" model). Same constants used in
// HeFTy, pyFTracks and Thermochron.jl.
export const KETCHAM2007_FC = Object.freeze({
  C0: 0.39528,
  C1: 0.01073,
  C2: -65.12969,
  C3: -7.91715,
  alpha: 0.04672,
});

// Durango apatite (Dpar measured with 5.5 M HNO3, 20 s, 21 °C).
// Carlson et al. (1999), Table 1: Durango (DR) Dpar = 1.83 µm.
// The 5.0 M value follows from the Ketcham et al. (2007a) conversion.
// Annealing kinetics fitted directly to Durango (DR+DUR, fanning
// curvilinear model): Ketcham et al. (2007a) Table 5a, rmr0 = 0.79757,
// κ = 0.22127. These reproduce the paper's index temperatures
// (TF,10 = 112.7 °C, TA,10 = 132.6 °C) and are preferred over the generic
// Dpar conversion, which gives rmr0 = 0.826 and anneals ~10 °C too easily.
export const DURANGO = Object.freeze({
  name: 'Durango',
  rmr0: 0.79757,
  kappa: 0.22127,
  dpar: Object.freeze({ '5.5M': 1.83, '5.0M': (1.83 - 0.2515) / 0.9231 }), // µm
  density: 3.19, // g/cm^3, apatite
});

// Reduced length below which a track is treated as fully annealed
// (unobservable). Ketcham (2000) / AFTSolve / HeFTy convention.
export const RC_TOTAL_ANNEALING = 0.55;
