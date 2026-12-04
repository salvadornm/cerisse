# Low-Mach correction regression tests

These fixtures exercise the optional Thornber velocity correction in reconstructed HLLC. Set the compile-time problem parameter `low_mach_correction = true` with primitive reconstruction (`recon_char_var = false`). Omitting the option leaves the correction disabled.

## Quick Taylor-Green vortex comparison

The `cases/` directory contains the input decks and problem headers used for the 32-cubed clean-develop comparison and the 32- and 64-cubed enabled/disabled comparisons. Build each case separately using the repository's CPU/MPI Taylor-Green vortex build settings and its supplied `prob.h`, then run the resulting executable with that case's `inputs` in an independent output directory. Use the pinned develop revision below for the clean control, and this branch for the paired enabled and disabled cases. The switch is compile-time; don't reuse an executable across the two settings.

## Recorded verification

`Verification_evidence.zip` contains the complete test fixtures, harnesses, command records, logs and numerical summaries, without build products or raw binary plotfiles. Start with its README and the README in each suite. The angle-bracket placeholders in the recorded paths need to be replaced with your local paths for replay. The original baseline was develop b76fd0c69255b1eaf5dfbf9597f0a12405b52339. The tested ReconsHLLC.h SHA-256 was c4fe52962c423ce87806f58c7bf53cb6dc60cb295b15d5909c18d8d22f94419a.

The report covers 33 CPU/MPI solver runs in 1D, 2D and 3D. It does not establish GPU, embedded boundary or AMR qualification, mesh convergence, or a performance improvement.
