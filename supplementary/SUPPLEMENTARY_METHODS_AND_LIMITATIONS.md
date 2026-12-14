# Supplementary computational methods and scope

All new calculations are frozen physical linear systems. The complete observed Policy A nonlinear MATLAB results remain the primary comparison. No extra full-dataset MATLAB run, screened branch or alternative nonlinear trajectory was executed.

The visibility census retains actual direction vectors and masks rows. One initial scaling is recomputed for each restricted system and shared by its five methods. Selection is fixed by geometry, not solver outcome. A missing full-rank severe-conditioning stratum is reported honestly, not filled with artificial examples. Twelve selected insufficient-observation systems are retained without unique high-precision targets.

The physical tolerance sweep changes the acceptance benchmark while native dimensionless tolerance remains 1e-10, inner cap 500 and no outer iteration is run. Six physical thresholds do not imply six different native solves. Restarting/reorthogonalisation and a common-plus-rectangular safeguard are separately labelled. The corrected reorthogonalisation uses the projected-direction step numerator r^T p; the superseded exploratory branch is retained locally and is not the canonical result. Common and rectangular residual-derived estimates are not certified bounds.

The 48-row stored-intermediate comparison distinguishes rounded normal residual rhs-Nv from the rectangular gradient As^T(Asv-lw). Their algebraic equivalence does not imply bitwise equivalence. One new reorthogonalised rounded-only false acceptance does not replace the original 18-iteration historical PCG failure. Its zero computed normal diagnostic is not a zero physical forward error. No claim assigns its discrepancy entirely to PCG iteration.

Independent Decimal pivoted normal equations and rectangular Householder QR use exact binary64 conversion at 80/120 digits. Problem-scaled stationarity is checked; residual-angle orthogonality is retained but not used as a pass condition when the true residual approaches zero. Full signed reference vectors and source hashes are supplied.

Jacobi remains a historical secondary baseline. Tikhonov–GCV is a distinct regularised estimator, not another unregularised WLS solver. Its historical grid/prior results are retained in the source/evidence inventory and are not reoptimised here. No universal optimum or unbiased equivalence is claimed. Unsupported single-run algorithm timing rankings have been removed.

The original manifests, original submitted working manuscript and all accepted Phase 2B/2C outputs are preserved. Minor NumPy boolean CSV serialization omissions were repaired from unchanged lossless records; the original exports are retained in serialization_evidence. New Python arithmetic is not claimed to reproduce MATLAB bits under severe conditioning. Local analytical/contained checks are not third-party independent full-package replication.
