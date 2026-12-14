# GPS Numerical Solver Reliability at CGGN — Research Reproducibility Package v1.0.0

This first official release supports *Numerical Solver Reliability for Single Station GPS Code Positioning: Conditioning and Stopping Diagnostics at CGGN, Nigeria*.

It contains MATLAB implementations and derived evidence from8640 GPS observation epochs at CGGN, Nigeria,1–3February2016, comparing Householder QR, SVD, PCG, LSQR and Gauss–Seidel under common PolicyA settings. Conditioning, native/common stopping diagnostics, realistic retained-direction visibility restrictions and tolerance/iterative-safeguard studies are distinguished from deliberately altered artificial geometry systems.

Independent high-precision scripts use genuinely different pivoted normal-equation and rectangular Householder QR algorithms. The original historical PCG3707 false-acceptance fixture, full signed reference solutions, reconstructed intermediate provenance and contrary NumPy reproduction outcome are retained. Supporting results, publication tables/figures, exact input inventories, integrity manifests, failure records and execution/reproduction instructions are included.

**Limitations:** screening remains qualified flag-only with no statistically authorised exclusions; external positioning accuracy is unvalidated; frozen-linear-system experiments are not complete nonlinear urban positioning; the standalone MATLAB packaging check and complete clean-machine reproduction remain unexecuted. A fresh NumPy port does not reproduce the historical18-iteration MATLAB PCG trajectory, and that difference is disclosed. Numerical agreement and conditional covariance are not external accuracy. No new scientific experiments were performed for release.

Original software/documentation:MIT. Original releasable datasets/derived results:CC BY4.0. Distinct scopes and third-party restrictions are in LICENSING.md. Restricted raw products, private reviewer material and the manuscript are excluded.

Authors:Labija Obed Ojodomo;Ahmed Musa;Faruna O. Solomon. All authors:Department of Surveying and Geoinformatics,School of Environmental Technology,Federal University of Technology,Minna,Niger State,Nigeria.
