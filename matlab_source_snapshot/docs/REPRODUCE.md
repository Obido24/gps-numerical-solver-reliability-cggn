# Reproduction instructions under preparation

1. Establish a clean portable source tree/version identity, preserve source/input/config hashes and obtain external dependencies with rights/provenance.
2. Run the validated R2017a component controller, including tests/test_numerical_core.m; inspect actual logs rather than claiming tests pass from code presence.
3. Reproduce four saved Phase1B fixtures through the original controlled runner; compare all five methods and preserve lossless physical/intermediate arrays. Then use python/jgst_phase1c_hp.py normal-equation and rectangular Householder QR implementations at80/120 digits on exact binary64 inputs. The surrounding historical driver needs portable input/output configuration before release; do not execute it blindly over immutable result paths.
4. Run only separately authorised observed branches. Future full-day tables are absent until actually executed/verified. Synthetic infrastructure counts/timings are not positioning results.
5. Independently execute the final curated release in a clean environment, reconcile expected slots/hashes and archive release source/dependency/input manifests. Only after approval publish a repository plus archival DOI and final data/code availability statement. Until then independent public reproducibility is NOT established.
