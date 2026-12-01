# Hilbert–Pólya spectral-statistics test (doc 79)

Originator of SAM-3 / Dual-Zero: Shawn Dykes. Write-up: `docs/hardening/79_Hilbert_Polya_Spectral_Statistics_Test.md`.

- `hp_test.py` compares the repo Hermitian conoid Dirac spectrum (`code/aps_hermitian.py`) with the first 5000 zeta zeros (Odlyzko table, downloaded at run time). It reports unfolded nearest-neighbour spacings vs Poisson/GOE/GUE/GSE (KS), ⟨r⟩, Weyl exponent, direct rescaled comparison, and a Wilson-term sensitivity check. Output goes to `results.json`.
- `shift_control.py` is a fair control for nearest-zero distance (random global shifts). Output goes to `shift_control.json`.
- `antiunitary_check.py` verifies the exact time-reversal symmetry T = K∘(u→−u). Output goes to `antiunitary_check.json`.

Result: negative (no Hilbert–Pólya signal), as expected.
