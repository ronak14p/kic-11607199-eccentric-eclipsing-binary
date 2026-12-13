# An early secondary eclipse in KIC 11607199, a foreground binary in the KOI-983 field

Ronak Patel (Avon Labs) · December 13, 2026

[Read the paper](paper/kic-11607199-eccentric-eclipsing-binary.pdf) · [LaTeX source](paper/kic-11607199-eccentric-eclipsing-binary.tex) · [Verification receipt](RUN_RECEIPT.md)

The secondary eclipse arrives **23.08 minutes before half an orbit**. In all 18 Kepler quarters the light lost during each eclipse is centered closer to KIC 11607199 than to the brighter pulsator KIC 11607193. Nine TESS sectors confirm recurrence in the blended aperture. Gaia parallaxes place the likely source in the foreground.

Kepler DR24 and DR25 already recorded the early secondary, and DR25 associated both signals with the neighbor. The analysis measures each eclipse separately and tests how extraction affects the timing. The three estimates span 1.50 minutes, wider than the sampling uncertainty. The apparent eccentricity component depends on the geometry and possible profile asymmetry. Resolved observations could test the attribution.

![Eclipse profiles and timing displacements](eclipses.svg)

## Reproduction

Run from the project root using CPython 3.14 with assertions enabled. The first command checks the distributed files. Public archive files and Python environments are excluded.

```sh
sha256sum -c SHA256SUMS.txt
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
python3 fetch_public_data.py --fetch all
python3 fetch_public_data.py --restore
```

Allow about 200 MiB for the two data directories. The fetcher downloads missing products to `replay/` and retains the responses unchanged. It checks each against the original SHA-256, restoring volatile metadata and row order in memory where needed. Use `--list` after obtaining `kois.csv` to inspect the queries. The VizieR batches use the positions computed from that file.

The restore step builds a new `raw/` only if every original digest matches. It refuses to replace an existing directory. A changed observation, catalog revision or unavailable service can prevent reconstruction. The [receipt](RUN_RECEIPT.md) documents the archive checks. If the original 52 products are already available in `raw/`, skip both network retrieval and restoration.

### Offline verification

```sh
sha256sum -c EXTERNAL_DATA_SHA256SUMS.txt
python3 fetch_public_data.py --verify
.venv/bin/python -B verify_primary.py --plot > primary.json
.venv/bin/python -B verify_independent.py > independent.json
python3 compare.py
.venv/bin/python -B check_freeze.py
sha256sum -c SHA256SUMS.txt
```

The primary script uses `figure.py` to regenerate the SVG. The independent script starts from the archive files. The comparison covers 859 shared values. The final Python test blocks network access during both reductions and tests rejection of a truncated Gaia file. Numerical formatting can vary across platforms. The last checksum check requires byte-identical derived files.

## Manuscript and attribution

The US Letter PDF uses Chromium, local KaTeX and the vector figure. The standalone LuaLaTeX source includes a TikZ rendering of the same figure. Compile twice with Libertinus fonts for a separately typeset version.

AI tools assisted with writing, analysis, code and independent verification. The two reductions share data and scientific libraries. Agreement cannot exclude shared systematic errors.

Code is licensed under MIT. The manuscript and original figure are licensed under CC BY 4.0. Third-party data retain their original terms. See [LICENSE](LICENSE) and the paper’s data acknowledgments.
