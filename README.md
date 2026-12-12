# PC-6667 · Evolution of plasma waterbags and the residual free energy

A level-resolved dissipation balance gives the waterbag and Gardner-energy evolution for specified weak smoothing, including a locally energy-conserving collision model. A separate three-term decomposition identifies where the residual gap resides. Reanalysis of six phase-space snapshots shows that noninterval velocity layers account for 20.7% of the displayed late electron kinetic energy, versus 1.2% in the late pair plasma.

[Derivation, comparison and limits](proof.md) · [Audit](audit.md) · [Work log](log.md) · [Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6667)

Run the geometry certificate with standard Python and the evolution test with NumPy and SciPy installed.

```sh
python3 -I -B verify.py
python3 -B independent.py
```

To reproduce the published-figure analysis, obtain the [source PDF](https://arxiv.org/pdf/2409.01742) and pass its filename to the following command using Python 3.11 or newer with NumPy, Pillow, pypdf and pdfplumber. The script checks the PDF checksum. The published figures themselves remain in the original article.

```sh
python3 -B figure.py ewart.pdf
```

[Exact output](check_output.txt) · [Evolution test](independent_output.txt) · [Figure-derived values](figure_output.csv) · [Tool log](trace/tools.json) · [License](LICENSE.md)

The [finite-interval production law](proof.md#weak-balance-including-finite-width-top-hats) retains the jumps of the level volumes. It applies from the initial top hat under a weighted initial trace and the weak stop-loss balance. The product-density formula has additional level and time regularity hypotheses. The geometric image diagnostic is independent of those dynamical assumptions.
