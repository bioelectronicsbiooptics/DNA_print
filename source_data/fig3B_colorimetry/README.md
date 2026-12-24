# Fig. 3B – CIE 1931 chromaticity of DNA-containing inks

`uvvis_to_cie_d65_2deg.py` converts UV–vis absorbance spectra into CIE 1931 chromaticity coordinates and CIELAB values, and computes the differences between each DNA-containing ink and its DNA-free counterpart.

## Method
- Transmittance T = 10^(−A) over 380–780 nm
- CIE 1931 2° standard observer, D65 illuminant, ASTM E308 integration (colour-science)
- Outputs per spectrum: X, Y, Z, x, y, L\*, a\*, b\*, C\*ab, h
- Outputs per pair: chromaticity displacement Δ(x,y), ΔE\*ab with ΔL\*, ΔC\*ab and ΔH\*ab, and the Pearson correlation between the paired absorbance spectra

## Input
The UV–vis export (Cary CSV) has paired wavelength/absorbance columns for ten spectra: black, purple, blue, red and yellow inks, each `original` and `dna`. The file is not included in this repository.

The source labels are kept as measured. In Fig. 3B, blue corresponds to the cyan (C) ink and red to the magenta (M) ink. The purple ink is not shown in the figure.

## Usage
```
python uvvis_to_cie_d65_2deg.py --input Export_Data_color_ink.csv --output-root results
```
This writes the following to `results/`:
- `tables/cie_coordinates_D65_2deg.csv`
- `tables/original_vs_DNA_pairwise_metrics.csv`
- figures
- `run_metadata.json`

## Environment
Python 3.12.13, colour-science 0.4.7, NumPy 2.5.2, Matplotlib 3.11.1
