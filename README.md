# Re-analysing an undergraduate thesis: are these HSP90 inhibitors selective?

A statistical re-analysis of my own 2020 undergraduate thesis, in which two
phenylthiazolo-naphthoquinone hybrids were designed as HSP90 inhibitors, synthesised,
and tested against a breast cancer line (MDA-MB-231) and a non-cancerous line
(HEK293A).

The original work reported each EC50 as a point estimate and concluded there was no
selectivity, without a statistical test. This repository recovers the data from the
published figures, refits the dose-response curves, and puts a confidence interval on
every claim.

![Re-analysis](figures/reanalysis_hsp90.png)

## What changed

| | Original thesis | This re-analysis |
|---|---|---|
| EC50, MDA-MB-231 | 8.5 µM | 8.44 µM (95% CI 6.36–12.38) |
| EC50, HEK293A | 5.2 µM | 5.09 µM (95% CI 3.94–6.93) |
| Compound 9 | "not determined" | > 50 µM |
| Selectivity | "no selectivity observed" | SI = 0.58 (95% CI 0.27–1.25), p = 0.12 |
| Power | not reported | 34% — the study could not answer its own question |

The refit reproduces the published EC50 values, which validates the data recovery.

**The conclusion holds, but for a different reason.** The thesis said there was no
selectivity because the two EC50 values looked similar. They are not similar: they
differ 1.7-fold, and in the unfavourable direction — the compound is *more* potent
against the non-cancerous line. The confidence interval spans 1, so the experiment
cannot resolve even the direction of the effect. With n = 3 and the observed spread,
the design had 34% power; detecting that effect at 80% would need 7 replicates per
group.

**A pairing sensitivity check.** The thesis implies each biological replicate tested
both cell lines on the same day, which would licence a paired test. The figure does not
say which point goes with which, so all six pairings were evaluated: p ranges from
0.012 to 0.287 and only one of the six is significant. Pairing does not rescue the
analysis either.

## Two errors found in the original

1. **Compounds swapped in the Results text.** Page 33 states that compound 5 failed to
   reach 50% inhibition and that compound 9 gave an EC50 of 8.5 µM. Figure 15, the
   abstract, the Figure 16 caption, the discussion and the conclusions all say the
   active compound is 5. A transcription error in one paragraph.

2. **Elemental analysis miscalculated.** The reported figures for compounds 5 and 9 do
   not match their own molecular formulas — both list over 30% hydrogen, which is
   impossible for those structures. The precursor (compound 3) matches the theoretical
   values to two decimals, confirming the thesis reports calculated rather than measured
   values; the other two were simply computed wrong.

| Compound | | C | H | N | S |
|---|---|---|---|---|---|
| 3 · C₉H₈N₂S | theoretical | 61.34 | 4.58 | 15.90 | 18.19 |
| | thesis | 61.34 | 4.58 | 15.90 | 18.19 ✓ |
| 5 · C₁₉H₁₁ClN₂O₂S | theoretical | 62.21 | 3.02 | 7.64 | 8.74 |
| | thesis | 52.72 | **30.57** | 5.59 | 2.74 ✗ |
| 9 · C₂₅H₁₆N₂O₂S | theoretical | 73.51 | 3.95 | 6.86 | 7.85 |
| | thesis | 54.38 | **34.71** | 4.39 | 2.50 ✗ |

## Why the lack of selectivity makes sense

The 1,4-naphthoquinone scaffold does not act on HSP90 alone. It is the same structure
found in menaquinones, and its redox cycle generates reactive oxygen species in any
cell that metabolises it. If much of the cytotoxicity comes from ROS rather than from
HSP90 inhibition, it would not discriminate between a tumour cell and a healthy one —
which is what the EC50 values show. A viability assay on its own cannot separate the
two mechanisms.

## Data

No raw records survive from the original experiments. The data were recovered from the
published figures by pixel analysis:

- `data/fig15_viability.csv` — 32 viability readings (2 compounds × 2 cell lines ×
  8 concentrations) from Figure 15, a representative experiment with technical triplicates.
- `data/fig16_ec50.csv` — the 6 EC50 values (3 biological replicates × 2 cell lines)
  from Figure 16.

Calibration was validated three ways: the recovered x-positions match the eight
protocol concentrations, the refitted EC50 values match those published to within
0.06 µM, and the standard errors recomputed from the recovered replicates match the
plotted error bars to within 0.04 µM.

Two caveats are worth stating plainly. One EC50 per group sat on the edge of its bar
and was reconstructed from the published mean; the agreement of the recomputed SEM with
the drawn error bar is what supports it. Two compound-9 points in HEK293A are hidden
behind compound-5 markers and could not be recovered — they affect nothing, since
compound 9 is inactive across the range.

## Methods

- Four-parameter log-logistic fit with `nls()` and `SSfpl()` in base R. EC50 confidence
  intervals by profile likelihood (`confint`); confidence band for the curve by the
  delta method.
- Selectivity index as the ratio of geometric mean EC50 values, with a Welch t-test on
  log(EC50).
- Power from `power.t.test()`.

No external R packages are required.

## Running it

```r
source("run_all.R")
```

Outputs land in `results/` and `figures/`. To redo the extraction from the thesis PDF:

```bash
pip install pypdfium2 pillow scipy numpy
python python/extract_figure_data.py path/to/thesis.pdf
```

## Layout

```
├── run_all.R
├── R/
│   ├── 01_dose_response.R     4PL fits, EC50 with CI
│   ├── 02_selectivity.R       selectivity index, pairing sensitivity, power
│   └── 03_figure.R            the figure above
├── python/
│   └── extract_figure_data.py recovers the CSVs from the thesis figures
├── data/
├── figures/
└── results/                   generated
```

## Source

Simonetti Macaya, S. (2020). *Síntesis y evaluación antitumoral de moléculas híbridas
feniltiazolo-naftoquinona como inhibidores de HSP90.* Memoria de Título, Ingeniería en
Biotecnología, Universidad Andrés Bello, Viña del Mar, Chile. Supervisors: Dr. Jorge
Soto Delgado and Dr. Fernando Faunes Quinteros. Funded by Proyecto Núcleo UNAB
DI-37-18/N.

## Author

Stefano Simonetti Macaya — MSc, doctoral researcher (Dr. sc. hum., Heidelberg), working
as a biostatistician at ICANS Strasbourg.
[ORCID 0000-0002-0624-102X](https://orcid.org/0000-0002-0624-102X)

## Licence

MIT, for the code. The thesis figures from which the data were recovered remain the
author's own work.
