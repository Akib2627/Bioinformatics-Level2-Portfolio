# 08 - AMR & Virulence Visualization

**Syllabus reference:** Module 4 (Virulence/AMR gene detection) and
Module 9, Class 24 (AMR Surveillance / Resistome tracking).

Turns tabular AMR and virulence-factor screening results into
publication-style figures.

| File | Description |
|---|---|
| [`amr_alluvial_plot.R`](amr_alluvial_plot.R) | Three-axis alluvial diagram: Strain -> Resistance Mechanism -> Resistance Gene (ARO term). |
| [`virulence_factor_heatmap.R`](virulence_factor_heatmap.R) | Strain x virulence-gene presence/absence heatmap, split and coloured by mechanism class (adherence, toxin, iron uptake, etc.). |

## Inputs

Both scripts expect an Excel export of results generated in
`../05_comparative_genomics_and_typing/`:

* `amr_alluvial_plot.R` reads an AMR results table (e.g. from
  `amr_gene_detection_abricate_rgi.sh` / the RGI web tool).
* `virulence_factor_heatmap.R` reads a VFDB/VFanalyzer export (see
  `../05_comparative_genomics_and_typing/virulence_factor_identification.md`).
