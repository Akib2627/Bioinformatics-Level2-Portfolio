# iTOL Annotation Templates

Drag-and-drop dataset files for the [iTOL](https://itol.embl.de/) web
server, used to annotate the core-genome tree produced by
`../core_genome_phylogeny_iqtree.sh`.

| File | iTOL dataset type | Description |
|---|---|---|
| [`colorstrip_by_strain.itol.txt`](colorstrip_by_strain.itol.txt) | `DATASET_COLORSTRIP` | Colours each leaf/strain by its own identity. |
| [`colorstrip_by_isolation_source.itol.txt`](colorstrip_by_isolation_source.itol.txt) | `DATASET_COLORSTRIP` | Colours each leaf by clinical/isolation source (e.g. sputum, urine). |
| [`simplebar_dataset.itol.txt`](simplebar_dataset.itol.txt) | `DATASET_SIMPLEBAR` | Attaches a numeric bar (e.g. a gene count or quality metric) next to each leaf. |

## How to use

1. Upload your tree file (e.g. `core_genome_tree.treefile`) to
   [itol.embl.de](https://itol.embl.de/).
2. Open the **Datasets** tab and drag one of these `.txt` files onto the
   tree, or use **Upload annotation files**.
3. Edit the `DATA` section at the bottom of each template (leaf IDs, colors,
   labels, or values) to match your own strains before uploading.
