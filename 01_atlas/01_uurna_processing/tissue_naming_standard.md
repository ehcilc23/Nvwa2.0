# UURNA Atlas Cross-Batch Tissue Naming Standard

Applicable batches: `UURNA_1`, `UURNA_1b`, `UURNA_2`, `UURNA_3`.

This document defines the canonical tissue labels and cross-batch alias mappings used across the UURNA-seq atlas processing, merging, QC summarization, and downstream analyses.

## 1. General Naming Conventions

- Multi-word tissue names use **PascalCase** with no spaces or underscores (e.g., `AdrenalGland`, `LargeIntestine`, `LymphNode`).
- Exact letter casing is mandatory. For example, brainstem must be written as `BrainStem`, never `Brainstem`.
- Established single-word tissue names remain unchanged (e.g., `Heart`, `Liver`, `Kidney`).
- Brown adipose tissue and white adipose tissue retain their established abbreviations `BAT` and `WAT` as distinct tissue labels.
- The no-underscore PascalCase rule applies strictly to tissue names; batch identifiers (`UURNA_1`, etc.), sample IDs, and file suffixes retain their standard naming conventions.
- These canonical names apply consistently across object metadata, grouping tables, figure labels, and downstream output filenames.

### Designated Canonical Multi-Word Names

| Anatomical Structure | Canonical Tissue Name |
|---|---|
| Adrenal gland | `AdrenalGland` |
| Thyroid gland | `ThyroidGland` |
| Pituitary gland | `PituitaryGland` |
| Brain stem | `BrainStem` |
| Spinal cord | `SpinalCord` |
| Large intestine | `LargeIntestine` |
| Lymph node | `LymphNode` |

## 2. `UURNA_1` Tissue Mapping

| Original Tissue Label | Canonical Tissue Name | Rule |
|---|---|---|
| `Adrenal gland` | `AdrenalGland` | Format standardization |
| `Aorta` | `Vasculature` | Cross-batch grouping rule |
| `BAT` | `BAT` | Unchanged |
| `Brainstem` | `BrainStem` | Case standardization |
| `Colon` | `LargeIntestine` | Cross-batch grouping rule |
| `Heart` | `Heart` | Unchanged |
| `Hypothalamus` | `Diencephalon` | Cross-batch grouping rule |
| `Kidney` | `Kidney` | Unchanged |
| `Liver` | `Liver` | Unchanged |
| `Ovary` | `Ovary` | Unchanged |
| `Pituitary gland` | `PituitaryGland` | Format standardization |
| `Spinal cord` | `SpinalCord` | Format standardization |
| `Thyroid gland` | `ThyroidGland` | Format standardization |
| `WAT` | `WAT` | Unchanged |

Total canonical tissues in `UURNA_1`: **14**

```text
AdrenalGland, Vasculature, BAT, BrainStem, LargeIntestine, Heart,
Diencephalon, Kidney, Liver, Ovary, PituitaryGland, SpinalCord,
ThyroidGland, WAT
```

The mappings `Colon -> LargeIntestine`, `Aorta -> Vasculature`, and `Hypothalamus -> Diencephalon` define project-wide cross-batch anatomical groupings for integrated downstream analysis; original dissection labels should remain traceable in raw metadata.

## 3. `UURNA_1b` Tissue Mapping (`Brain`)

All cells in `UURNA_1b` are assigned the canonical tissue label `Brain`.

| Original Metadata / Historical Note | Canonical Tissue Name |
|---|---|
| Brain tissue without subregion field | `Brain` |
| Historical summary label `Brain (pooled)` | `Brain` |
| Earlier working label `Brain_region_unspecified` | `Brain` |

`Brain` is retained as a standalone tissue label for this batch, kept distinct from specific brain subregions in other batches (`BrainStem`, `Cerebellum`, `Diencephalon`, `Telencephalon`), and is not subdivided or reassigned to a specific subregion.

## 4. `UURNA_2` Tissue Mapping

| Original Tissue Label | Canonical Tissue Name |
|---|---|
| `Adrenal` | `AdrenalGland` |
| `Heart` | `Heart` |
| `Kidney` | `Kidney` |
| `Large_intestine` | `LargeIntestine` |
| `Liver` | `Liver` |
| `Lung` | `Lung` |
| `Lymph_node` | `LymphNode` |
| `Lymph` | `LymphNode` |
| `Muscle` | `Muscle` |
| `Ovary` | `Ovary` |
| `Prostate` | `Prostate` |
| `Spinal_cord` | `SpinalCord` |
| `Stomach` | `Stomach` |
| `Testis` | `Testis` |
| `Thymus` | `Thymus` |
| `Thyroid` | `ThyroidGland` |
| `Vasculature` | `Vasculature` |

Total canonical tissues in `UURNA_2`: **16**

Note: The `UURNA_W` (`UURNA_2`) source object contains both `Lymph` and `Lymph_node`, which are unified into `LymphNode`; this alias unification is verified against historical per-tissue cell count summaries.

```text
AdrenalGland, Heart, Kidney, LargeIntestine, Liver, Lung, LymphNode,
Muscle, Ovary, Prostate, SpinalCord, Stomach, Testis, Thymus,
ThyroidGland, Vasculature
```

## 5. `UURNA_3` Tissue Mapping

Derived from tissue labels present in the `UURNA_3` DGE matrices (including epididymis and testis):

| Original Tissue Label | Canonical Tissue Name |
|---|---|
| `BrainStem` | `BrainStem` |
| `Cerebellum` | `Cerebellum` |
| `Diencephalon` | `Diencephalon` |
| `Epididymis` | `Epididymis` |
| `Pituitary` | `PituitaryGland` |
| `SpinalCord` | `SpinalCord` |
| `Telencephalon` | `Telencephalon` |
| `Testis` | `Testis` |

Total canonical tissues in `UURNA_3`: **8**

```text
BrainStem, Cerebellum, Diencephalon, Epididymis, PituitaryGland,
SpinalCord, Telencephalon, Testis
```

## 6. Cross-Batch Consistency Matrix

| Canonical Tissue Name | `UURNA_1` | `UURNA_1b` | `UURNA_2` | `UURNA_3` |
|---|---|---|---|---|
| `AdrenalGland` | `Adrenal gland` | — | `Adrenal` | — |
| `ThyroidGland` | `Thyroid gland` | — | `Thyroid` | — |
| `PituitaryGland` | `Pituitary gland` | — | — | `Pituitary` |
| `BrainStem` | `Brainstem` | — | — | `BrainStem` |
| `SpinalCord` | `Spinal cord` | — | `Spinal_cord` | `SpinalCord` |
| `LargeIntestine` | `Colon` | — | `Large_intestine` | — |
| `Vasculature` | `Aorta` | — | `Vasculature` | — |
| `Diencephalon` | `Hypothalamus` | — | — | `Diencephalon` |
| `Brain` | — | Brain (subregion unspecified) | — | — |

`Heart`, `Kidney`, `Liver`, and `Ovary` share identical names across `UURNA_1` and `UURNA_2`; `Testis` shares an identical name across `UURNA_2` and `UURNA_3`. `Lymph_node` and `Lymph` in `UURNA_2` both map to `LymphNode`. A dash (`—`) indicates that the tissue is not present in that batch.

## 7. Application and Traceability Guidelines

1. Always resolve aliases using the `(batch, original_tissue)` mapping table rather than generic underscore stripping, which would miss `Adrenal`, `Pituitary`, `Thyroid`, `Lymph`, and the three cross-batch groupings in `UURNA_1` (`Colon`, `Aorta`, `Hypothalamus`).
2. When applying the standard in exploratory workflows, retain original labels in `tissue_original` where needed and store standardized names in `tissue` for all downstream analyses and visualizations (note: `06_standardize_tissues.R` updates `tissue`, `orig.ident`, cell names, identity labels, and `@misc` in place and records `tissue_original_stored = FALSE` in `@misc$tissue_naming`).
3. For `UURNA_1b` cells lacking a raw tissue/subregion column, keep `tissue_original` as missing (`NA`) while setting `tissue = "Brain"`, avoiding conflation of curated batch labels with raw metadata.
4. Mapping is idempotent: inputs already using canonical names remain unchanged upon re-application.
5. Any tissue label outside the canonical allowlist must be explicitly mapped and added to this specification before integration.
6. Output filenames use canonical tissue names in the tissue prefix while keeping standard underscores in suffixes (e.g., `AdrenalGland_filtered_counts.rds`, `LargeIntestine_filtered_counts.rds`, `PituitaryGland.dge.txt.gz`).
