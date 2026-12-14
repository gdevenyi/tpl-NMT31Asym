# The NIMH Macaque Template v2 (NMT v2), asymmetric

The asymmetric NIMH Macaque Template, version 2.0 (Jung et al., 2021), is an in vivo population
average of T1-weighted MDEFT MRI scans from 31 adult rhesus macaques (*Macaca mulatta*). It is
aligned to the Horsley-Clarke stereotaxic plane (Horsley & Clarke, 1908) with the origin `(0, 0, 0)`
at ear bar zero (EBZ). This dataset is the asymmetric twin of TemplateFlow's existing symmetric
template (`tpl-NMT31Sym`).

## Methods

Jung et al. (2021) built NMT v2 from the 31 adult rhesus macaque scans originally assembled for
NMT v1 (Seidlitz et al., 2018) through iterative nonlinear registration and group averaging in
true (non-mirrored) anatomical orientation, preserving natural hemispheric asymmetries. The
template includes a brain mask, a 5-class tissue segmentation, cortical gray-matter, cerebellum,
ventricle, and hemisphere masks, CIVET-Macaque cortical surface meshes (Lepage et al., 2021),
and three parcellation atlases: CHARM (cortical hierarchy), SARM (subcortical hierarchy), and
D99 (version 1.2a warped to NMT v2.0).

## Curation notes

- Source distribution: AFNI `NMT_v2.0_asym.tgz` (directory version 21, SHA-256
  `07252ae481b39a0f2785a05198b17381f7b45f0f46220dc6ff6a87878429dd9a`), distributed at
  https://afni.nimh.nih.gov/pub/dist/atlases/macaque/nmt/NMT_v2.0_asym.tgz. AFNI's original
  README is kept verbatim as `docs/NMTv2-README.md`.
- TemplateFlow version pairing: NMT v2.0 asymmetric matches existing `tpl-NMT31Sym` (v2.0
  symmetric) in grid geometry, label conventions, and atlas versions. Note that AFNI also
  distributes a newer NMT v2.1 (`NMT_v2.1_asym.tgz`, adding lateralized `+500` right-hemisphere
  CHARM/SARM labels and `+1000` SARM index offset); v2.1 can be tracked as a separate update
  coordinated with `tpl-NMT31Sym`.
- Header standardization: All volumetric NIfTI files retain exact AFNI RAS+ grids (`res-1`
  0.25 mm full-head, `400 x 400 x 300`, origin `[-49.875, -38.75, -20.5]`; `res-2` 0.5 mm
  brain-focused FOV, `128 x 156 x 100`, origin `[-31.75, -27.625, -7.875]`), `mm` spatial units,
  `sform_code = 5`, `qform_code = 5`, and unscaled integer storage (`int16` for `T1w` and all
  `dseg` volumes, including tissue segmentation converted from `uint8`; `uint8` for masks).
- Lookup tables: CHARM scales 3-6 omit the 12 unreferenced hippocampal table rows (indices
  140-147) removed from AFNI's images in directory version 21. Resolution-specific `res-2` lookup
  tables are included for SARM scales 3-6 (6 tiny/inferior regions absent in the 0.5 mm FOV) and
  D99 (`index 6`, `v23a`, absent in the 0.5 mm asymmetric image).
- Omitted upstream files: The 831 per-region AFNI `IsoSurface` boundary meshes (`atlases/CHARM`
  and `atlases/SARM`, 611 MB uncompressed) and redundant 5D stacked CHARM/SARM volumes are
  omitted to keep the dataset compact; all 12 whole-hemisphere CIVET cortical surfaces are
  included.

| Files | Content |
|---|---|
| `res-1` `T1w` | Full-head 0.25 mm T1w average (`400 x 400 x 300`, values 1-1025) |
| `res-2` `T1w` | Brain-focused 0.5 mm T1w average (`128 x 156 x 100`, values 1-1025) |
| `desc-brain_T1w` | Skull-stripped T1w template (values 0-1024) |
| `desc-brain_mask` | Whole-brain mask including cerebellum (`{0, 1}`) |
| `desc-tissues_dseg` | 5-class tissue segmentation (`tpl-NMT31Asym_desc-tissues_dseg.tsv`) |
| `desc-GM_mask` | Cortical gray-matter sheet mask (`{0, 1}`) |
| `desc-cerebellum_mask`, `desc-ventricles_mask` | Cerebellum and ventricle masks (`{0, 1}`) |
| `desc-hemi_mask` | Hemisphere mask (`1` = right hemisphere, `x > 0`; `2` = left hemisphere, `x < 0`) |
| `hemi-{L,R}[_desc-inf300]_{white,pial,midthickness}.surf.gii` | CIVET-Macaque cortical surfaces (40,962 vertices, 81,920 faces) |
| `atlas-CHARM` (`scale-1`..`scale-6`) | Cortical Hierarchy Atlas of the Rhesus Macaque |
| `atlas-SARM` (`scale-1`..`scale-6`) | Subcortical Atlas of the Rhesus Macaque |
| `atlas-D99` | D99 digital macaque atlas v1.2a warped to NMT v2.0 asymmetric |

## License

The template, CHARM, and SARM are distributed under `CC0-1.0` (see `LICENSE`), matching
`tpl-NMT31Sym` and reflecting US Government work by NIMH employees. D99 is distributed under
`LicenseRef-D99` (`docs/licenses/LicenseRef-D99.txt`), mirroring `tpl-NMT31Sym`; maintainers
may retain or exclude `atlas-D99` according to Archive policy for `LicenseRef-D99`.

## References

- Hartig R, Glen D, Jung B, Logothetis NK, Paxinos G, Garza-Villarreal EA, Messinger A, Evrard HC
  (2021). The Subcortical Atlas of the Rhesus Macaque (SARM) for neuroimaging. NeuroImage
  235:117996. https://doi.org/10.1016/j.neuroimage.2021.117996
- Horsley V, Clarke RH (1908). The structure and functions of the cerebellum examined by a new
  method. Brain 31(1):45-124. https://doi.org/10.1093/brain/31.1.45
- Jung B, Taylor PA, Seidlitz J, Sponheim C, Perkins P, Ungerleider LG, Glen D, Messinger A (2021).
  A comprehensive macaque fMRI pipeline and hierarchical atlas. NeuroImage 235:117997.
  https://doi.org/10.1016/j.neuroimage.2021.117997
- Lepage C, Wagstyl K, Jung B, Seidlitz J, Sponheim C, Ungerleider L, Wang X, Evans AC, Messinger A
  (2021). CIVET-Macaque: An automated pipeline for MRI-based cortical surface generation and
  cortical thickness in macaques. NeuroImage 227:117622.
  https://doi.org/10.1016/j.neuroimage.2020.117622
- Reveley C, Gruslys A, Ye FQ, Glen D, Samaha J, Russ BE, Saad Z, Seth AK, Leopold DA, Saleem KS
  (2017). Three-Dimensional Digital Template Atlas of the Macaque Brain. Cereb Cortex
  27(9):4463-4477. https://doi.org/10.1093/cercor/bhw248
- Seidlitz J, Sponheim C, Glen D, Ye FQ, Saleem KS, Leopold DA, Ungerleider L, Messinger A (2018). A
  population MRI brain template and analysis tools for the macaque. NeuroImage 170:121-131.
  https://doi.org/10.1016/j.neuroimage.2017.04.063
