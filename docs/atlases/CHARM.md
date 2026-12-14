# CHARM: the Cortical Hierarchy Atlas of the Rhesus Macaque

The Cortical Hierarchy Atlas of the Rhesus Macaque (CHARM; Jung et al., 2021) partitions the
macaque cerebral cortex (neocortex and allocortex) across six nested spatial scales (`scale-1` to
`scale-6`). Level 1 defines the four cortical lobes (frontal, parietal, temporal, occipital).
Each finer level subdivides the regions of the level above it down to level 6, which follows
the D99 cortical parcellation (Reveley et al., 2017) with small regions (< 13.5 mm^3) merged
for fMRI robustness. Each region uses one bilateral label across both hemispheres.

## Methods

Jung et al. (2021) started from D99 version 1.2a, manually corrected two discontinuous areas
(areas 1-2 and 24a) following Saleem and Logothetis (2012), warped D99 nonlinearly to NMT v2,
masked cortical labels with the template cortical gray-matter sheet, retained each region's
largest connected component, and dilated labels with AFNI `3dROIMaker` to fill unlabeled cortex.
In directory version 21 of NMT v2.0, AFNI removed hippocampal regions from CHARM to eliminate
overlap with SARM.

## Files

- `tpl-NMT31Asym_atlas-CHARM_scale-<N>_res-1_dseg.nii.gz` and `..._res-2_dseg.nii.gz` (`N = 1..6`):
  unscaled `int16` discrete parcellations on the 0.25 mm full-head grid (`res-1`) and 0.5 mm
  brain-focused grid (`res-2`), from AFNI's `CHARM_<N>_in_NMT_v2.0_asym_fh.nii.gz` and
  `CHARM_<N>_in_NMT_v2.0_asym_05mm.nii.gz`.
- `tpl-NMT31Asym_atlas-CHARM_scale-<N>_dseg.tsv` and `..._dseg.json`:
  BIDS lookup tables parsed from AFNI's `tables_CHARM/CHARM_key_<N>.txt` (`index`, `name`,
  `abbreviation`, `first_level`, `last_level`). Levels 1 to 6 hold 4, 17, 36, 54, 88, and 134
  labeled regions in both `res-1` and `res-2`. The 12 unreferenced hippocampal rows still listed
  in AFNI's v2.0 `CHARM_key_{3..6}.txt` (indices 140-147, removed from the images in NMT v2.0
  directory version 21 and later dropped from AFNI's v2.1 tables) are omitted here so every
  table row corresponds to voxels present in the parcellation images.
- Per-region AFNI `IsoSurface` boundary meshes (333 `.gii` files in `NMT_v2.0_asym_surfaces/atlases/CHARM/`)
  are omitted to keep the repository lightweight; they remain available in the upstream AFNI archive.

## License

`CC0-1.0`, matching the template and `tpl-NMT31Sym`. Upstream AFNI documentation states no
separate license for CHARM, which was created by US Government employees at NIMH.

## References

- Jung B, Taylor PA, Seidlitz J, Sponheim C, Perkins P, Ungerleider LG, Glen D, Messinger A (2021).
  A comprehensive macaque fMRI pipeline and hierarchical atlas. NeuroImage 235:117997.
  https://doi.org/10.1016/j.neuroimage.2021.117997
- Reveley C, Gruslys A, Ye FQ, Glen D, Samaha J, Russ BE, Saad Z, Seth AK, Leopold DA, Saleem KS
  (2017). Three-Dimensional Digital Template Atlas of the Macaque Brain. Cereb Cortex
  27(9):4463-4477. https://doi.org/10.1093/cercor/bhw248
- Saleem KS, Logothetis NK (2012). A Combined MRI and Histology Atlas of the Rhesus Monkey Brain in
  Stereotaxic Coordinates. Academic Press.
