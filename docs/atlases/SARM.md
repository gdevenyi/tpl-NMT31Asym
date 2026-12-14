# SARM: the Subcortical Atlas of the Rhesus Macaque

The Subcortical Atlas of the Rhesus Macaque (SARM v1.0; Hartig et al., 2021) parcellates the
macaque subcortex across six nested scales (`scale-1` to `scale-6`), using nomenclature aligned
with Paxinos et al. Level 1 partitions the subcortex into five primary divisions
(telencephalon, diencephalon, mesencephalon, metencephalon, and myelencephalon). Levels 1 to 6
contain 5, 15, 35, 70, 167, and 206 bilateral labels at `res-1` (0.25 mm).

## Methods

Hartig et al. (2021) delineated subcortical structures on high-resolution ex vivo MRI guided by
histology, warped the atlas to NMT v2, manually refined region boundaries on the template, and
aggregated fine regions into six nested anatomical levels. Subcortical gray-matter regions in
NMT v2 tissue segmentation derive from SARM outside the cerebellum (Jung et al., 2021).

## Files

- `tpl-NMT31Asym_atlas-SARM_scale-<N>_res-1_dseg.nii.gz` and `..._res-2_dseg.nii.gz` (`N = 1..6`):
  unscaled `int16` discrete parcellations on the 0.25 mm full-head grid (`res-1`) and 0.5 mm
  brain-focused grid (`res-2`), from AFNI's `SARM_<N>_in_NMT_v2.0_asym_fh.nii.gz` and
  `SARM_<N>_in_NMT_v2.0_asym_05mm.nii.gz`.
- `tpl-NMT31Asym_atlas-SARM_scale-<N>_dseg.tsv` and `..._dseg.json`:
  BIDS lookup tables parsed from AFNI's `tables_SARM/SARM_key_<N>.txt`. Every label present in
  `res-1` appears in the scale-level TSV.
- `tpl-NMT31Asym_atlas-SARM_scale-{3,4,5,6}_res-2_dseg.tsv`:
  resolution-specific lookup tables for the 0.5 mm `res-2` images, which omit six small or
  inferior regions present in `res-1` due to the smaller `res-2` field of view and voxel size:
  index 100 (`Pit`) at scales 3-4, and indices 81 (`MEm`), 101 (`APit`), 102 (`PPit`), 296
  (`obex`), and 317 (`pyx`) at scales 5-6.
- Per-region AFNI `IsoSurface` boundary meshes (498 `.gii` files in `NMT_v2.0_asym_surfaces/atlases/SARM/`)
  are omitted to keep the repository lightweight; they remain available in the upstream AFNI archive.

## License

`CC0-1.0`, matching the template and `tpl-NMT31Sym`. Upstream AFNI documentation states no
separate license for SARM.

## References

- Hartig R, Glen D, Jung B, Logothetis NK, Paxinos G, Garza-Villarreal EA, Messinger A, Evrard HC
  (2021). The Subcortical Atlas of the Rhesus Macaque (SARM) for neuroimaging. NeuroImage
  235:117996. https://doi.org/10.1016/j.neuroimage.2021.117996
- Jung B, Taylor PA, Seidlitz J, Sponheim C, Perkins P, Ungerleider LG, Glen D, Messinger A (2021).
  A comprehensive macaque fMRI pipeline and hierarchical atlas. NeuroImage 235:117997.
  https://doi.org/10.1016/j.neuroimage.2021.117997
- Paxinos G, Huang X-F, Petrides M, Toga AW (2009). The Rhesus Monkey Brain in Stereotaxic
  Coordinates, 2nd ed. San Diego: Elsevier Academic Press.
