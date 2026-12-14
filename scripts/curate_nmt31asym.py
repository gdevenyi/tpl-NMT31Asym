#!/usr/bin/env python3
"""Curate tpl-NMT31Asym (NIMH Macaque Template v2.0 Asymmetric) for TemplateFlow 2.0.

Reproducibly builds the TemplateFlow 2.0 dataset directory from AFNI's official
NMT_v2.0_asym.tgz distribution:
  https://afni.nimh.nih.gov/pub/dist/atlases/macaque/nmt/NMT_v2.0_asym.tgz

This script is the asymmetric twin of templateflow/tpl-NMT31Sym. It preserves exact
AFNI voxel grids and integer intensities (RAS+, mm units, sform_code=5, qform_code=5),
converts tissue segmentations from uint8 to unscaled int16 (TF715), filters lookup tables
to exact voxel-label parity (0 TF705 warnings), and emits full TemplateFlow 2.0 metadata
and documentation.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import tarfile
from pathlib import Path

import nibabel as nb
import numpy as np
import pandas as pd

ARCHIVE_URL = "https://afni.nimh.nih.gov/pub/dist/atlases/macaque/nmt/NMT_v2.0_asym.tgz"
ARCHIVE_SHA256 = "07252ae481b39a0f2785a05198b17381f7b45f0f46220dc6ff6a87878429dd9a"

LICENSE_D99_TEXT = """\
Welcome to the D99 macaque atlas. This text file briefly describes the files released with this atlas.
If you have questions regarding the use of any of these files, please contact the authors. You may also
post messages to the AFNI messageboard for AFNI specific questions.If you make use of the template
or atlas in your research, we ask you cite this paper:

          "Three-dimensional digital template atlas of the macaque brain"
          Reveley, Gruslys, Ye, Samaha, Glen, Russ, Saad, Seth, Leopold, Saleem,
          Cerebral Cortex, 2016, in press

Note the atlas dataset may not be modified or redistributed without prior
consent from the authors.

Please contact glend@mail.nih.gov or saleemks@mail.nih.gov with questions,
comments and suggestions.
"""

US_GOV_NOTICE = """\


RELICENSED DERIVATIVE WORK

This work is a derivation of original work by US Government employees.
The original work can be found (at the time of writing) at
<https://afni.nimh.nih.gov/pub/dist/atlases/macaque/nmt/NMT_v2.0_asym.tgz>.
Please cite the original authors in any work or product based on this material,
as indicated by the datasets' metadata.

Although it was originally distributed without an explicit copyright note,
the following text would apply:

                          PUBLIC DOMAIN NOTICE
                   National Institute of Mental Health

This dataset is a "United States Government Work" under the terms of the
United States Copyright Act.  It was created as part of the authors'
official duties as United States Government employees and thus cannot
be copyrighted.  Data are freely available to the public for
use. The National Institute of Mental Health and the U.S. Government have not
placed any restriction on its use or reproduction.

Although all reasonable efforts have been taken to ensure the accuracy
and reliability of the software and data, the NIMH and the U.S.
Government do not and cannot warrant the performance or results that
may be obtained by using this software or data. The NIMH and the U.S.
Government disclaim all warranties, express or implied, including
warranties of performance, merchantability or fitness for any
particular purpose.

Please cite the authors in any work or product based on this material.
"""


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_nifti_unscaled(src: Path, dst: Path, dtype: np.dtype) -> tuple[nb.Nifti1Image, np.ndarray]:
    """Read a RAS+ AFNI NIfTI volume and write an unscaled NIfTI-1 file with sform=qform=5."""
    img = nb.load(src)
    ax = "".join(nb.aff2axcodes(img.affine))
    if ax != "RAS":
        raise ValueError(f"Expected RAS orientation in {src}, got {ax}")
    data = np.rint(np.asanyarray(img.dataobj)).astype(dtype)
    affine = np.array(img.affine, dtype=np.float64)

    out_hdr = nb.Nifti1Header()
    out_hdr.set_data_shape(data.shape)
    out_hdr.set_data_dtype(dtype)
    out_hdr.set_xyzt_units("mm")
    out_hdr.set_sform(affine, code=5)
    out_hdr.set_qform(affine, code=5)
    out_hdr.set_slope_inter(1.0, 0.0)

    out_img = nb.Nifti1Image(data, affine, header=out_hdr)
    dst.parent.mkdir(parents=True, exist_ok=True)
    nb.save(out_img, dst)
    return out_img, data


def write_tsv_raw(path: Path, columns: list[str], rows: list[list[str]]) -> None:
    lines = ["\t".join(columns)]
    for r in rows:
        lines.append("\t".join(str(v) for v in r))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_json(path: Path, obj: dict) -> None:
    path.write_text(json.dumps(obj, indent=2) + "\n", encoding="utf-8")


def parse_hierarchy_key(path: Path) -> pd.DataFrame:
    raw = pd.read_csv(path, sep="\t")
    return pd.DataFrame(
        {
            "index": raw["Index"].astype(int),
            "name": raw["Full_Name"].astype(str),
            "abbreviation": raw["Abbreviation"].astype(str),
            "first_level": raw["First_Level"].astype(int),
            "last_level": raw["Last_Level"].astype(int),
        }
    )


def parse_d99_table(path: Path) -> pd.DataFrame:
    rows = []
    with path.open("r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            parts = line.split(None, 1)
            rows.append((int(parts[0]), parts[1].strip()))
    return pd.DataFrame(rows, columns=["index", "name"])


def write_df_tsv(path: Path, df: pd.DataFrame) -> None:
    cols = list(df.columns)
    rows = [[str(v) for v in rec] for rec in df.itertuples(index=False, name=None)]
    write_tsv_raw(path, cols, rows)


def build_docs(out_dir: Path, src_dir: Path, cc0_text_path: Path) -> None:
    # 1. LICENSE
    cc0_text = cc0_text_path.read_text(encoding="utf-8").strip()
    if not cc0_text.startswith("SPDX-License-Identifier:"):
        cc0_text = "SPDX-License-Identifier: CC0-1.0\n\n" + cc0_text
    (out_dir / "LICENSE").write_text(cc0_text + US_GOV_NOTICE, encoding="utf-8")

    # 2. docs/licenses/LicenseRef-D99.txt
    lic_dir = out_dir / "docs" / "licenses"
    lic_dir.mkdir(parents=True, exist_ok=True)
    (lic_dir / "LicenseRef-D99.txt").write_text(LICENSE_D99_TEXT, encoding="utf-8")

    # 3. Verbatim upstream AFNI readme as docs/NMTv2-README.md
    shutil.copy2(src_dir / "readme.md", out_dir / "docs" / "NMTv2-README.md")

    # 4. Atlas documentation
    atlas_doc_dir = out_dir / "docs" / "atlases"
    atlas_doc_dir.mkdir(parents=True, exist_ok=True)

    (atlas_doc_dir / "CHARM.md").write_text(
        """\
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
""",
        encoding="utf-8",
    )

    (atlas_doc_dir / "SARM.md").write_text(
        """\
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
""",
        encoding="utf-8",
    )

    (atlas_doc_dir / "D99.md").write_text(
        """\
# D99: the D99 digital atlas of the macaque brain, in NMT v2 (asymmetric)

The D99 atlas (Reveley et al., 2017) provides a 3D MRI and histology-aligned parcellation of
the macaque brain based on Saleem and Logothetis (2012). This template holds D99 version 1.2a
warped to the asymmetric NMT v2.0 template by Jung et al. (2021), with 197 bilateral regions
(indices 2 to 224) at `res-1` (0.25 mm) and 196 regions at `res-2` (0.5 mm).

## Methods

Jung et al. (2021) manually repaired areas 1-2 and 24a on D99 version 1.2a, warped D99
nonlinearly to NMT v2, masked cortical regions with the NMT v2 cortical gray-matter sheet,
retained the largest connected component of each cortical region, dilated cortical labels with
AFNI `3dROIMaker` to fill unlabeled gray matter, kept warped subcortical nuclei intact, and
cropped the result to the NMT v2 brain mask.

## Files

- `tpl-NMT31Asym_atlas-D99_res-1_dseg.nii.gz` and `..._res-2_dseg.nii.gz`:
  unscaled `int16` parcellations on the 0.25 mm full-head grid (`res-1`, all 197 regions) and
  0.5 mm grid (`res-2`, 196 regions; index 6, `v23a`, is absent in AFNI's 0.5 mm asymmetric
  image).
- `tpl-NMT31Asym_atlas-D99_dseg.tsv`: BIDS lookup table (`index`, `name`) parsed from AFNI's
  `tables_D99/D99_labeltable.txt` (197 regions, applies to `res-1`).
- `tpl-NMT31Asym_atlas-D99_res-2_dseg.tsv`: resolution-specific lookup table (196 regions,
  excluding index 6 `v23a`, applies to `res-2`).

## License

`LicenseRef-D99` (`docs/licenses/LicenseRef-D99.txt`), taken verbatim from the README of D99
version 1.2a (`https://afni.nimh.nih.gov/pub/dist/atlases/macaque/D99_Saleem/archive/macaqueatlas_1.2a/README.txt`),
consistent with `tpl-NMT31Sym`: "Note the atlas dataset may not be modified or redistributed
without prior consent from the authors." The NMT v2.0 archive states no separate terms for D99.

## References

- Jung B, Taylor PA, Seidlitz J, Sponheim C, Perkins P, Ungerleider LG, Glen D, Messinger A (2021).
  A comprehensive macaque fMRI pipeline and hierarchical atlas. NeuroImage 235:117997.
  https://doi.org/10.1016/j.neuroimage.2021.117997
- Reveley C, Gruslys A, Ye FQ, Glen D, Samaha J, Russ BE, Saad Z, Seth AK, Leopold DA, Saleem KS
  (2017). Three-Dimensional Digital Template Atlas of the Macaque Brain. Cereb Cortex
  27(9):4463-4477. https://doi.org/10.1093/cercor/bhw248
- Saleem KS, Logothetis NK (2012). A Combined MRI and Histology Atlas of the Rhesus Monkey Brain in
  Stereotaxic Coordinates. Academic Press.
""",
        encoding="utf-8",
    )

    # 5. README.md
    (out_dir / "README.md").write_text(
        """\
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
""",
        encoding="utf-8",
    )

    # 6. CHANGES
    (out_dir / "CHANGES").write_text(
        """\
2.0.0 2026-12-14
  - Initial TemplateFlow 2.0 curation of NMT v2.0 asymmetric (`tpl-NMT31Asym`) from AFNI
    `NMT_v2.0_asym.tgz` (directory version 21, SHA-256
    `07252ae481b39a0f2785a05198b17381f7b45f0f46220dc6ff6a87878429dd9a`).
  - Added full-head (`res-1`, 0.25 mm) and brain-focused (`res-2`, 0.5 mm) T1w templates,
    skull-stripped T1w, brain/GM/cerebellum/ventricles/hemisphere masks, 5-class tissue
    segmentation (`int16`), 12 CIVET-Macaque cortical surfaces, and CHARM, SARM, and D99 atlases.
  - Filtered CHARM scales 3-6 tables to remove 12 unreferenced hippocampal rows and added
    resolution-specific `res-2` lookup tables for SARM scales 3-6 and D99.
""",
        encoding="utf-8",
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, help="Path to NMT_v2.0_asym.tgz (verified via SHA-256)")
    parser.add_argument("--unpacked-dir", type=Path, help="Path to already-unpacked NMT_v2.0_asym directory")
    parser.add_argument("--cc0-text", type=Path, required=True, help="Path to SPDX CC0-1.0 license text")
    parser.add_argument("--output-dir", type=Path, required=True, help="Target tpl-NMT31Asym directory")
    args = parser.parse_args()

    if args.archive is not None:
        digest = sha256_file(args.archive)
        if digest != ARCHIVE_SHA256:
            raise ValueError(f"SHA-256 mismatch for {args.archive}: {digest} != {ARCHIVE_SHA256}")
        print(f"Verified SHA-256 of {args.archive.name}: {digest}")

    if args.unpacked_dir is not None:
        src_dir = args.unpacked_dir
    elif args.archive is not None:
        extract_root = args.output_dir.parent / "_tmp_extract_nmt_asym"
        extract_root.mkdir(parents=True, exist_ok=True)
        with tarfile.open(args.archive, "r:gz") as tf:
            tf.extractall(extract_root, filter="data")
        src_dir = extract_root / "NMT_v2.0_asym"
    else:
        raise SystemExit("Provide --archive or --unpacked-dir.")

    out_dir = args.output_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    res_meta = {}
    res_map = [
        ("1", "NMT_v2.0_asym_fh", "NMT_v2.0_asym_fh"),
        ("2", "NMT_v2.0_asym_05mm", "NMT_v2.0_asym_05mm"),
    ]

    # 1. Core T1w, masks, and tissue segmentation
    for res_id, subdir, prefix in res_map:
        sdir = src_dir / subdir
        img_t1, _ = write_nifti_unscaled(
            sdir / f"{prefix}.nii.gz",
            out_dir / f"tpl-NMT31Asym_res-{res_id}_T1w.nii.gz",
            np.int16,
        )
        res_meta[res_id] = {
            "zooms": [round(float(z), 6) for z in img_t1.header.get_zooms()[:3]],
            "shape": [int(s) for s in img_t1.shape[:3]],
            "origin": [round(float(x), 6) for x in img_t1.affine[:3, 3]],
        }
        write_nifti_unscaled(
            sdir / f"{prefix}_SS.nii.gz",
            out_dir / f"tpl-NMT31Asym_res-{res_id}_desc-brain_T1w.nii.gz",
            np.int16,
        )
        write_nifti_unscaled(
            sdir / f"{prefix}_brainmask.nii.gz",
            out_dir / f"tpl-NMT31Asym_res-{res_id}_desc-brain_mask.nii.gz",
            np.uint8,
        )
        write_nifti_unscaled(
            sdir / f"{prefix}_GM_cortical_mask.nii.gz",
            out_dir / f"tpl-NMT31Asym_res-{res_id}_desc-GM_mask.nii.gz",
            np.uint8,
        )
        write_nifti_unscaled(
            sdir / "supplemental_masks" / f"{prefix}_cerebellum_mask.nii.gz",
            out_dir / f"tpl-NMT31Asym_res-{res_id}_desc-cerebellum_mask.nii.gz",
            np.uint8,
        )
        write_nifti_unscaled(
            sdir / "supplemental_masks" / f"{prefix}_ventricles.nii.gz",
            out_dir / f"tpl-NMT31Asym_res-{res_id}_desc-ventricles_mask.nii.gz",
            np.uint8,
        )
        write_nifti_unscaled(
            sdir / "supplemental_masks" / f"{prefix}_LR_brainmask.nii.gz",
            out_dir / f"tpl-NMT31Asym_res-{res_id}_desc-hemi_mask.nii.gz",
            np.uint8,
        )
        # Convert uint8 tissue segmentation to unscaled int16 (TF715)
        write_nifti_unscaled(
            sdir / f"{prefix}_segmentation.nii.gz",
            out_dir / f"tpl-NMT31Asym_res-{res_id}_desc-tissues_dseg.nii.gz",
            np.int16,
        )

    # Tissue segmentation lookup table (exact match to NMT v2.0 5-class tissue labels)
    write_tsv_raw(
        out_dir / "tpl-NMT31Asym_desc-tissues_dseg.tsv",
        ["index", "name", "abbreviation", "mapping"],
        [
            ["0", "Background", "BG", "0"],
            ["1", "Cerebrospinal Fluid", "CSF", "3"],
            ["2", "Cortical Gray Matter", "CGM", "8"],
            ["3", "Subcortical Gray Matter", "SGM", "9"],
            ["4", "White Matter", "WM", "2"],
            ["5", "Arterial Blood Vasculature", "BV", "n/a"],
        ],
    )

    # 2. Hierarchical atlases: CHARM and SARM (scales 1..6)
    hierarchy_sidecar = {
        "first_level": {
            "Description": "The broadest level of the atlas hierarchy (1, broadest, to 6, finest) at which the region is a label."
        },
        "last_level": {
            "Description": "The finest level of the atlas hierarchy (1, broadest, to 6, finest) at which the region is a label; at finer levels it is divided."
        },
    }

    for atlas in ("CHARM", "SARM"):
        for scale in range(1, 7):
            full_df = parse_hierarchy_key(src_dir / f"tables_{atlas}" / f"{atlas}_key_{scale}.txt")
            present_by_res: dict[str, set[int]] = {}
            for res_id, subdir, prefix in res_map:
                src_nii = (
                    src_dir / subdir / f"supplemental_{atlas}" / f"{atlas}_{scale}_in_{prefix}.nii.gz"
                )
                dst_nii = out_dir / f"tpl-NMT31Asym_atlas-{atlas}_scale-{scale}_res-{res_id}_dseg.nii.gz"
                _, data = write_nifti_unscaled(src_nii, dst_nii, np.int16)
                present_by_res[res_id] = set(int(v) for v in np.unique(data)) - {0}

            # Base table covers exact res-1 labels (removes the 12 unreferenced hippocampal rows in CHARM 3-6)
            df_res1 = full_df[full_df["index"].isin(present_by_res["1"])].reset_index(drop=True)
            missing_from_table = present_by_res["1"] - set(df_res1["index"])
            if missing_from_table:
                raise ValueError(f"{atlas} scale-{scale} res-1 has unlabeled voxels: {missing_from_table}")
            write_df_tsv(out_dir / f"tpl-NMT31Asym_atlas-{atlas}_scale-{scale}_dseg.tsv", df_res1)
            write_json(out_dir / f"tpl-NMT31Asym_atlas-{atlas}_scale-{scale}_dseg.json", hierarchy_sidecar)

            # If res-2 has a strict subset of labels (SARM scales 3-6), emit res-2 lookup table
            if present_by_res["2"] != present_by_res["1"]:
                df_res2 = full_df[full_df["index"].isin(present_by_res["2"])].reset_index(drop=True)
                missing_r2 = present_by_res["2"] - set(df_res2["index"])
                if missing_r2:
                    raise ValueError(f"{atlas} scale-{scale} res-2 has unlabeled voxels: {missing_r2}")
                write_df_tsv(
                    out_dir / f"tpl-NMT31Asym_atlas-{atlas}_scale-{scale}_res-2_dseg.tsv",
                    df_res2,
                )

    # 3. D99 atlas
    d99_df = parse_d99_table(src_dir / "tables_D99" / "D99_labeltable.txt")
    d99_present: dict[str, set[int]] = {}
    for res_id, subdir, prefix in res_map:
        src_nii = src_dir / subdir / f"D99_atlas_in_{prefix}.nii.gz"
        dst_nii = out_dir / f"tpl-NMT31Asym_atlas-D99_res-{res_id}_dseg.nii.gz"
        _, data = write_nifti_unscaled(src_nii, dst_nii, np.int16)
        d99_present[res_id] = set(int(v) for v in np.unique(data)) - {0}

    df_d99_r1 = d99_df[d99_df["index"].isin(d99_present["1"])].reset_index(drop=True)
    write_df_tsv(out_dir / "tpl-NMT31Asym_atlas-D99_dseg.tsv", df_d99_r1)
    if d99_present["2"] != d99_present["1"]:
        df_d99_r2 = d99_df[d99_df["index"].isin(d99_present["2"])].reset_index(drop=True)
        write_df_tsv(out_dir / "tpl-NMT31Asym_atlas-D99_res-2_dseg.tsv", df_d99_r2)

    # 4. Cortical surfaces (12 whole-hemisphere CIVET surfaces)
    surf_src = src_dir / "NMT_v2.0_asym_surfaces"
    surf_map = [
        ("lh.white_surface.rsl.gii", "tpl-NMT31Asym_hemi-L_white.surf.gii"),
        ("lh.gray_surface.rsl.gii", "tpl-NMT31Asym_hemi-L_pial.surf.gii"),
        ("lh.mid_surface.rsl.gii", "tpl-NMT31Asym_hemi-L_midthickness.surf.gii"),
        ("lh.white_surface.inf_300.rsl.gii", "tpl-NMT31Asym_hemi-L_desc-inf300_white.surf.gii"),
        ("lh.gray_surface.inf_300.rsl.gii", "tpl-NMT31Asym_hemi-L_desc-inf300_pial.surf.gii"),
        ("lh.mid_surface.inf_300.rsl.gii", "tpl-NMT31Asym_hemi-L_desc-inf300_midthickness.surf.gii"),
        ("rh.white_surface.rsl.gii", "tpl-NMT31Asym_hemi-R_white.surf.gii"),
        ("rh.gray_surface.rsl.gii", "tpl-NMT31Asym_hemi-R_pial.surf.gii"),
        ("rh.mid_surface.rsl.gii", "tpl-NMT31Asym_hemi-R_midthickness.surf.gii"),
        ("rh.white_surface.inf_300.rsl.gii", "tpl-NMT31Asym_hemi-R_desc-inf300_white.surf.gii"),
        ("rh.gray_surface.inf_300.rsl.gii", "tpl-NMT31Asym_hemi-R_desc-inf300_pial.surf.gii"),
        ("rh.mid_surface.inf_300.rsl.gii", "tpl-NMT31Asym_hemi-R_desc-inf300_midthickness.surf.gii"),
    ]
    for src_name, dst_name in surf_map:
        shutil.copy2(surf_src / src_name, out_dir / dst_name)

    # 5. template_description.json
    template_desc = {
        "Authors": [
            "Jung B",
            "Taylor PA",
            "Seidlitz J",
            "Sponheim C",
            "Perkins P",
            "Ungerleider LG",
            "Glen D",
            "Messinger A",
        ],
        "BIDSVersion": "1.11.0",
        "Curators": ["Devenyi GA"],
        "Funding": [
            "NIMH ZICMH002899",
            "NIMH ZICMH002888",
        ],
        "Identifier": "NMT31Asym",
        "License": "CC0-1.0",
        "Name": "The NIMH Macaque Template v2 (NMT v2), asymmetric",
        "ReferencesAndLinks": [
            "https://doi.org/10.1016/j.neuroimage.2021.117997",
            "https://doi.org/10.1016/j.neuroimage.2021.117996",
            "https://doi.org/10.1093/cercor/bhw248",
            "https://doi.org/10.1016/j.neuroimage.2017.04.063",
            "https://doi.org/10.1016/j.neuroimage.2020.117622",
            "https://afni.nimh.nih.gov/pub/dist/doc/htmldoc/nonhuman/macaque_tempatl/template_nmtv2.html",
        ],
        "Species": "Macaca mulatta",
        "TemplateFlowVersion": "2.0.0",
        "res": res_meta,
    }
    write_json(out_dir / "template_description.json", template_desc)

    # 6. Atlas description JSONs
    atlas_descs = {
        "CHARM": {
            "Name": "Cortical Hierarchy Atlas of the Rhesus Macaque (CHARM)",
            "License": "CC0-1.0",
            "Description": (
                "Six-level anatomical parcellation of the macaque cerebral cortex, each level "
                "finer than the one before: the broadest has the four cortical lobes, and the "
                "finest is based on the D99 atlas."
            ),
            "Authors": [
                "Jung B",
                "Taylor PA",
                "Seidlitz J",
                "Sponheim C",
                "Perkins P",
                "Ungerleider LG",
                "Glen D",
                "Messinger A",
            ],
            "Curators": ["Devenyi GA"],
            "ReferencesAndLinks": [
                "https://doi.org/10.1016/j.neuroimage.2021.117997",
                "https://afni.nimh.nih.gov/pub/dist/doc/htmldoc/nonhuman/macaque_tempatl/atlas_charm.html",
            ],
        },
        "D99": {
            "Name": "D99 digital atlas of the macaque brain",
            "License": "LicenseRef-D99",
            "Description": (
                "The D99 atlas (Reveley et al., 2017), version 1.2a, warped to the asymmetric "
                "NMT v2.0, with its cortical regions masked by the template's cortical gray "
                "matter and dilated within it (Jung et al., 2021)."
            ),
            "Authors": [
                "Reveley C",
                "Gruslys A",
                "Ye FQ",
                "Glen D",
                "Samaha J",
                "Russ BE",
                "Saad Z",
                "Seth AK",
                "Leopold DA",
                "Saleem KS",
            ],
            "Curators": ["Devenyi GA"],
            "ReferencesAndLinks": [
                "https://doi.org/10.1093/cercor/bhw248",
                "https://afni.nimh.nih.gov/pub/dist/doc/htmldoc/nonhuman/macaque_tempatl/template_nmtv2.html",
            ],
        },
        "SARM": {
            "Name": "Subcortical Atlas of the Rhesus Macaque (SARM)",
            "License": "CC0-1.0",
            "Description": (
                "Six-level hierarchy of the subcortical regions of the rhesus macaque, based on "
                "regions defined by Paxinos et al., drawn on an ex vivo MRI template, warped to "
                "NMT v2 and refined by hand."
            ),
            "Authors": [
                "Hartig R",
                "Glen D",
                "Jung B",
                "Logothetis NK",
                "Paxinos G",
                "Garza-Villarreal EA",
                "Messinger A",
                "Evrard HC",
            ],
            "Curators": ["Devenyi GA"],
            "ReferencesAndLinks": [
                "https://doi.org/10.1016/j.neuroimage.2021.117996",
                "https://afni.nimh.nih.gov/pub/dist/doc/htmldoc/nonhuman/macaque_tempatl/atlas_sarm.html",
            ],
        },
    }
    for aid, desc in atlas_descs.items():
        write_json(out_dir / f"atlas-{aid}_description.json", desc)

    # 7. tpl-NMT31Asym_atlases.tsv (raw tab-delimited, no CSV quoting of JSON arrays)
    atlas_rows = []
    for aid in ("CHARM", "D99", "SARM"):
        d = atlas_descs[aid]
        atlas_rows.append(
            [
                f"atlas-{aid}",
                d["Name"],
                d["License"],
                d["Description"],
                json.dumps(d["Authors"], ensure_ascii=False),
                json.dumps(d["Curators"], ensure_ascii=False),
                json.dumps(d["ReferencesAndLinks"], ensure_ascii=False),
                f"docs/atlases/{aid}.md",
            ]
        )
    write_tsv_raw(
        out_dir / "tpl-NMT31Asym_atlases.tsv",
        [
            "atlas_id",
            "name",
            "license",
            "description",
            "authors",
            "curators",
            "references_and_links",
            "readme",
        ],
        atlas_rows,
    )

    # 8. Documentation & licenses
    build_docs(out_dir, src_dir, args.cc0_text)
    print(f"Curated tpl-NMT31Asym cleanly in {out_dir}")


if __name__ == "__main__":
    main()
