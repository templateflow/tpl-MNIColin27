# Colin 27 Average Brain, Stereotaxic Registration Model

An average of repeated MRI scans of one individual (CJH), linearly registered to the stereotaxic
space of the MNI305 average and averaged at the Montreal Neurological Institute (MNI) by
Holmes et al. (1998) and Aubert-Broche et al. (2006). This template holds both:

- **`res-1` (1 mm, 1998 release):** The original single-contrast T1w average and brain/head masks
  (`colin27_t1_tal_lin`, https://nist.mni.mcgill.ca/colin-27-average-brain/).
- **`res-2` (0.5 mm, 2008 release):** The high-resolution multi-contrast T1w, T2w, and PDw
  averages together with the 12-class discrete ("crisp") and 12-class fuzzy whole-head tissue
  phantoms (`colin27_*_tal_hires`, https://nist.mni.mcgill.ca/colin-27-average-brain-2008/).

According to the MNI, the average was designed as the anatomical substrate of a parcellation for
ANIMAL segmentation (Collins et al., 1995) and the BrainWeb digital brain phantom (Collins et al.,
1998; Aubert-Broche et al., 2006). Although a single brain does not capture population anatomical
variability, its high signal-to-noise ratio and fine detail made it a widely used stereotaxic
target.

## Participant and Acquisition

One healthy adult male individual (CJH) was scanned repeatedly on a 1.5 T scanner:

- **T1w (27 scans):** 3D gradient echo sequence (TR 18 ms, TE 10 ms, flip angle 30°; Collins et
  al., 1998): 7 scans at 0.78 mm and 20 scans at 1 mm (Holmes et al., 1998).
- **PDw and T2w (2008 release):** Dual-echo spin-echo scans (12 PDw echo-1 scans and 11 T2w
  echo-2 scans listed in the upstream MNI headers; the upstream README notes 12) averaged onto
  the 0.5 mm stereotaxic grid (Aubert-Broche et al., 2006).

## Methods

For the 1998 1 mm template, each T1w scan was linearly registered to MNI305 stereotaxic space with
`mritotal` (Collins et al., 1994), resampled on a 1 mm grid (`181 × 217 × 181`, origin
`[-90, -126, -72]` mm), averaged, and re-registered to that first average before a final average
was computed (Holmes et al., 1998).

For the 2008 0.5 mm release (Aubert-Broche et al., 2006), the T1w, T2w, and PDw scans were
reconstructed on a 0.5 mm isotropic grid (`362 × 434 × 362`, verified affine origin
`[-90.25, -126.25, -72.25]` mm — an exact 2× sub-voxel subdivision of the 1998 1 mm bounding box;
note that the upstream `README.txt` informally lists `-90, -126, -72`). Twelve whole-head tissue
classes were segmented into fuzzy partial-volume probability maps (summing to 1 per voxel) and a
discrete ("crisp") winner-take-all segmentation.

## Files and Curation

### `res-1` (1998 1 mm release)

The `res-1` files come from `mni_colin27_1998_nifti.zip`. Masks are stored as unscaled `uint8`.
`T1w` is stored as `int16` with `scl_slope = 294.39` and `scl_inter = 0` (`scripts/rescale_t1w.py`)
preserving the MNI range (0 to 9,646,290). All files use `sform_code = qform_code = 4`.

### `res-2` (2008 0.5 mm release)

The `res-2` files are curated from the official MNI NIfTI archives (`mni_colin27_2008_nifti.zip`
and `mni_colin27_2008_fuzzy_nifti.zip`) with `scripts/curate.py`:

- **`T1w`, `T2w`, `PDw`:** Stored as `int16` with `scl_slope = max / 32767` and `scl_inter = 0`,
  matching the `res-1` scaling convention without truncation loss.
- **`desc-tissues_dseg` + `tpl-MNIColin27_desc-tissues_dseg.tsv`:** Derived from
  `colin27_cls_tal_hires.nii`. The upstream NIfTI archive contained non-integer `mnc2nii` scaling
  artifacts (`0.9882, 2.0235, ...`); `scripts/curate.py` rounds them back to exact unscaled
  `int16` class labels `{0, 1, 2, 3, 4, 5, 6, 7, 9, 10, 11, 12}` matching the MINC2 original.
  **Integer index `8` is unused** in the upstream 2008 Colin 27 phantom. Lookup table hex colors
  come verbatim from upstream `label_definitions.itksnap`.
- **12 fuzzy tissue probability maps (`label-<class>_probseg`):** Derived from
  `mni_colin27_2008_fuzzy_nifti.zip`. Every `.nii` volume in the upstream NIfTI zip had a
  `mnc2nii` double-division bug that stored values in `[0, 1/255]` (`max = 0.0039215689`, 12-class
  voxel sum `median = 1/255`) instead of `[0, 1]` (verified against the original MINC2 archive).
  `scripts/curate.py` multiplies by `255.0`, clips strictly to `[0.0, 1.0]`, and writes `float32`
  volumes. Because BIDS `label` values disallow hyphens, `SKIN-MUSCLES` maps to
  `label-skin+muscles`.
- All `res-2` images are RAS+, non-oblique, millimeter units, with `sform_code = qform_code = 4`.

| Files | Content |
|---|---|
| `res-1` `T1w` | 1998 1 mm T1w average (`181 × 217 × 181`, origin `-90, -126, -72`) |
| `res-1` `desc-brain_mask`, `desc-head_mask` | 1998 1 mm brain and head masks (`uint8`) |
| `res-2` `T1w`, `T2w`, `PDw` | 2008 0.5 mm averages (`362 × 434 × 362`, origin `-90.25, -126.25, -72.25`) |
| `res-2` `desc-tissues_dseg` (+ `*_dseg.tsv`, `.json`) | 2008 0.5 mm 12-class crisp whole-head tissue phantom (`int16`; index `8` unused) |
| `res-2` `label-{BG,CSF,GM,WM,fat,fat2,muscles,skin+muscles,skull,marrow,dura,vessels}_probseg` | 2008 0.5 mm 12-class fuzzy whole-head tissue probability maps (`float32`, `[0, 1]`) |

## License

The template (both 1998 and 2008 releases) is distributed under the MNI copyright notice
(`LicenseRef-HPND-MNI`, in `LICENSE`).

## References

- Aubert-Broche B, Evans AC, Collins DL (2006). A new improved version of the realistic digital
  brain phantom. NeuroImage 32(1):138–145. https://doi.org/10.1016/j.neuroimage.2006.03.052
- Collins DL, Neelin P, Peters TM, Evans AC (1994). Automatic 3D intersubject registration of MR
  volumetric data in standardized Talairach space. J Comput Assist Tomogr 18(2):192–205.
  https://doi.org/10.1097/00004728-199403000-00005
- Collins DL, Holmes CJ, Peters TM, Evans AC (1995). Automatic 3-D model-based neuroanatomical
  segmentation. Hum Brain Mapp 3(3):190–208. https://doi.org/10.1002/hbm.460030304
- Collins DL, Zijdenbos AP, Kollokian V, Sled JG, Kabani NJ, Holmes CJ, Evans AC (1998). Design
  and construction of a realistic digital brain phantom. IEEE Trans Med Imaging 17(3):463–468.
  https://doi.org/10.1109/42.712135
- Holmes CJ, Hoge R, Collins DL, Woods R, Toga AW, Evans AC (1998). Enhancement of MR images
  using registration for signal averaging. J Comput Assist Tomogr 22(2):324–333.
  https://doi.org/10.1097/00004728-199803000-00032
