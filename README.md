# Colin 27 Average Brain, Stereotaxic Registration Model

An average of 27 T1-weighted MRI scans of one individual, registered linearly to the stereotaxic
space of the MNI305 average and averaged at the Montreal Neurological Institute (MNI) by
Holmes et al. (1998). This is the original version of 1998 (`colin27_t1_tal_lin`,
https://nist.mni.mcgill.ca/colin-27-average-brain/), not the high-resolution version of 2008.
According to the MNI, the average was meant as the substrate of a parcellation for ANIMAL
segmentation (Collins et al., 1995), not as a stereotaxic template; its signal-to-noise ratio and
anatomical detail made it a widely used one, although a single brain does not capture the
anatomical variability of a population.

## Participant

One individual (CJH), scanned 27 times with a T1-weighted gradient echo sequence (TR 18 ms,
TE 10 ms, flip angle 30°; Collins et al., 1998): 7 at a resolution of 0.78 mm and 20 at 1 mm
(Holmes et al., 1998).

## Methods

Each scan was registered linearly to stereotaxic space with `mritotal` (Collins et al., 1994),
resampled on a 1 mm grid and averaged with the others. That first average was the target of a
second registration of each original scan, which removed the small variability of mapping one
individual to a multi-subject average, and the scans were averaged again
(https://nist.mni.mcgill.ca/colin-27-average-brain/). Averaging 27 scans was expected to raise the
signal-to-noise ratio about 5.2 times (Holmes et al., 1998). The average covers the head from the
top of the scalp to the foramen magnum, and it is the anatomical model of the MNI's digital brain
phantom (Collins et al., 1998).

## Files

The files come from the MNI's NIfTI distribution of the 1998 version
(`mni_colin27_1998_nifti.zip`). The masks are the MNI's, stored as uint8. The T1w is stored as
int16 with a scaling slope (`scl_slope` 294.39, `scl_inter` 0; `scripts/rescale_t1w.py`), so it
reads as the MNI's values, 0 to 9,646,290, within about 147 (1.5e-5 of the maximum). The NIfTI
sform and qform codes of all three files are 4. The T1w added to TemplateFlow in January 2022 had
int16 values that had overflowed; it was replaced in April 2022 by a copy rescaled so that its
99.9th percentile was 10000, and in December 2026 by this one.

| Files | Content |
|---|---|
| `res-1` `T1w` | The average, at 1 mm (181 × 217 × 181 voxels) |
| `res-1` `desc-brain_mask` | Brain mask |
| `res-1` `desc-head_mask` | Head mask |

## License

The template is distributed under the MNI's copyright notice (`LicenseRef-HPND-MNI`, in `LICENSE`).

## References

- Collins DL, Neelin P, Peters TM, Evans AC (1994). Automatic 3D intersubject registration of MR
  volumetric data in standardized Talairach space. J Comput Assist Tomogr 18(2):192-205.
  https://doi.org/10.1097/00004728-199403000-00005
- Collins DL, Holmes CJ, Peters TM, Evans AC (1995). Automatic 3-D model-based neuroanatomical
  segmentation. Hum Brain Mapp 3(3):190-208. https://doi.org/10.1002/hbm.460030304
- Collins DL, Zijdenbos AP, Kollokian V, Sled JG, Kabani NJ, Holmes CJ, Evans AC (1998). Design
  and construction of a realistic digital brain phantom. IEEE Trans Med Imaging 17(3):463-468.
  https://doi.org/10.1109/42.712135
- Holmes CJ, Hoge R, Collins DL, Woods R, Toga AW, Evans AC (1998). Enhancement of MR images
  using registration for signal averaging. J Comput Assist Tomogr 22(2):324-333.
  https://doi.org/10.1097/00004728-199803000-00032
