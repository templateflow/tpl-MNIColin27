"""Write tpl-MNIColin27_T1w.nii.gz from the MNI's file.

The MNI's NIfTI distribution of the 1998 version (mni_colin27_1998_nifti.zip) stores the
average as float32 with scl_slope 12.13, so its values run from 0 to 9,646,290. The copy in
TemplateFlow since April 2022 held round(1e4 * x / P99.9(x)) as float32: 0 to 12,291, with
11,539 distinct values.

This script reads the MNI's values x and stores round(x / slope) as int16, with scl_slope =
max(x) / 32767 and scl_inter 0: the largest value sets the scale, never a negative outlier (an
interpolation artefact). The file reads as the MNI's values within half a step (about 147, or
1.5e-5 of the maximum). A value below -max(x) would not fit in int16 (casting would wrap it to
a bright value), so the script stops instead. Grid, affine and header follow the MNI's file,
with sform and qform codes 4 (MNI152) and millimetre units.

Usage: python rescale_t1w.py colin27_t1_tal_lin.nii tpl-MNIColin27_T1w.nii.gz
"""

import sys

import nibabel as nb
import numpy as np

src, out = sys.argv[1:3]
im = nb.as_closest_canonical(nb.load(src))
x = im.get_fdata(dtype=np.float64)
slope = x[x > 0].max() / np.iinfo(np.int16).max
data = np.round(x / slope)
if data.min() < np.iinfo(np.int16).min:
    raise SystemExit(
        f'{src}: its minimum, {x.min():g}, is below {np.iinfo(np.int16).min * slope:g}, '
        'the lowest value int16 holds with this slope'
    )
hdr = im.header.copy()
hdr.set_data_dtype(np.int16)
nii = nb.Nifti1Image(data.astype(np.int16), im.affine, hdr)
nii.header.set_slope_inter(slope, 0.0)
nii.header.set_sform(im.affine, 4)
nii.header.set_qform(im.affine, 4)
nii.header.set_xyzt_units(xyz='mm')
nii.to_filename(out)
