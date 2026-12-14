#!/usr/bin/env python3
"""Curate the 2008 0.5 mm Colin 27 release (`res-2`) inside tpl-MNIColin27.

Reads the official MNI NIfTI archives (`mni_colin27_2008_nifti.zip` and
`mni_colin27_2008_fuzzy_nifti.zip`) from
https://nist.mni.mcgill.ca/colin-27-average-brain-2008/ and produces:

1. `res-2` anatomical averages (`T1w`, `T2w`, `PDw`), stored as `int16` with
   `scl_slope = max(x[x > 0]) / 32767` and `scl_inter = 0` (matching the existing
   `scripts/rescale_t1w.py` convention for `res-1`), RAS+, millimeter units,
   `sform_code = qform_code = 4`.
2. `res-2` 12-class crisp whole-head tissue segmentation
   (`tpl-MNIColin27_res-2_desc-tissues_dseg.nii.gz`) plus lookup table
   (`tpl-MNIColin27_desc-tissues_dseg.tsv`). Fixes the upstream `mnc2nii` non-integer
   quantization (`0.9882, 2.0235, ...`) by rounding to exact unscaled `int16` integers
   `{0, 1, 2, 3, 4, 5, 6, 7, 9, 10, 11, 12}` (note: index `8` is unused upstream).
3. `res-2` 12-class fuzzy whole-head tissue probability maps
   (`tpl-MNIColin27_res-2_label-<class>_probseg.nii.gz`), stored as `float32` in `[0, 1]`.
   Fixes the upstream `mnc2nii` double-division bug in `mni_colin27_2008_fuzzy_nifti.zip`
   where every tissue probability map was stored in `[0, 1/255]` (`0.0039215689`) instead
   of `[0, 1]` (verified against the original MINC2 `mincstats` range `[0, 1]` and the
   12-class voxel sum `median = 1/255`), by multiplying by `255.0` and clipping to
   `[0.0, 1.0]`.

All `res-2` images share shape `(362, 434, 362)`, zooms `(0.5, 0.5, 0.5)` mm, and verified
affine origin `(-90.25, -126.25, -72.25)` mm (exact 2x sub-voxel subdivision of the 1998
`res-1` grid).

Usage:
    python scripts/curate.py --hires-dir /path/to/colin27_2008 --fuzzy-dir /path/to/colin27_2008_fuzzy
    python scripts/curate.py --download
"""

from __future__ import annotations

import argparse
import tempfile
import urllib.request
import zipfile
from pathlib import Path

import nibabel as nb
import numpy as np

HIRES_URL = (
    "https://packages.bic.mni.mcgill.ca/mni-models/colin27/mni_colin27_2008_nifti.zip"
)
FUZZY_URL = (
    "https://packages.bic.mni.mcgill.ca/mni-models/colin27/"
    "mni_colin27_2008_fuzzy_nifti.zip"
)

EXPECTED_SHAPE = (362, 434, 362)
EXPECTED_ORIGIN = np.array([-90.25, -126.25, -72.25], dtype=np.float64)
EXPECTED_CRISP_LABELS = [0, 1, 2, 3, 4, 5, 6, 7, 9, 10, 11, 12]

FUZZY_MAP: list[tuple[str, str]] = [
    ("BCK.nii", "BG"),
    ("CSF.nii", "CSF"),
    ("GM.nii", "GM"),
    ("WM.nii", "WM"),
    ("FAT.nii", "fat"),
    ("FAT2.nii", "fat2"),
    ("MUSCLES.nii", "muscles"),
    ("SKIN-MUSCLES.nii", "skin+muscles"),
    ("SKULL.nii", "skull"),
    ("MARROW.nii", "marrow"),
    ("DURA.nii", "dura"),
    ("VESSELS.nii", "vessels"),
]

# Crisp tissue lookup table (RGB colors from upstream label_definitions.itksnap; index 8 unused)
DSEG_ROWS: list[tuple[int, str, str, str]] = [
    (0, "Background", "BG", "#000000"),
    (1, "Cerebrospinal fluid", "CSF", "#911d7d"),
    (2, "Gray matter", "GM", "#00ff00"),
    (3, "White matter", "WM", "#0000ff"),
    (4, "Fat", "fat", "#ffff00"),
    (5, "Muscles", "muscles", "#00ffff"),
    (6, "Skin and muscles", "skin+muscles", "#ff00ff"),
    (7, "Skull", "skull", "#ffefd5"),
    (9, "Tissue around fat (Fat 2)", "fat2", "#cd853f"),
    (10, "Dura", "dura", "#00d226"),
    (11, "Bone marrow", "marrow", "#66cdaa"),
    (12, "Blood vessels", "vessels", "#ff1700"),
]


def _verify_grid(im: nb.Nifti1Image, label: str) -> None:
    """Ensure the image matches the canonical 2008 0.5 mm Colin27 grid."""
    if im.shape != EXPECTED_SHAPE:
        raise ValueError(f"{label}: expected shape {EXPECTED_SHAPE}, got {im.shape}")
    if not np.allclose(im.affine[:3, 3], EXPECTED_ORIGIN, atol=1e-4):
        raise ValueError(
            f"{label}: expected origin {EXPECTED_ORIGIN.tolist()}, "
            f"got {im.affine[:3, 3].tolist()}"
        )
    if nb.aff2axcodes(im.affine) != ("R", "A", "S"):
        raise ValueError(f"{label}: expected RAS orientation, got {nb.aff2axcodes(im.affine)}")


def _save_scaled_int16(
    data: np.ndarray, affine: np.ndarray, out_path: Path, descrip: str
) -> None:
    """Save floating-point anatomical data as scaled int16 with scl_inter = 0."""
    slope = float(data[data > 0].max()) / np.iinfo(np.int16).max
    qdata = np.round(data / slope)
    if qdata.min() < np.iinfo(np.int16).min:
        raise ValueError(f"{out_path.name}: minimum {data.min():g} overflows int16")
    hdr = nb.Nifti1Header()
    hdr.set_data_dtype(np.int16)
    nii = nb.Nifti1Image(qdata.astype(np.int16), affine, hdr)
    nii.header.set_slope_inter(slope, 0.0)
    nii.header.set_sform(affine, 4)
    nii.header.set_qform(affine, 4)
    nii.header.set_xyzt_units(xyz="mm")
    nii.header["descrip"] = descrip.encode("ascii", "ignore")[:80]
    nii.to_filename(out_path)


def curate(hires_dir: Path, fuzzy_dir: Path, output_dir: Path) -> None:
    """Curate all 2008 0.5 mm Colin27 files into `output_dir`."""
    # 1. Anatomical modalities (T1w, T2w, PDw)
    for src_name, dst_suffix in (
        ("colin27_t1_tal_hires.nii", "T1w"),
        ("colin27_t2_tal_hires.nii", "T2w"),
        ("colin27_pd_tal_hires.nii", "PDw"),
    ):
        im = nb.as_closest_canonical(nb.load(hires_dir / src_name))
        _verify_grid(im, src_name)
        x = im.get_fdata(dtype=np.float64)
        out = output_dir / f"tpl-MNIColin27_res-2_{dst_suffix}.nii.gz"
        _save_scaled_int16(
            x, im.affine.copy(), out, f"MNI Colin27 2008 {dst_suffix} (0.5 mm)"
        )
        print(f"Wrote {out.name}")

    # 2. Crisp 12-class discrete whole-head tissue segmentation (dseg)
    cls_im = nb.as_closest_canonical(nb.load(hires_dir / "colin27_cls_tal_hires.nii"))
    _verify_grid(cls_im, "colin27_cls_tal_hires.nii")
    cls_data = np.rint(cls_im.get_fdata(dtype=np.float64)).astype(np.int16)
    unique_labels = [int(v) for v in np.unique(cls_data)]
    if unique_labels != EXPECTED_CRISP_LABELS:
        raise ValueError(
            f"Unexpected crisp labels: {unique_labels} (expected {EXPECTED_CRISP_LABELS})"
        )
    hdr = nb.Nifti1Header()
    hdr.set_data_dtype(np.int16)
    dseg_nii = nb.Nifti1Image(cls_data, cls_im.affine.copy(), hdr)
    dseg_nii.header.set_slope_inter(np.nan, np.nan)
    dseg_nii.header.set_sform(cls_im.affine, 4)
    dseg_nii.header.set_qform(cls_im.affine, 4)
    dseg_nii.header.set_xyzt_units(xyz="mm")
    dseg_nii.header["descrip"] = b"MNI Colin27 2008 12-class tissue phantom (0.5 mm)"
    dseg_out = output_dir / "tpl-MNIColin27_res-2_desc-tissues_dseg.nii.gz"
    dseg_nii.to_filename(dseg_out)
    print(f"Wrote {dseg_out.name} (labels={unique_labels})")

    # Write matching TSV lookup table (UTF-8, LF)
    tsv_lines = ["index\tname\tabbreviation\tcolor"]
    for idx, name, abbr, color in DSEG_ROWS:
        tsv_lines.append(f"{idx}\t{name}\t{abbr}\t{color}")
    tsv_out = output_dir / "tpl-MNIColin27_desc-tissues_dseg.tsv"
    tsv_out.write_text("\n".join(tsv_lines) + "\n", encoding="utf-8", newline="\n")
    print(f"Wrote {tsv_out.name}")

    # 3. Fuzzy 12-class tissue probability maps (probseg)
    for src_name, label_val in FUZZY_MAP:
        im = nb.as_closest_canonical(nb.load(fuzzy_dir / src_name))
        _verify_grid(im, src_name)
        x = im.get_fdata(dtype=np.float64)
        vmax = float(x.max())
        if vmax <= 0.01:
            # Upstream mni_colin27_2008_fuzzy_nifti.zip divided uint8 [0..255] by 255 twice
            if abs(vmax * 255.0 - 1.0) > 1e-4:
                raise ValueError(
                    f"{src_name}: unexpected max {vmax:g} (expected ~1/255)"
                )
            x = x * 255.0
        clipped = np.clip(x, 0.0, 1.0).astype(np.float32)
        hdr = nb.Nifti1Header()
        hdr.set_data_dtype(np.float32)
        p_nii = nb.Nifti1Image(clipped, im.affine.copy(), hdr)
        p_nii.header.set_slope_inter(np.nan, np.nan)
        p_nii.header["cal_min"] = 0.0
        p_nii.header["cal_max"] = 1.0
        p_nii.header.set_sform(im.affine, 4)
        p_nii.header.set_qform(im.affine, 4)
        p_nii.header.set_xyzt_units(xyz="mm")
        p_nii.header["descrip"] = (
            f"MNI Colin27 2008 fuzzy {label_val} probseg (0.5 mm)".encode("ascii")[:80]
        )
        p_out = output_dir / f"tpl-MNIColin27_res-2_label-{label_val}_probseg.nii.gz"
        p_nii.to_filename(p_out)
        print(
            f"Wrote {p_out.name} (range=[{float(clipped.min()):.4f}, {float(clipped.max()):.4f}])"
        )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--hires-dir", type=Path, help="Unpacked mni_colin27_2008_nifti dir")
    parser.add_argument("--fuzzy-dir", type=Path, help="Unpacked mni_colin27_2008_fuzzy_nifti dir")
    parser.add_argument(
        "--download",
        action="store_true",
        help="Download both 2008 NIfTI archives from MNI NIST",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path(__file__).resolve().parent.parent,
        help="Target tpl-MNIColin27 directory",
    )
    args = parser.parse_args()

    if args.hires_dir and args.fuzzy_dir:
        curate(args.hires_dir, args.fuzzy_dir, args.output_dir)
        return
    if not args.download:
        parser.error("Provide --hires-dir and --fuzzy-dir, or --download.")

    with tempfile.TemporaryDirectory(dir="/var/tmp") as tmpdir:
        tmp = Path(tmpdir)
        for url, name in ((HIRES_URL, "hires"), (FUZZY_URL, "fuzzy")):
            zpath = tmp / f"{name}.zip"
            print(f"Downloading {url} ...")
            urllib.request.urlretrieve(url, zpath)
            with zipfile.ZipFile(zpath) as zf:
                zf.extractall(tmp / name)
        curate(tmp / "hires", tmp / "fuzzy", args.output_dir)


if __name__ == "__main__":
    main()
