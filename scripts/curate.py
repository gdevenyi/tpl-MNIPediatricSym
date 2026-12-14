#!/usr/bin/env python3
"""Curate tpl-MNIPediatricSym from the official MNI NIHPD Objective 1 symmetric NIfTI archive.

Downloads or reads the official MNI distribution (`nihpd_sym_all_nifti.zip`) from
https://www.bic.mni.mcgill.ca/~vfonov/nihpd/obj1/nihpd_sym_all_nifti.zip and generates
all 6 age cohorts at 1 mm (`res-1`) and 2 mm (`res-2`) following TemplateFlow 2.0.0
(BIDS 1.11.0) and `tpl-MNIPediatricAsym` conventions:

- `res-1` anatomical averages (`T1w`, `T2w`, `PD`): stored as `int16` with
  `scl_slope = max(x[x > 0]) / 32767` and `scl_inter = 0`, preserving full floating-point
  precision within half a quantization step (~0.0016 on MNI's 0..100 scale).
- `res-2` anatomical averages: cubic B-spline interpolation (order 3, mirror boundary)
  at 2 mm voxel centers shifted by -0.5 mm (`HALF` affine, identical to
  `tpl-MNIPediatricAsym/scripts/resample_res2.py`), clipped at >= 0, stored as scaled `int16`.
- `desc-brain_mask`: binary unscaled `uint8` (`res-1` thresholded at > 0.5; `res-2`
  nearest-neighbor order 0 resampling).
- `label-{CSF,GM,WM}_probseg`: `float32` clamped strictly to `[0.0, 1.0]` (`res-1` removes
  tiny upstream negative values such as `-5.96e-08`; `res-2` linear order 1 resampling,
  clamped to `[0.0, 1.0]`).
- All outputs are RAS+, non-oblique, millimeter units, with both sform and qform codes 4
  (MNI152 stereotaxic space).

Usage:
    python scripts/curate.py --source-dir /path/to/unpacked/nihpd_sym
    python scripts/curate.py --zip-path /path/to/nihpd_sym_all_nifti.zip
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
from nibabel.processing import resample_from_to

UPSTREAM_URL = (
    "https://www.bic.mni.mcgill.ca/~vfonov/nihpd/obj1/nihpd_sym_all_nifti.zip"
)

COHORTS: list[tuple[int, str]] = [
    (1, "04.5-18.5"),
    (2, "04.5-08.5"),
    (3, "07.0-11.0"),
    (4, "07.5-13.5"),
    (5, "10.0-14.0"),
    (6, "13.0-18.5"),
]

# res-2 voxel (i, j, k) sits at res-1 voxel (2i - 0.5, 2j - 0.5, 2k - 0.5)
HALF = np.array(
    [
        [2.0, 0.0, 0.0, -0.5],
        [0.0, 2.0, 0.0, -0.5],
        [0.0, 0.0, 2.0, -0.5],
        [0.0, 0.0, 0.0, 1.0],
    ],
    dtype=np.float64,
)


def _save_scaled_int16(
    data: np.ndarray, affine: np.ndarray, out_path: Path, descrip: str
) -> None:
    """Save floating-point anatomical data as scaled int16 with scl_inter = 0."""
    slope = float(data[data > 0].max()) / np.iinfo(np.int16).max
    qdata = np.round(data / slope)
    if qdata.min() < np.iinfo(np.int16).min:
        raise ValueError(
            f"{out_path.name}: minimum {data.min():g} overflows int16 with slope {slope:g}"
        )
    hdr = nb.Nifti1Header()
    hdr.set_data_dtype(np.int16)
    nii = nb.Nifti1Image(qdata.astype(np.int16), affine, hdr)
    nii.header.set_slope_inter(slope, 0.0)
    nii.header.set_sform(affine, 4)
    nii.header.set_qform(affine, 4)
    nii.header.set_xyzt_units(xyz="mm")
    nii.header["descrip"] = descrip.encode("ascii", "ignore")[:80]
    nii.to_filename(out_path)


def _save_mask_uint8(
    data: np.ndarray, affine: np.ndarray, out_path: Path, descrip: str
) -> None:
    """Save a binary brain mask as unscaled uint8."""
    hdr = nb.Nifti1Header()
    hdr.set_data_dtype(np.uint8)
    nii = nb.Nifti1Image((data > 0.5).astype(np.uint8), affine, hdr)
    nii.header.set_slope_inter(np.nan, np.nan)
    nii.header.set_sform(affine, 4)
    nii.header.set_qform(affine, 4)
    nii.header.set_xyzt_units(xyz="mm")
    nii.header["descrip"] = descrip.encode("ascii", "ignore")[:80]
    nii.to_filename(out_path)


def _save_probseg_float32(
    data: np.ndarray, affine: np.ndarray, out_path: Path, descrip: str
) -> None:
    """Save a probability map as float32 clamped strictly to [0.0, 1.0]."""
    clipped = np.clip(data, 0.0, 1.0).astype(np.float32)
    hdr = nb.Nifti1Header()
    hdr.set_data_dtype(np.float32)
    nii = nb.Nifti1Image(clipped, affine, hdr)
    nii.header.set_slope_inter(np.nan, np.nan)
    nii.header["cal_min"] = 0.0
    nii.header["cal_max"] = 1.0
    nii.header.set_sform(affine, 4)
    nii.header.set_qform(affine, 4)
    nii.header.set_xyzt_units(xyz="mm")
    nii.header["descrip"] = descrip.encode("ascii", "ignore")[:80]
    nii.to_filename(out_path)


def curate(source_dir: Path, output_dir: Path) -> None:
    """Convert all 6 NIHPD Objective 1 symmetric cohorts into TemplateFlow 2.0 layout."""
    for cohort_idx, age_tag in COHORTS:
        cohort_dir = output_dir / f"cohort-{cohort_idx}"
        cohort_dir.mkdir(parents=True, exist_ok=True)
        prefix = f"tpl-MNIPediatricSym_cohort-{cohort_idx}"

        # 1. Anatomical averages (T1w, T2w, PD)
        for src_mod, dst_suffix in (("t1w", "T1w"), ("t2w", "T2w"), ("pdw", "PD")):
            src_path = source_dir / f"nihpd_sym_{age_tag}_{src_mod}.nii"
            im = nb.as_closest_canonical(nb.load(src_path))
            x = im.get_fdata(dtype=np.float64)
            aff1 = im.affine.copy()

            _save_scaled_int16(
                x,
                aff1,
                cohort_dir / f"{prefix}_res-1_{dst_suffix}.nii.gz",
                f"MNI NIHPD sym {age_tag} {dst_suffix} (1 mm)",
            )

            shape2 = tuple((n + 1) // 2 for n in x.shape)
            aff2 = aff1 @ HALF
            y = resample_from_to(
                nb.Nifti1Image(x, aff1), (shape2, aff2), order=3, mode="mirror"
            ).get_fdata(dtype=np.float64)
            y = np.clip(y, 0.0, None)
            _save_scaled_int16(
                y,
                aff2,
                cohort_dir / f"{prefix}_res-2_{dst_suffix}.nii.gz",
                f"cubic B-spline of {src_path.name} at 2 mm",
            )

        # 2. Brain mask
        mask_src = source_dir / f"nihpd_sym_{age_tag}_mask.nii"
        im = nb.as_closest_canonical(nb.load(mask_src))
        x = im.get_fdata(dtype=np.float64)
        aff1 = im.affine.copy()
        _save_mask_uint8(
            x,
            aff1,
            cohort_dir / f"{prefix}_res-1_desc-brain_mask.nii.gz",
            f"MNI NIHPD sym {age_tag} brain mask (1 mm)",
        )
        shape2 = tuple((n + 1) // 2 for n in x.shape)
        aff2 = aff1 @ HALF
        y = resample_from_to(
            nb.Nifti1Image((x > 0.5).astype(np.uint8), aff1),
            (shape2, aff2),
            order=0,
            mode="nearest",
        ).get_fdata(dtype=np.float64)
        _save_mask_uint8(
            y,
            aff2,
            cohort_dir / f"{prefix}_res-2_desc-brain_mask.nii.gz",
            f"nearest-neighbor of {mask_src.name} at 2 mm",
        )

        # 3. Tissue probability maps (CSF, GM, WM)
        for src_cls, dst_label in (("csf", "CSF"), ("gm", "GM"), ("wm", "WM")):
            prob_src = source_dir / f"nihpd_sym_{age_tag}_{src_cls}.nii"
            im = nb.as_closest_canonical(nb.load(prob_src))
            x = np.clip(im.get_fdata(dtype=np.float64), 0.0, 1.0)
            aff1 = im.affine.copy()
            _save_probseg_float32(
                x,
                aff1,
                cohort_dir / f"{prefix}_res-1_label-{dst_label}_probseg.nii.gz",
                f"MNI NIHPD sym {age_tag} {dst_label} probseg (1 mm)",
            )
            shape2 = tuple((n + 1) // 2 for n in x.shape)
            aff2 = aff1 @ HALF
            y = resample_from_to(
                nb.Nifti1Image(x.astype(np.float32), aff1),
                (shape2, aff2),
                order=1,
                mode="nearest",
            ).get_fdata(dtype=np.float64)
            _save_probseg_float32(
                y,
                aff2,
                cohort_dir / f"{prefix}_res-2_label-{dst_label}_probseg.nii.gz",
                f"linear resampling of {prob_src.name} at 2 mm",
            )

        print(f"Curated cohort-{cohort_idx} ({age_tag})")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    src_group = parser.add_mutually_exclusive_group(required=True)
    src_group.add_argument(
        "--source-dir", type=Path, help="Directory with unpacked nihpd_sym_*.nii files"
    )
    src_group.add_argument(
        "--zip-path", type=Path, help="Path to local nihpd_sym_all_nifti.zip"
    )
    src_group.add_argument(
        "--download",
        action="store_true",
        help="Download nihpd_sym_all_nifti.zip from MNI NIST",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path(__file__).resolve().parent.parent,
        help="Target tpl-MNIPediatricSym directory",
    )
    args = parser.parse_args()

    if args.source_dir is not None:
        curate(args.source_dir, args.output_dir)
        return

    with tempfile.TemporaryDirectory(dir="/var/tmp") as tmpdir:
        tmp = Path(tmpdir)
        zip_path = args.zip_path
        if args.download:
            zip_path = tmp / "nihpd_sym_all_nifti.zip"
            print(f"Downloading {UPSTREAM_URL} ...")
            urllib.request.urlretrieve(UPSTREAM_URL, zip_path)
        unpack_dir = tmp / "unpacked"
        with zipfile.ZipFile(zip_path) as zf:
            zf.extractall(unpack_dir)
        curate(unpack_dir, args.output_dir)


if __name__ == "__main__":
    main()
