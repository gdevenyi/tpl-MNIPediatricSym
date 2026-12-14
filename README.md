# MNI unbiased pediatric atlases, 4.5 to 18.5 years (symmetric)

This template contains left-right symmetric unbiased averages of T1-weighted, T2-weighted, and
proton-density-weighted (PD) MRI scans from children and adolescents across six overlapping age
ranges from 4.5 to 18.5 years, together with brain masks and tissue probability maps (CSF, GM, WM).
Fonov et al. (2011) built these templates at the Montreal Neurological Institute (MNI) from the
Objective 1 dataset of the NIH MRI Study of Normal Brain Development (Evans et al., 2006).

The MNI distributes both asymmetric and left-right symmetric versions at
https://nist.mni.mcgill.ca/pediatric-atlases-4-5-18-5y/ (`RRID:SCR_008794`).
This repository (`tpl-MNIPediatricSym`) holds the **symmetric** templates, which remove average
hemispheric differences and are recommended for studies that measure left-right brain asymmetry.
The asymmetric counterpart is `tpl-MNIPediatricAsym`; sister templates in TemplateFlow include
`tpl-MNIInfant` (birth to 4.5 years) and the adult `tpl-MNI152NLin2009*` family. Each age range
is stored as a separate cohort folder (`cohort-1/` through `cohort-6/`).

## Participants and Acquisition

The NIH MRI Study of Normal Brain Development recruited a representative U.S. sample screened for
medical and psychiatric exclusion criteria across six sites (Evans et al., 2006). From 433 scanned
children aged 4.5 to 18.5 years, Fonov et al. (2011) selected 324 subjects after protocol and
motion quality control. Scans were acquired at 1.5 T on Siemens and General Electric scanners:

- **T1w:** 3D RF-spoiled gradient echo, sagittal, TR 22–25 ms, TE 10–11 ms, flip angle 30°,
  1.0 mm slices (Siemens) or 1.1–1.5 mm slices (GE).
- **PD and T2w:** 2D dual-contrast fast spin echo, axial, TR 3500 ms, TE 15–17 ms and
  115–119 ms, 2 mm slices.

| Cohort | Age range (years) | Name | Subjects (Fonov et al., 2011) | Upstream MNI prefix |
|---|---|---|---|---|
| `cohort-1` | 4.5 to 18.5 | whole age range | 324 | `nihpd_sym_04.5-18.5_*` |
| `cohort-2` | 4.5 to 8.5 | prepuberty | 82 | `nihpd_sym_04.5-08.5_*` |
| `cohort-3` | 7.0 to 11.0 | pre- to early puberty | 112 | `nihpd_sym_07.0-11.0_*` |
| `cohort-4` | 7.5 to 13.5 | pre- to mid-puberty | 162 | `nihpd_sym_07.5-13.5_*` |
| `cohort-5` | 10.0 to 14.0 | early to advanced puberty | 105 | `nihpd_sym_10.0-14.0_*` |
| `cohort-6` | 13.0 to 18.5 | postpuberty | 108 | `nihpd_sym_13.0-18.5_*` |

Cohort ranges overlap because `cohort-1` includes all participants, while each participant enters
one to three narrower ranges. Embedded MINC histories in the MNI distribution list 323, 81, 113,
162, 104, and 106 scans for cohorts 1 to 6, compared with 324, 82, 112, 162, 105, and 108 reported
in Fonov et al. (2011).

## Methods

Each scan underwent N3 intensity non-uniformity correction (Sled et al., 1998), linear intensity
normalization to the ICBM152 range, nine-parameter linear registration to ICBM152 stereotaxic space
with `mritotal` (Collins et al., 1994), and brain masking with BET (Smith, 2002).

To build each left-right symmetric template, each T1w scan and its left-right flipped copy were
iteratively registered with ANIMAL (Collins et al., 1995) over 20 hierarchical nonlinear iterations
until convergence. The whole-range template (`cohort-1`) initialized from linear ICBM152, and the
five narrower cohorts initialized from the whole-range template (Fonov et al., 2011). T2w, PD, and
tissue probability maps (derived from genetic tissue classification and multimodal partial-volume
estimation; Tohka et al., 2004, 2007) were warped and averaged with the T1w nonlinear deformations.

## Files and Curation

All `res-1` volumes come from the official MNI NIfTI distribution (`nihpd_sym_all_nifti.zip`) and
are curated with `scripts/curate.py` to match `tpl-MNIPediatricAsym` conventions:

- **`res-1` anatomical averages (`T1w`, `T2w`, `PD`):** Stored as `int16` with
  `scl_slope = max / 32767` and `scl_inter = 0` so MNI's 0–100 intensity scale is preserved within
  ~0.0016 without integer truncation.
- **`res-1` masks and probability maps:** Brain masks are stored as unscaled `uint8` (`x > 0.5`).
  Tissue probability maps (`CSF`, `GM`, `WM`) are stored as `float32` and clamped strictly to
  `[0.0, 1.0]` to remove tiny negative background values (`-5.96e-08` to `-2.98e-08`) present in
  the upstream MNI NIfTI files for cohorts 3 and 4.
- **`res-2` volumes (2 mm, `99 × 117 × 95`, origin `-98.5, -134.5, -72.5` mm):** Generated from
  the `res-1` files at half-voxel-shifted 2 mm centers using cubic B-spline interpolation for
  `T1w`/`T2w`/`PD` (clipped `>= 0`), nearest-neighbor interpolation for `desc-brain_mask`, and
  linear interpolation (clamped `[0.0, 1.0]`) for `probseg`.
- All images are RAS+, non-oblique, millimeter units, with NIfTI `sform_code = qform_code = 4`
  (MNI152 stereotaxic space).

| Files (in `cohort-<N>/`) | Content |
|---|---|
| `res-1` `T1w`, `T2w`, `PD` | 1 mm symmetric averages (`197 × 233 × 189`) |
| `res-1` `desc-brain_mask` | 1 mm binary brain mask (`uint8`) |
| `res-1` `label-{CSF,GM,WM}_probseg` | 1 mm tissue probability maps (`float32`, `[0, 1]`) |
| `res-2` `T1w`, `T2w`, `PD`, `desc-brain_mask`, `label-{CSF,GM,WM}_probseg` | 2 mm resampled volumes (`99 × 117 × 95`) |

## License

This template is distributed under the MNI copyright notice (`LicenseRef-HPND-MNI`; see `LICENSE`).

## References

- Collins DL, Neelin P, Peters TM, Evans AC (1994). Automatic 3D intersubject registration of MR
  volumetric data in standardized Talairach space. J Comput Assist Tomogr 18(2):192–205.
  https://doi.org/10.1097/00004728-199403000-00005
- Collins DL, Holmes CJ, Peters TM, Evans AC (1995). Automatic 3-D model-based neuroanatomical
  segmentation. Hum Brain Mapp 3(3):190–208. https://doi.org/10.1002/hbm.460030304
- Evans AC, Brain Development Cooperative Group (2006). The NIH MRI study of normal brain
  development. NeuroImage 30(1):184–202. https://doi.org/10.1016/j.neuroimage.2005.09.068
- Fonov VS, Evans AC, McKinstry RC, Almli CR, Collins DL (2009). Unbiased nonlinear average
  age-appropriate brain templates from birth to adulthood. NeuroImage 47(S1):S102.
  https://doi.org/10.1016/S1053-8119(09)70884-5
- Fonov V, Evans AC, Botteron K, Almli CR, McKinstry RC, Collins DL (2011). Unbiased average
  age-appropriate atlases for pediatric studies. NeuroImage 54(1):313–327.
  https://doi.org/10.1016/j.neuroimage.2010.07.033
- Sled JG, Zijdenbos AP, Evans AC (1998). A nonparametric method for automatic correction of
  intensity nonuniformity in MRI data. IEEE Trans Med Imaging 17(1):87–97.
  https://doi.org/10.1109/42.668698
- Smith SM (2002). Fast robust automated brain extraction. Hum Brain Mapp 17(3):143–155.
  https://doi.org/10.1002/hbm.10062
- Tohka J, Zijdenbos A, Evans A (2004). Fast and robust parameter estimation for statistical
  partial volume models in brain MRI. NeuroImage 23(1):84–97.
  https://doi.org/10.1016/j.neuroimage.2004.05.007
- Tohka J, Krestyannikov E, Dinov ID, MacKenzie-Graham A, Shattuck DW, Ruotsalainen U, Toga AW
  (2007). Genetic algorithms for finite mixture model based voxel classification in neuroimaging.
  IEEE Trans Med Imaging 26(5):696–711. https://doi.org/10.1109/TMI.2007.895453
