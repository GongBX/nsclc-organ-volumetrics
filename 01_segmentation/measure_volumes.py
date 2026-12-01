#!/usr/bin/env python3
"""Measure seven organ volumes from 3D NIfTI prediction masks."""
import argparse
import csv
import json
from pathlib import Path

import nibabel as nib
import numpy as np


ORGANS = ("SPV", "RKV", "LKV", "LVV", "PNV", "RAGV", "LAGV")


def voxel_volume_mm3(mask, path, images):
    units = mask.header.get_xyzt_units()[0]
    if images is not None:
        # Check the grid whenever the corresponding prepared CT is supplied.
        reference = nib.load(images / f"{path.name.removesuffix('.nii.gz')}_0000.nii.gz")
        if reference.shape != mask.shape or not np.allclose(reference.affine, mask.affine, atol=1e-4, rtol=0):
            raise ValueError(f"Prepared image and prediction geometry differ: {path.name}")
        if units == "unknown":
            units = reference.header.get_xyzt_units()[0]
    unit_scale = {"mm": 1, "micron": 0.001, "meter": 1000}
    if units not in unit_scale:
        raise ValueError(f"Missing verified spatial units for {path.name}.")
    volume = abs(np.linalg.det(mask.affine[:3, :3])) * unit_scale[units] ** 3
    if not np.isfinite(volume) or volume <= 0:
        raise ValueError(f"Invalid mask affine: {path.name}")
    return volume


def measure(path, labels, images=None):
    mask = nib.load(path)
    values = np.asarray(mask.dataobj)
    if values.ndim != 3 or not np.isfinite(values).all() or not np.equal(values, np.rint(values)).all():
        raise ValueError(f"Expected a finite 3D integer label image: {path.name}")
    voxel_mm3 = voxel_volume_mm3(mask, path, images)
    row = {"patient_id": path.name.removesuffix(".nii.gz")}
    # Multiply label counts by physical voxel volume, then convert mm3 to cm3.
    for organ in ORGANS:
        count = np.count_nonzero(values == labels[organ])
        row[organ] = count * voxel_mm3 / 1000 if count else "NA"
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--masks", required=True, type=Path)
    parser.add_argument("--labels", required=True, type=Path)
    parser.add_argument("--prepared-images", type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    labels = json.loads(args.labels.read_text(encoding="utf-8-sig"))
    if set(labels) != set(ORGANS) or any(type(v) is not int or v <= 0 for v in labels.values()) or len(set(labels.values())) != len(ORGANS):
        raise ValueError("Supply distinct positive integer labels for the seven organs.")
    paths = sorted(args.masks.glob("*.nii.gz"))
    if not paths:
        raise ValueError("No NIfTI masks found.")
    rows = [measure(path, labels, args.prepared_images) for path in paths]
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=("patient_id", *ORGANS))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
