#!/usr/bin/env python3
"""Run nnU-Net inference on an externally prepared NIfTI input directory."""
import argparse
import json
import os
import re
import subprocess
from hashlib import file_digest
from importlib.metadata import version
from pathlib import Path

import nibabel as nib
import numpy as np
import yaml


def organ_labels(path):
    labels = json.loads(path.read_text(encoding="utf-8-sig"))["labels"]
    organ_names = {
        "SPV": ("spleen",),
        "RKV": ("kidney_right", "right_kidney"),
        "LKV": ("kidney_left", "left_kidney"),
        "LVV": ("liver",),
        "PNV": ("pancreas",),
        "RAGV": ("adrenal_gland_right", "right_adrenal_gland"),
        "LAGV": ("adrenal_gland_left", "left_adrenal_gland"),
    }
    result = {}
    # Read dataset-specific IDs from the model rather than assuming a global label map.
    for organ, aliases in organ_names.items():
        matched = [labels[name] for name in aliases if name in labels]
        if len(matched) != 1 or type(matched[0]) is not int or matched[0] <= 0:
            raise ValueError(f"Check the {organ} label in the model dataset.json.")
        result[organ] = matched[0]
    if len(set(result.values())) != len(result):
        raise ValueError("Organ label IDs must be distinct.")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", required=True, type=Path)
    args = parser.parse_args()
    cfg = yaml.safe_load(args.config.read_text(encoding="utf-8-sig"))
    images = Path(cfg["images"]).resolve()
    cases = sorted(images.glob("*_0000.nii.gz"))
    if not cases:
        raise ValueError("Expected externally prepared <case_id>_0000.nii.gz images.")
    if set(images.glob("*.nii*")) != set(cases):
        raise ValueError("The input directory must contain only the single-channel NIfTI scans.")

    model = Path(cfg["model_dir"]).resolve()
    checkpoint = model / f"fold_{cfg['fold']}" / cfg["checkpoint"]
    if version("nnunetv2") != cfg["nnunet_version"]:
        raise ValueError(f"Install nnunetv2=={cfg['nnunet_version']}.")
    if not (model / "plans.json").is_file():
        raise ValueError("Set model_dir to the configuration folder containing plans.json.")
    expected = cfg["checkpoint_sha256"]
    if not isinstance(expected, str) or not re.fullmatch(r"[0-9a-fA-F]{64}", expected):
        raise ValueError("Enter the SHA-256 of the verified model checkpoint.")
    with checkpoint.open("rb") as handle:
        if file_digest(handle, "sha256").hexdigest() != expected.lower():
            raise ValueError("Checkpoint SHA-256 mismatch.")
    labels = organ_labels(model / "dataset.json")
    for key in ("device", "step_size", "use_mirroring", "preprocessing_workers", "export_workers"):
        if cfg.get(key) is None:
            raise ValueError(f"Set {key} from the archived inference settings.")
    if not isinstance(cfg["use_mirroring"], bool):
        raise ValueError("Set use_mirroring to true or false.")

    out = Path(cfg["output"]).resolve()
    out.mkdir(parents=True, exist_ok=False)
    predictions = out / "predictions"
    # The upstream inference command applies the frozen model plans internally.
    command = [
        "nnUNetv2_predict_from_modelfolder", "-i", str(images), "-o", str(predictions),
        "-m", str(model), "-f", str(cfg["fold"]), "-chk", cfg["checkpoint"],
        "-device", cfg["device"], "-step_size", str(cfg["step_size"]),
        "-npp", str(cfg["preprocessing_workers"]), "-nps", str(cfg["export_workers"]),
    ]
    if not cfg["use_mirroring"]:
        command.append("--disable_tta")
    env = os.environ.copy()
    for key in ("nnUNet_raw", "nnUNet_preprocessed", "nnUNet_results"):
        env.setdefault(key, str(out))
    subprocess.run(command, env=env, check=True)
    masks = {
        f"{case.name.removesuffix('_0000.nii.gz')}.nii.gz": case
        for case in cases
    }
    if {p.name for p in predictions.glob("*.nii.gz")} != set(masks):
        raise RuntimeError("The predicted masks do not match the input case list.")
    # Verify that each exported mask is on its prepared CT grid before measuring volumes.
    for name, case in masks.items():
        image = nib.load(case)
        mask = nib.load(predictions / name)
        if image.shape != mask.shape or not np.allclose(image.affine, mask.affine, atol=1e-4, rtol=0):
            raise RuntimeError(f"Prepared image and prediction geometry differ: {name}")
    (out / "organ_labels.json").write_text(json.dumps(labels, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
