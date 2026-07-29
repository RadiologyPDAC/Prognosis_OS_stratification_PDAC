#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Automatically extract the largest tumor sections from a 3D CT image and mask.

This script is an independent and concise implementation of the section
selection rule used in the study:

    A_p(k) = sum_{u,v} I[M_{p,k}(u,v) > 0]
    k_p*   = argmax_k A_p(k)

Here, M is the 3D tumor mask, p is an imaging plane, and k is a slice index
along that plane. The code counts tumor-mask pixels on every slice and selects
the slice with the largest count.

2D input:
    The largest axial tumor section is replicated across three channels.

2.5D input:
    The largest axial, sagittal, and coronal tumor sections are stacked in a
    fixed three-channel order.

Important notes:
1. SimpleITK.GetArrayFromImage() commonly returns an array in [z, y, x] order.
2. axis=0/1/2 can be interpreted consistently as axial/coronal/sagittal only
   when all input images have a standardized anatomical orientation. This
   script does not silently reorient images.
3. --tumor-mask is used to identify the largest tumor section.
4. --crop-mask is optional and defines the region used for cropping. For
   example, it may contain the combined tumor and 3-mm peritumoral ROI. When
   omitted, the tumor mask is used for cropping.
5. This script performs section selection, cropping, and resizing only. It
   does not replace the study-specific windowing, intensity normalization, or
   other model preprocessing steps.
"""

import argparse
import json
import os
from typing import Dict, Optional, Sequence, Tuple

import numpy as np
import SimpleITK as sitk
from PIL import Image


# SimpleITK arrays are commonly ordered as [z, y, x].
# When anatomical orientation has been standardized:
# axis=0 is axial, axis=1 is coronal, and axis=2 is sagittal.
PLANE_TO_AXIS = {
    "axial": 0,
    "sagittal": 2,
    "coronal": 1,
}

# Fixed channel order used to construct the 2.5D input.
CHANNEL_ORDER = ("axial", "sagittal", "coronal")


def read_image(path: str) -> Tuple[sitk.Image, np.ndarray]:
    """Read a medical image and return its SimpleITK object and 3D array."""
    image = sitk.ReadImage(path)
    array = sitk.GetArrayFromImage(image)
    if array.ndim != 3:
        raise ValueError(
            "A 3D image is required; {} has array shape {}.".format(
                path, array.shape
            )
        )
    return image, array


def geometry_is_equal(
    reference: sitk.Image,
    candidate: sitk.Image,
    tolerance: float = 1e-5,
) -> bool:
    """Check whether image size, spacing, origin, and direction are equal."""
    return (
        reference.GetSize() == candidate.GetSize()
        and np.allclose(
            reference.GetSpacing(), candidate.GetSpacing(), atol=tolerance
        )
        and np.allclose(
            reference.GetOrigin(), candidate.GetOrigin(), atol=tolerance
        )
        and np.allclose(
            reference.GetDirection(), candidate.GetDirection(), atol=tolerance
        )
    )


def make_binary_tumor_mask(
    mask_array: np.ndarray,
    label: Optional[int] = None,
) -> np.ndarray:
    """
    Convert a label mask into a Boolean tumor mask.

    When label is None, every non-zero voxel is treated as tumor.
    When label is specified, only voxels equal to that value are counted.
    """
    if label is None:
        binary_mask = mask_array != 0
    else:
        binary_mask = mask_array == label

    if not np.any(binary_mask):
        raise ValueError("No tumor voxel matching the requested label was found.")

    return binary_mask


def calculate_slice_areas(
    binary_mask: np.ndarray,
    axis: int,
) -> np.ndarray:
    """
    Calculate the tumor-pixel count on every slice along one axis.

    For example, when axis=0, the function sums over the y and x dimensions
    and returns the tumor-pixel count on every axial slice. This implements:

        A_p(k) = sum_{u,v} I[M_{p,k}(u,v) > 0]
    """
    if binary_mask.ndim != 3:
        raise ValueError("The tumor mask must be a three-dimensional array.")
    if axis not in (0, 1, 2):
        raise ValueError("axis must be 0, 1, or 2.")

    # Sum over the two dimensions lying within each slice.
    reduction_axes = tuple(
        dimension
        for dimension in range(binary_mask.ndim)
        if dimension != axis
    )

    # Boolean True is counted as 1 and False as 0.
    return binary_mask.sum(axis=reduction_axes, dtype=np.int64)


def find_largest_slice(
    binary_mask: np.ndarray,
    axis: int,
) -> Tuple[int, np.ndarray]:
    """
    Return the largest tumor-slice index and all slice-area measurements.

    If several slices have the same maximum area, np.argmax returns the first
    one. This fixed tie-breaking rule makes the output deterministic.
    """
    slice_areas = calculate_slice_areas(binary_mask, axis)
    if int(slice_areas.max()) <= 0:
        raise ValueError("No tumor-containing slice was found along this axis.")

    largest_index = int(np.argmax(slice_areas))
    return largest_index, slice_areas


def take_slice(array: np.ndarray, axis: int, index: int) -> np.ndarray:
    """Extract one 2D slice from a 3D array along the requested axis."""
    return np.take(array, indices=index, axis=axis)


def calculate_bounding_box(
    binary_slice: np.ndarray,
    margin: int = 0,
) -> Tuple[int, int, int, int]:
    """
    Calculate the smallest 2D bounding box enclosing a binary ROI.

    The returned values are:
    (row_start, row_end, column_start, column_end).
    End positions follow Python's exclusive-end slicing convention.
    """
    if binary_slice.ndim != 2:
        raise ValueError("The mask used for a bounding box must be 2D.")
    if margin < 0:
        raise ValueError("margin cannot be negative.")

    rows, columns = np.where(binary_slice)
    if rows.size == 0:
        raise ValueError("The selected slice contains no cropping ROI.")

    row_start = max(int(rows.min()) - margin, 0)
    row_end = min(int(rows.max()) + 1 + margin, binary_slice.shape[0])
    column_start = max(int(columns.min()) - margin, 0)
    column_end = min(
        int(columns.max()) + 1 + margin,
        binary_slice.shape[1],
    )

    return row_start, row_end, column_start, column_end


def crop_array(
    array: np.ndarray,
    box: Sequence[int],
) -> np.ndarray:
    """Crop a 2D array using a row/column bounding box."""
    row_start, row_end, column_start, column_end = box
    return array[row_start:row_end, column_start:column_end]


def resize_float_image(
    image: np.ndarray,
    output_height: int,
    output_width: int,
) -> np.ndarray:
    """Resize a 2D CT ROI with bilinear interpolation while retaining floats."""
    if output_height <= 0 or output_width <= 0:
        raise ValueError("Output height and width must be positive.")

    pil_image = Image.fromarray(image.astype(np.float32), mode="F")
    resampling = getattr(Image, "Resampling", Image).BILINEAR
    resized = pil_image.resize(
        (output_width, output_height),
        resample=resampling,
    )
    return np.asarray(resized, dtype=np.float32)


def save_preview_png(image: np.ndarray, output_path: str) -> None:
    """
    Save a PNG preview for visual quality control.

    The preview uses ROI-level min-max scaling. It must not be treated as the
    model input or as a replacement for the study's intensity preprocessing.
    """
    finite_values = image[np.isfinite(image)]
    if finite_values.size == 0:
        preview = np.zeros(image.shape, dtype=np.uint8)
    else:
        minimum = float(finite_values.min())
        maximum = float(finite_values.max())
        if maximum > minimum:
            preview = (image - minimum) / (maximum - minimum)
            preview = np.clip(preview * 255.0, 0, 255).astype(np.uint8)
        else:
            preview = np.zeros(image.shape, dtype=np.uint8)

    Image.fromarray(preview, mode="L").save(output_path)


def extract_maximum_sections(
    image_array: np.ndarray,
    tumor_mask_array: np.ndarray,
    crop_mask_array: Optional[np.ndarray],
    label: Optional[int],
    output_height: int,
    output_width: int,
    margin: int,
) -> Tuple[Dict[str, np.ndarray], Dict[str, object]]:
    """Extract maximum tumor sections and return reproducibility metadata."""
    if image_array.shape != tumor_mask_array.shape:
        raise ValueError("The CT image and tumor mask shapes do not match.")

    if crop_mask_array is None:
        crop_mask_array = tumor_mask_array
    elif image_array.shape != crop_mask_array.shape:
        raise ValueError("The CT image and cropping-mask shapes do not match.")

    tumor_binary = make_binary_tumor_mask(tumor_mask_array, label=label)
    crop_binary = crop_mask_array != 0

    extracted = {}
    metadata = {
        "array_order": "[z, y, x]",
        "channel_order_2p5d": list(CHANNEL_ORDER),
        "selection_rule": "first index among slices with the maximum tumor-pixel count",
        "planes": {},
    }

    for plane in CHANNEL_ORDER:
        axis = PLANE_TO_AXIS[plane]

        # Identify the largest slice using the tumor mask only.
        largest_index, slice_areas = find_largest_slice(tumor_binary, axis)

        # Extract matching slices from the CT, tumor mask, and cropping mask.
        image_slice = take_slice(image_array, axis, largest_index)
        tumor_slice = take_slice(tumor_binary, axis, largest_index)
        crop_slice = take_slice(crop_binary, axis, largest_index)

        # Fall back to the tumor mask if an optional crop mask is empty here.
        if not np.any(crop_slice):
            crop_slice = tumor_slice

        # Compute the crop box from the ROI mask and crop the original CT.
        box = calculate_bounding_box(crop_slice, margin=margin)
        cropped_image = crop_array(image_slice, box)

        # Resize every plane to the same shape before channel stacking.
        resized_image = resize_float_image(
            cropped_image,
            output_height=output_height,
            output_width=output_width,
        )
        extracted[plane] = resized_image

        metadata["planes"][plane] = {
            "axis": axis,
            "largest_slice_index": largest_index,
            "largest_tumor_pixel_count": int(slice_areas[largest_index]),
            "number_of_slices": int(slice_areas.shape[0]),
            "bounding_box": [int(value) for value in box],
        }

    return extracted, metadata


def build_argument_parser() -> argparse.ArgumentParser:
    """Create the command-line argument parser."""
    parser = argparse.ArgumentParser(
        description="Extract maximum tumor sections for 2D and 2.5D models."
    )
    parser.add_argument("--image", required=True, help="Path to the 3D CT image.")
    parser.add_argument(
        "--tumor-mask",
        required=True,
        help="Path to the 3D tumor mask used for section selection.",
    )
    parser.add_argument(
        "--crop-mask",
        default=None,
        help=(
            "Optional cropping-ROI mask, such as a combined tumor and 3-mm "
            "peritumoral mask. The tumor mask is used when omitted."
        ),
    )
    parser.add_argument(
        "--output-dir",
        required=True,
        help="Directory in which outputs will be saved.",
    )
    parser.add_argument(
        "--label",
        type=int,
        default=None,
        help="Optional tumor label; by default, every non-zero voxel is used.",
    )
    parser.add_argument(
        "--output-size",
        type=int,
        nargs=2,
        metavar=("HEIGHT", "WIDTH"),
        default=(256, 256),
        help="Output ROI size; default: 256 256.",
    )
    parser.add_argument(
        "--margin",
        type=int,
        default=0,
        help="Extra pixels outside the cropping-mask bounding box; default: 0.",
    )
    return parser


def main() -> None:
    """Command-line entry point."""
    args = build_argument_parser().parse_args()
    os.makedirs(args.output_dir, exist_ok=True)

    image_itk, image_array = read_image(args.image)
    tumor_itk, tumor_mask_array = read_image(args.tumor_mask)

    if not geometry_is_equal(image_itk, tumor_itk):
        raise ValueError(
            "The CT image and tumor mask do not share the same physical geometry."
        )

    crop_mask_array = None
    if args.crop_mask is not None:
        crop_itk, crop_mask_array = read_image(args.crop_mask)
        if not geometry_is_equal(image_itk, crop_itk):
            raise ValueError(
                "The CT image and cropping mask do not share the same geometry."
            )

    output_height, output_width = args.output_size
    extracted, metadata = extract_maximum_sections(
        image_array=image_array,
        tumor_mask_array=tumor_mask_array,
        crop_mask_array=crop_mask_array,
        label=args.label,
        output_height=output_height,
        output_width=output_width,
        margin=args.margin,
    )

    # Save the maximum tumor ROI from each orthogonal plane.
    for plane, roi in extracted.items():
        np.save(
            os.path.join(args.output_dir, "{}_max_roi.npy".format(plane)),
            roi,
        )
        save_preview_png(
            roi,
            os.path.join(args.output_dir, "{}_max_roi.png".format(plane)),
        )

    # 2D input: replicate the grayscale axial ROI across three channels.
    input_2d = np.stack(
        [extracted["axial"]] * 3,
        axis=0,
    ).astype(np.float32)
    np.save(os.path.join(args.output_dir, "input_2d_chw.npy"), input_2d)

    # 2.5D input: stack axial, sagittal, and coronal ROIs in a fixed order.
    input_2p5d = np.stack(
        [extracted[plane] for plane in CHANNEL_ORDER],
        axis=0,
    ).astype(np.float32)
    np.save(os.path.join(args.output_dir, "input_2p5d_chw.npy"), input_2p5d)

    metadata["image"] = os.path.abspath(args.image)
    metadata["tumor_mask"] = os.path.abspath(args.tumor_mask)
    metadata["crop_mask"] = (
        os.path.abspath(args.crop_mask)
        if args.crop_mask is not None
        else None
    )
    metadata["output_shape_2d"] = list(input_2d.shape)
    metadata["output_shape_2p5d"] = list(input_2p5d.shape)

    with open(
        os.path.join(args.output_dir, "section_selection_metadata.json"),
        "w",
        encoding="utf-8",
    ) as file:
        json.dump(metadata, file, ensure_ascii=False, indent=2)


if __name__ == "__main__":
    main()
