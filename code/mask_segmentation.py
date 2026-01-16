import numpy as np
import matplotlib.pyplot as plt
from matplotlib.widgets import CheckButtons
from astropy.io import fits
from astropy.visualization import ZScaleInterval
from scipy import ndimage as ndi
import os
import logging
import warnings
from typing import Dict, Optional, Tuple

from astropy.modeling import fitting, models
from astropy.modeling.core import Model as AstropyModel

# Setup logging
logging.basicConfig(level=logging.INFO, format='%(levelname)s: %(message)s')
warnings.filterwarnings('ignore')


def detect_threshold(
    image: np.ndarray,
    background: float,
    sigma_noise: float,
    sigma_thresh: float,
    pre_smooth_sigma: float = 0.0,
    min_area: int = 0,
    exclude_mask: Optional[np.ndarray] = None,
) -> Tuple[np.ndarray, np.ndarray, int, float]:
    """Detect sources by thresholding and connected-component labeling."""
    threshold_value = background + sigma_thresh * sigma_noise
    logging.info(
        "Detection threshold: %.3f (bkg=%.3f + %.2f*sigma=%.3f)",
        threshold_value,
        background,
        sigma_thresh,
        sigma_noise,
    )
    # Optional pre-smooth
    work = image
    if pre_smooth_sigma and pre_smooth_sigma > 0:
        work = ndi.gaussian_filter(image, pre_smooth_sigma)
    # Basic threshold
    mask = work > threshold_value
    # Morphological clean-up: remove very small or isolated pixels
    if exclude_mask is not None:
        mask &= ~exclude_mask
    mask = ndi.binary_opening(mask, structure=np.ones((3, 3), dtype=bool))
    mask = ndi.binary_closing(mask, structure=np.ones((3, 3), dtype=bool))
    # Label connected components
    structure = np.ones((3, 3), dtype=bool)  # 8-connected
    labeled, num_labels = ndi.label(mask, structure=structure)
    # Remove small areas if requested
    if min_area and min_area > 1 and num_labels > 0:
        sizes = ndi.sum(np.ones_like(labeled), labeled, index=np.arange(1, num_labels + 1))
        keep = np.where(sizes >= min_area)[0] + 1
        keep_mask = np.isin(labeled, keep)
        labeled, num_labels = ndi.label(keep_mask, structure=structure)
        mask = keep_mask
    logging.info("Detected %d connected components.", num_labels)
    return mask, labeled, num_labels, float(threshold_value)


def compute_saturation_mask(
    image: np.ndarray, threshold: float = 10000.0, dilation: int = 12
) -> np.ndarray:
    """Mask saturated/blooming pixels that exceed the linearity limit."""
    mask = image >= threshold
    if dilation > 0:
        structure = np.ones((dilation * 2 + 1, dilation * 2 + 1), dtype=bool)
        mask = ndi.binary_dilation(mask, structure=structure)
    return mask


def _find_local_peaks(patch: np.ndarray, mask: np.ndarray) -> np.ndarray:
    data = np.where(mask, patch, np.min(patch))
    maxima = ndi.maximum_filter(data, size=3)
    peaks = (data == maxima) & mask
    coords = np.column_stack(np.nonzero(peaks))
    if coords.size == 0:
        return coords
    brightness = data[coords[:, 0], coords[:, 1]]
    order = np.argsort(brightness)[::-1]
    coords = coords[order]
    return coords[: min(coords.shape[0], 5)]


def _fit_gaussians(
    patch: np.ndarray, mask: np.ndarray, centers: np.ndarray
) -> Tuple[float, Optional[AstropyModel]]:
    if mask.sum() == 0:
        return float("inf"), None

    ny, nx = patch.shape
    y_grid, x_grid = np.mgrid[:ny, :nx]
    background = float(np.median(patch[mask]))
    model: AstropyModel = models.Const2D(amplitude=background)
    for center in centers:
        y0, x0 = center
        amplitude = float(max(patch[int(round(y0)), int(round(x0))] - background, 0.0))
        gauss = models.Gaussian2D(
            amplitude=amplitude,
            x_mean=x0,
            y_mean=y0,
            x_stddev=1.5,
            y_stddev=1.5,
        )
        model += gauss

    fitter = fitting.LevMarLSQFitter()
    mask_float = mask.astype(float)
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            fitted = fitter(model, x_grid, y_grid, patch, weights=mask_float)
    except Exception:
        return float("inf"), None

    residual = ((patch - fitted(x_grid, y_grid)) * mask_float) ** 2
    return float(np.sum(residual)), fitted


def _split_mask_by_peaks(
    mask: np.ndarray, centers: np.ndarray, offset_y: int, offset_x: int
) -> np.ndarray:
    yy, xx = np.nonzero(mask)
    if yy.size == 0:
        return np.zeros_like(mask, dtype=int)
    coords = np.column_stack((yy + offset_y, xx + offset_x))
    peak_coords = centers + np.array([[offset_y, offset_x]])
    dist = np.sum((coords[:, None, :] - peak_coords[None, :, :]) ** 2, axis=-1)
    assigned = np.argmin(dist, axis=1)
    result = np.zeros_like(mask, dtype=int)
    result[yy, xx] = assigned + 1
    return result


def _compute_fwhm(image: np.ndarray, mask: np.ndarray) -> float:
    yy, xx = np.nonzero(mask)
    if yy.size == 0:
        return float("nan")
    vals = image[yy, xx]
    total = np.sum(vals)
    if total <= 0 or not np.isfinite(total):
        return float("nan")
    x_mean = np.sum(vals * xx) / total
    y_mean = np.sum(vals * yy) / total
    var_x = np.sum(vals * (xx - x_mean) ** 2) / total
    var_y = np.sum(vals * (yy - y_mean) ** 2) / total
    rms = np.sqrt(max(var_x, 1e-6) + max(var_y, 1e-6)) / np.sqrt(2)
    return 2.355 * rms


def deblend_sources(
    image: np.ndarray,
    labeled: np.ndarray,
    detection_mask: np.ndarray,
    saturation_mask: np.ndarray,
    seeing_fwhm: float = 4.0,
) -> Tuple[np.ndarray, Dict[int, Dict[str, float]]]:
    """Split multi-peaked detections and record FWHM/flags."""
    component_map: Dict[int, int] = {}
    original_labels = np.unique(labeled)
    next_label = int(labeled.max()) + 1
    slices = ndi.find_objects(labeled)
    for label_id in original_labels:
        if label_id == 0:
            continue
        slc = slices[label_id - 1] if label_id - 1 < len(slices) else None
        if slc is None:
            continue
        obj_mask = (labeled[slc] == label_id)
        if not obj_mask.any():
            continue
        patch = image[slc]
        peaks = _find_local_peaks(patch, obj_mask)
        if peaks.shape[0] <= 1:
            component_map[label_id] = 1
            continue
        res_single, _ = _fit_gaussians(patch, obj_mask, peaks[[0]])
        res_multi, _ = _fit_gaussians(patch, obj_mask, peaks)
        if res_multi < res_single * 0.7:
            labeled[slc][obj_mask] = 0
            split = _split_mask_by_peaks(
                obj_mask,
                peaks,
                offset_y=slc[0].start,
                offset_x=slc[1].start,
            )
            num_components = len(peaks)
            for comp_idx in range(1, num_components + 1):
                comp_mask = split == comp_idx
                if not comp_mask.any():
                    continue
                labeled[slc][comp_mask] = next_label
                component_map[next_label] = num_components
                next_label += 1
            continue
        component_map[label_id] = 1

    final_props: Dict[int, Dict[str, float]] = {}
    final_labels = np.unique(labeled)
    for label_id in final_labels:
        if label_id == 0:
            continue
        source_mask = labeled == label_id
        final_props[label_id] = {
            "fwhm_px": _compute_fwhm(image, source_mask),
            "parent_components": float(component_map.get(label_id, 1)),
            "touches_saturation": float(np.any(source_mask & saturation_mask)),
        }
    return labeled, final_props


class SegmentationMaskTool:
    """
    Advanced mask tool using source segmentation
    """
    
    def __init__(self, fits_file, existing_mask_file=None):
        """
        Initialize the segmentation mask tool
        
        Parameters:
        -----------
        fits_file : str
            Path to the FITS image file
        existing_mask_file : str, optional
            Path to existing binary mask FITS file
        """
        self.fits_file = fits_file
        self.load_fits()
        
        # Load existing mask if provided
        self.existing_mask = None
        if existing_mask_file and os.path.exists(existing_mask_file):
            with fits.open(existing_mask_file) as hdul:
                self.existing_mask = hdul[0].data.astype(bool)
            print(f"Loaded existing mask: {np.sum(self.existing_mask)} pixels masked")
        
        self.segmentation_map = None
        self.mask_history = []
        self.mask_descriptions = []
    
    def load_fits(self):
        """Load FITS file and extract image data"""
        with fits.open(self.fits_file) as hdul:
            self.data = hdul[0].data
            self.header = hdul[0].header
        print(f"Image loaded: shape {self.data.shape}")
        print(f"Data range: [{np.nanmin(self.data):.2f}, {np.nanmax(self.data):.2f}]")
    
    def segment_sources(self, sigma_thresh=3.0, min_area=5, deblend=True):
        """
        Segment image into individual light sources
        
        Parameters:
        -----------
        sigma_thresh : float
            Detection threshold in sigma units
        min_area : int
            Minimum area for a detection
        deblend : bool
            Whether to deblend overlapping sources
        """
        print("\n" + "="*60)
        print("SEGMENTING LIGHT SOURCES")
        print("="*60)
        
        # Estimate background and noise
        background = np.nanmedian(self.data)
        sigma_noise = np.nanstd(self.data)
        
        print(f"Background: {background:.2f}")
        print(f"Noise (sigma): {sigma_noise:.2f}")
        
        # Detect sources
        detection_mask, labeled, num_labels, threshold = detect_threshold(
            self.data,
            background,
            sigma_noise,
            sigma_thresh,
            pre_smooth_sigma=0.0,
            min_area=min_area,
            exclude_mask=self.existing_mask
        )
        
        print(f"Initial detections: {num_labels} sources")
        
        # Deblend if requested
        if deblend:
            print("Deblending overlapping sources...")
            saturation_mask = compute_saturation_mask(self.data, threshold=10000.0, dilation=0)
            labeled, props = deblend_sources(
                self.data,
                labeled,
                detection_mask,
                saturation_mask,
                seeing_fwhm=4.0
            )
            num_labels = len(np.unique(labeled)) - 1
            print(f"After deblending: {num_labels} sources")
        
        self.segmentation_map = labeled
        print(f"Segmentation complete: {num_labels} segments")
        
        return labeled, num_labels
    
    def create_segment_expanded_mask(self, overlap_threshold=1, description=None):
        """
        Create mask by expanding any segment that overlaps with existing mask
        
        Parameters:
        -----------
        overlap_threshold : int
            Minimum number of overlapping pixels to trigger masking
        description : str
            Description for this mask
        
        Returns:
        --------
        mask : ndarray
            Boolean mask where entire segments are masked if they touch existing mask
        """
        if self.segmentation_map is None:
            raise ValueError("Must run segment_sources() first")
        
        if self.existing_mask is None:
            raise ValueError("No existing mask provided")
        
        print("\n" + "="*60)
        print("CREATING SEGMENT-EXPANDED MASK")
        print("="*60)
        
        # Initialize new mask
        expanded_mask = np.zeros_like(self.data, dtype=bool)
        
        # Get all segment labels
        segment_labels = np.unique(self.segmentation_map)
        segment_labels = segment_labels[segment_labels > 0]  # Exclude background (0)
        
        masked_segments = []
        kept_segments = []
        
        for label in segment_labels:
            segment_mask = (self.segmentation_map == label)
            
            # Check overlap with existing mask
            overlap = np.sum(segment_mask & self.existing_mask)
            
            if overlap >= overlap_threshold:
                # Mask entire segment
                expanded_mask |= segment_mask
                masked_segments.append((label, overlap, np.sum(segment_mask)))
            else:
                kept_segments.append((label, overlap, np.sum(segment_mask)))
        
        if description is None:
            description = f"Segment_Expanded_Mask"
        
        print(f"Segments checked: {len(segment_labels)}")
        print(f"Segments masked (overlap >= {overlap_threshold}): {len(masked_segments)}")
        print(f"Segments kept: {len(kept_segments)}")
        print(f"Total pixels masked: {np.sum(expanded_mask)} ({100*np.sum(expanded_mask)/expanded_mask.size:.2f}%)")
        
        # Show some statistics
        if masked_segments:
            print("\nMasked segments (top 10 by overlap):")
            masked_segments.sort(key=lambda x: x[1], reverse=True)
            for i, (label, overlap, size) in enumerate(masked_segments[:10]):
                print(f"  Segment {label}: {overlap} overlapping pixels, {size} total pixels")
        
        # Store in history
        self.mask_history.append(expanded_mask)
        self.mask_descriptions.append(description)
        
        return expanded_mask, masked_segments, kept_segments
    
    def visualize_segmentation(self):
        """Visualize the segmentation map"""
        if self.segmentation_map is None:
            print("No segmentation map available. Run segment_sources() first.")
            return
        
        fig, axes = plt.subplots(1, 2, figsize=(16, 8))
        
        # Original image
        zscale = ZScaleInterval()
        vmin, vmax = zscale.get_limits(self.data)
        axes[0].imshow(self.data, origin='lower', cmap='gray', vmin=vmin, vmax=vmax)
        axes[0].set_title('Original Image (ZScale)')
        axes[0].set_xlabel('X (pixels)')
        axes[0].set_ylabel('Y (pixels)')
        
        # Segmentation map
        num_segments = len(np.unique(self.segmentation_map)) - 1
        seg_display = np.ma.masked_where(self.segmentation_map == 0, self.segmentation_map)
        im = axes[1].imshow(seg_display, origin='lower', cmap='nipy_spectral', interpolation='nearest')
        axes[1].set_title(f'Segmentation Map ({num_segments} segments)')
        axes[1].set_xlabel('X (pixels)')
        axes[1].set_ylabel('Y (pixels)')
        plt.colorbar(im, ax=axes[1], label='Segment ID')
        
        plt.tight_layout()
        plt.show()
        
        return fig, axes
    
    def visualize_interactive(self):
        """
        Create interactive visualization comparing masks
        """
        if len(self.mask_history) == 0:
            print("No masks created yet.")
            return
        
        # Setup figure
        fig, ax = plt.subplots(figsize=(14, 10))
        plt.subplots_adjust(left=0.3)
        
        # Display image with ZScale
        zscale = ZScaleInterval()
        vmin, vmax = zscale.get_limits(self.data)
        im = ax.imshow(self.data, origin='lower', cmap='gray', 
                      vmin=vmin, vmax=vmax, interpolation='nearest')
        ax.set_title('Segmentation-Based Mask Comparison')
        ax.set_xlabel('X (pixels)')
        ax.set_ylabel('Y (pixels)')
        
        # Add colorbar
        cbar = plt.colorbar(im, ax=ax)
        cbar.set_label('Pixel Value')
        
        # Storage for visualization elements
        self.mask_overlays = []
        
        # Color maps for different masks
        colormaps = ['Reds', 'Blues', 'Greens', 'Purples']
        
        # Add existing mask if available
        all_masks = []
        all_descriptions = []
        
        if self.existing_mask is not None:
            all_masks.append(self.existing_mask)
            all_descriptions.append(f"Original Mask\n({np.sum(self.existing_mask)} px)")
        
        for mask, desc in zip(self.mask_history, self.mask_descriptions):
            all_masks.append(mask)
            all_descriptions.append(f"{desc}\n({np.sum(mask)} px)")
        
        # Create overlays
        for idx, mask in enumerate(all_masks):
            masked_overlay = np.ma.masked_where(~mask, np.ones_like(self.data))
            cmap = colormaps[idx % len(colormaps)]
            overlay = ax.imshow(masked_overlay, origin='lower', 
                              cmap=cmap, alpha=0.4, vmin=0, vmax=1)
            overlay.set_visible(False)
            self.mask_overlays.append(overlay)
        
        # Create checkboxes
        rax = plt.axes([0.05, 0.35, 0.22, 0.4])
        labels = all_descriptions
        visibility = [False for _ in range(len(all_masks))]
        
        check = CheckButtons(rax, labels, visibility)
        
        def toggle_mask(label):
            idx = labels.index(label)
            self.mask_overlays[idx].set_visible(not self.mask_overlays[idx].get_visible())
            plt.draw()
        
        check.on_clicked(toggle_mask)
        
        # Add info text
        color_names = ['Red', 'Blue', 'Green', 'Purple']
        info_lines = ["Mask comparison:\n"]
        for idx, desc in enumerate(all_descriptions):
            color = color_names[idx % len(color_names)]
            short_desc = desc.split('\n')[0]
            info_lines.append(f"- {color}: {short_desc}")
        info_text = "\n".join(info_lines)
        
        plt.figtext(0.05, 0.08, info_text, fontsize=8, 
                   bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5))
        
        plt.show()
        
        return fig, ax, check
    
    def save_mask(self, mask_idx=-1, output_prefix="segmented"):
        """Save mask to FITS files"""
        if len(self.mask_history) == 0:
            print("No masks to save.")
            return
        
        mask = self.mask_history[mask_idx]
        description = self.mask_descriptions[mask_idx]
        
        # Create masked image
        masked_data = self.data.astype(np.float64)
        masked_data[mask] = np.nan
        
        # Create binary mask
        binary_mask = mask.astype(np.uint8)
        
        # Generate filenames
        base_name = os.path.splitext(os.path.basename(self.fits_file))[0]
        script_dir = os.path.dirname(os.path.abspath(__file__))
        masked_image_file = os.path.join(script_dir, f"{base_name}_{output_prefix}_{description}.fits")
        binary_mask_file = os.path.join(script_dir, f"{base_name}_{output_prefix}_{description}_binary.fits")
        
        # Save masked image
        hdu_masked = fits.PrimaryHDU(masked_data, header=self.header)
        hdu_masked.header['MASKTYPE'] = (description, 'Mask algorithm used')
        hdu_masked.header['NPIXMASK'] = (np.sum(mask), 'Number of masked pixels')
        hdu_masked.writeto(masked_image_file, overwrite=True)
        print(f"Masked image saved to: {masked_image_file}")
        
        # Save binary mask
        hdu_binary = fits.PrimaryHDU(binary_mask, header=self.header)
        hdu_binary.header['MASKTYPE'] = (description, 'Mask algorithm used')
        hdu_binary.header['BUNIT'] = ('Boolean', 'Mask values: 1=masked, 0=not masked')
        hdu_binary.writeto(binary_mask_file, overwrite=True)
        print(f"Binary mask saved to: {binary_mask_file}")
        
        return masked_image_file, binary_mask_file
    
    def save_segmentation_map(self):
        """Save the segmentation map to FITS file"""
        if self.segmentation_map is None:
            print("No segmentation map to save.")
            return
        
        base_name = os.path.splitext(os.path.basename(self.fits_file))[0]
        script_dir = os.path.dirname(os.path.abspath(__file__))
        output_file = os.path.join(script_dir, f"{base_name}_segmented_map.fits")
        
        hdu = fits.PrimaryHDU(self.segmentation_map, header=self.header)
        hdu.header['SEGTYPE'] = ('Source segmentation', 'Type of segmentation')
        hdu.header['NSEGMENT'] = (len(np.unique(self.segmentation_map)) - 1, 'Number of segments')
        hdu.writeto(output_file, overwrite=True)
        print(f"Segmentation map saved to: {output_file}")
        
        return output_file


# Example usage
if __name__ == "__main__":
    # Get file paths
    script_dir = os.path.dirname(os.path.abspath(__file__))
    fits_file = os.path.join(script_dir, "mosaic.fits")
    
    # Path to existing mask (from previous mask.py run)
    existing_mask_file = os.path.join(script_dir, "mosaic_masked_Smart_Elongation3_Peak40k_binary.fits")
    
    # Check if files exist
    if not os.path.exists(fits_file):
        print(f"Error: Cannot find {fits_file}")
        exit(1)
    
    if not os.path.exists(existing_mask_file):
        print(f"Warning: Cannot find existing mask {existing_mask_file}")
        print("Will proceed without existing mask.")
        existing_mask_file = None
    
    # Initialize the tool
    tool = SegmentationMaskTool(fits_file, existing_mask_file)
    
    # Segment sources
    labeled, num_segments = tool.segment_sources(
        sigma_thresh=3.0,  # 3-sigma detection threshold
        min_area=5,        # Minimum 5 pixels per source
        deblend=True       # Deblend overlapping sources
    )
    
    # Save segmentation map
    tool.save_segmentation_map()
    
    # Visualize segmentation
    print("\nShowing segmentation map...")
    tool.visualize_segmentation()
    
    # Create expanded mask based on existing mask
    if tool.existing_mask is not None:
        expanded_mask, masked_segs, kept_segs = tool.create_segment_expanded_mask(
            overlap_threshold=1  # Mask segment if any pixel overlaps
        )
        
        # Save the expanded mask
        tool.save_mask(mask_idx=-1, output_prefix="segmented")
        
        # Interactive visualization
        print("\nOpening interactive visualization...")
        print("Tips:")
        print("- Red: Original mask from smart algorithm")
        print("- Blue: Segment-expanded mask")
        print("- Compare to see which additional regions were masked")
        tool.visualize_interactive()
        
        # Statistics
        print("\n" + "="*60)
        print("COMPARISON STATISTICS")
        print("="*60)
        original_masked = np.sum(tool.existing_mask)
        expanded_masked = np.sum(expanded_mask)
        additional_masked = expanded_masked - original_masked
        print(f"Original mask: {original_masked} pixels")
        print(f"Expanded mask: {expanded_masked} pixels")
        print(f"Additional pixels masked: {additional_masked} ({100*additional_masked/original_masked:.1f}% increase)")
    else:
        print("\nNo existing mask provided. Skipping expansion step.")
        tool.visualize_segmentation()
