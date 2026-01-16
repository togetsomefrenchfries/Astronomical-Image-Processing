import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
from matplotlib.widgets import CheckButtons
from astropy.io import fits
from astropy.visualization import ZScaleInterval
from scipy import ndimage
import warnings
import os
warnings.filterwarnings('ignore')

class AstronomicalMaskTool:
    """
    Interactive mask tool for astronomical images
    """
    
    def __init__(self, fits_file):
        """
        Initialize the mask tool with a FITS file
        
        Parameters:
        -----------
        fits_file : str
            Path to the FITS file
        """
        self.fits_file = fits_file
        self.load_fits()
        self.mask_history = []  # Store all masks created
        self.current_mask = None
        self.mask_descriptions = []  # Store descriptions of each mask
        
    def load_fits(self):
        """Load FITS file and extract image data"""
        with fits.open(self.fits_file) as hdul:
            self.data = hdul[0].data
            self.header = hdul[0].header
        print(f"Image loaded: shape {self.data.shape}")
        print(f"Data range: [{np.nanmin(self.data):.2f}, {np.nanmax(self.data):.2f}]")
    
    def create_threshold_mask(self, threshold=10000, description=None):
        """
        Create mask for pixels above a threshold value
        
        Parameters:
        -----------
        threshold : float
            Pixel values above this threshold will be masked
        description : str
            Description of the mask (default: auto-generated)
        
        Returns:
        --------
        mask : ndarray
            Boolean array where True = masked
        """
        mask = self.data > threshold
        n_masked = np.sum(mask)
        
        if description is None:
            description = f"Threshold_{threshold}"
        
        print(f"Mask created: {description}")
        print(f"Masked pixels: {n_masked} ({100*n_masked/mask.size:.2f}%)")
        
        # Store in history
        self.mask_history.append(mask)
        self.mask_descriptions.append(description)
        self.current_mask = mask
        
        return mask
    
    def create_sigma_mask(self, n_sigma=5, description=None):
        """
        Create mask for pixels N-sigma above background
        
        Parameters:
        -----------
        n_sigma : float
            Number of standard deviations above median
        description : str
            Description of the mask
        """
        median = np.nanmedian(self.data)
        std = np.nanstd(self.data)
        threshold = median + n_sigma * std
        
        if description is None:
            description = f"Sigma_{n_sigma}"
        
        return self.create_threshold_mask(threshold, description)
    
    def region_moments(self, xs, ys, weights=None, eps=1e-12):
        """
        Calculate moments and shape parameters for a region
        
        Parameters:
        -----------
        xs, ys : array-like
            Coordinates of pixels in the region
        weights : array-like, optional
            Weights for each pixel
        eps : float
            Small value to prevent division by zero
            
        Returns:
        --------
        dict with centroid, covariance, eigenvalues, angle, elongation
        """
        xs = np.asarray(xs, dtype=float)
        ys = np.asarray(ys, dtype=float)

        if weights is None:
            w = np.ones_like(xs)
        else:
            w = np.asarray(weights, dtype=float)
            w = np.clip(w, 0.0, None)

        wsum = np.sum(w) + eps
        xbar = np.sum(w * xs) / wsum
        ybar = np.sum(w * ys) / wsum

        dx = xs - xbar
        dy = ys - ybar

        cxx = np.sum(w * dx * dx) / wsum
        cyy = np.sum(w * dy * dy) / wsum
        cxy = np.sum(w * dx * dy) / wsum

        cov = np.array([[cxx, cxy],
                        [cxy, cyy]], dtype=float)

        eigvals, eigvecs = np.linalg.eigh(cov)
        idx = np.argsort(eigvals)[::-1]
        eigvals = eigvals[idx]
        eigvecs = eigvecs[:, idx]

        vx, vy = eigvecs[:, 0]
        angle = np.degrees(np.arctan2(vy, vx))

        elongation = eigvals[0] / (eigvals[1] + eps)

        return {
            "xbar": xbar, "ybar": ybar,
            "cov": cov,
            "eigvals": eigvals,
            "eigvecs": eigvecs,
            "angle_deg": angle,
            "elongation": elongation,
        }
    
    def create_smart_mask(self, threshold=10000, elongation_threshold=3.0, 
                         peak_threshold=40000, description=None):
        """
        Create an intelligent mask based on multiple criteria:
        1. Pixels > threshold are candidates
        2. For each connected region:
           - If max pixel value > peak_threshold, mask entire region
           - If elongation > elongation_threshold, mask entire region
           - Otherwise, don't mask
        
        Parameters:
        -----------
        threshold : float
            Initial threshold to identify candidate regions
        elongation_threshold : float
            Regions with elongation above this are masked (cosmic rays, artifacts)
        peak_threshold : float
            Regions with any pixel above this value are fully masked
        description : str
            Description of the mask
            
        Returns:
        --------
        mask : ndarray
            Boolean array where True = masked
        """
        # Step 1: Find candidate regions (pixels > threshold)
        candidate_mask = self.data > threshold
        
        # Step 2: Label connected regions
        labeled_regions, num_regions = ndimage.label(candidate_mask)
        
        # Step 3: Analyze each region
        final_mask = np.zeros_like(self.data, dtype=bool)
        
        stats = []
        for region_id in range(1, num_regions + 1):
            region_mask = (labeled_regions == region_id)
            ys, xs = np.where(region_mask)
            
            if len(xs) == 0:
                continue
            
            # Get pixel values in this region
            region_values = self.data[ys, xs]
            max_value = np.max(region_values)
            
            # Criterion 1: Peak value check
            if max_value > peak_threshold:
                final_mask[region_mask] = True
                reason = f"peak>{peak_threshold}"
                stats.append({
                    'region': region_id,
                    'pixels': len(xs),
                    'max_value': max_value,
                    'masked': True,
                    'reason': reason
                })
                continue
            
            # Criterion 2: Elongation check
            if len(xs) >= 3:  # Need at least 3 pixels for meaningful shape analysis
                moments = self.region_moments(xs, ys, weights=region_values)
                elongation = moments['elongation']
                
                if elongation > elongation_threshold:
                    final_mask[region_mask] = True
                    reason = f"elongation={elongation:.2f}"
                    stats.append({
                        'region': region_id,
                        'pixels': len(xs),
                        'max_value': max_value,
                        'elongation': elongation,
                        'masked': True,
                        'reason': reason
                    })
                    continue
            
            # Region passed all tests - not masked
            stats.append({
                'region': region_id,
                'pixels': len(xs),
                'max_value': max_value,
                'elongation': elongation if len(xs) >= 3 else None,
                'masked': False,
                'reason': 'passed'
            })
        
        n_masked = np.sum(final_mask)
        n_passed = num_regions - len([s for s in stats if s['masked']])
        
        if description is None:
            description = f"Smart_t{threshold}_e{elongation_threshold}_p{peak_threshold}"
        
        print(f"Mask created: {description}")
        print(f"Total candidate regions: {num_regions}")
        print(f"Regions masked: {len([s for s in stats if s['masked']])} "
              f"(peak: {len([s for s in stats if 'peak' in s.get('reason', '')])}, "
              f"elongation: {len([s for s in stats if 'elongation' in s.get('reason', '')])})")
        print(f"Regions passed: {n_passed}")
        print(f"Total masked pixels: {n_masked} ({100*n_masked/final_mask.size:.2f}%)")
        
        # Store in history
        self.mask_history.append(final_mask)
        self.mask_descriptions.append(description)
        self.current_mask = final_mask
        
        return final_mask, stats
    
    def get_contours(self, mask):
        """
        Extract contours from mask for visualization
        
        Parameters:
        -----------
        mask : ndarray
            Boolean mask array
            
        Returns:
        --------
        contours : list
            List of contour coordinates
        """
        # Label connected regions
        labeled_mask, num_features = ndimage.label(mask)
        
        contours = []
        for i in range(1, num_features + 1):
            region = (labeled_mask == i).astype(np.uint8)
            
            # Find boundary pixels
            eroded = ndimage.binary_erosion(region)
            boundary = region & ~eroded
            
            # Get coordinates
            y_coords, x_coords = np.where(boundary)
            if len(x_coords) > 0:
                contours.append(np.column_stack([x_coords, y_coords]))
        
        return contours
    
    def find_region_maxima(self, mask, description="Final_Area_Max"):
        """
        Find the maximum value point in each connected region of the mask
        
        Parameters:
        -----------
        mask : ndarray
            Boolean mask array
        description : str
            Description for this maxima detection
            
        Returns:
        --------
        maxima_coords : list of tuples
            List of (x, y, value) for each region's maximum
        """
        # Label connected regions
        labeled_regions, num_regions = ndimage.label(mask)
        
        maxima_coords = []
        
        for region_id in range(1, num_regions + 1):
            region_mask = (labeled_regions == region_id)
            ys, xs = np.where(region_mask)
            
            if len(xs) == 0:
                continue
            
            # Find the maximum value in this region
            region_values = self.data[ys, xs]
            max_idx = np.argmax(region_values)
            max_value = region_values[max_idx]
            max_x = xs[max_idx]
            max_y = ys[max_idx]
            
            maxima_coords.append((max_x, max_y, max_value))
        
        print(f"\n{description}: Found {len(maxima_coords)} regional maxima")
        
        return maxima_coords
    
    def visualize_interactive(self, colormap_per_mask=None, show_maxima=None):
        """
        Create interactive visualization with checkboxes to toggle masks
        
        Parameters:
        -----------
        colormap_per_mask : list of str, optional
            List of colormaps for each mask. If None, uses default colors.
            Suggested: ['Reds', 'Blues', 'Greens', 'Purples', 'Oranges']
        show_maxima : list of int, optional
            List of mask indices for which to show regional maxima points
        """
        if len(self.mask_history) == 0:
            print("No masks created yet. Create a mask first.")
            return
        
        # Default colormaps for different masks
        if colormap_per_mask is None:
            colormap_per_mask = ['YlOrRd', 'Blues', 'Greens', 'Purples', 'Oranges']
        
        # Setup figure
        fig, ax = plt.subplots(figsize=(14, 10))
        plt.subplots_adjust(left=0.3)
        
        # Display image with ZScale
        zscale = ZScaleInterval()
        vmin, vmax = zscale.get_limits(self.data)
        im = ax.imshow(self.data, origin='lower', cmap='gray', 
                      vmin=vmin, vmax=vmax, interpolation='nearest')
        ax.set_title('Astronomical Image with Masks (Different colors for comparison)')
        ax.set_xlabel('X (pixels)')
        ax.set_ylabel('Y (pixels)')
        
        # Add colorbar
        cbar = plt.colorbar(im, ax=ax)
        cbar.set_label('Pixel Value')
        
        # Storage for visualization elements
        self.mask_overlays = []
        self.maxima_scatters = []
        
        # Calculate maxima for masks if requested
        maxima_data = {}
        if show_maxima is not None:
            for idx in show_maxima:
                if idx < len(self.mask_history):
                    mask = self.mask_history[idx]
                    desc = self.mask_descriptions[idx]
                    maxima_coords = self.find_region_maxima(mask, f"{desc}_Maxima")
                    maxima_data[idx] = maxima_coords
        
        # Create overlays for each mask with different colors
        for idx, (mask, desc) in enumerate(zip(self.mask_history, self.mask_descriptions)):
            # Create semi-transparent overlay
            masked_overlay = np.ma.masked_where(~mask, np.ones_like(self.data))
            cmap = colormap_per_mask[idx % len(colormap_per_mask)]
            overlay = ax.imshow(masked_overlay, origin='lower', 
                              cmap=cmap, alpha=0.4, vmin=0, vmax=1)
            overlay.set_visible(False)
            self.mask_overlays.append(overlay)
            
            # Add maxima points if available
            if idx in maxima_data:
                coords = maxima_data[idx]
                if coords:
                    xs = [c[0] for c in coords]
                    ys = [c[1] for c in coords]
                    scatter = ax.scatter(xs, ys, c='cyan', s=150, marker='o', 
                                       edgecolors='blue', linewidths=2.5, 
                                       alpha=0.8, zorder=10)
                    scatter.set_visible(False)
                    self.maxima_scatters.append((idx, scatter))
            
        # Create checkboxes
        rax = plt.axes([0.05, 0.35, 0.22, 0.4])
        labels = []
        for idx, (desc, mask) in enumerate(zip(self.mask_descriptions, self.mask_history)):
            label = f"{desc}\n({np.sum(mask)} px)"
            if idx in maxima_data:
                label += f"\n+ Maxima ({len(maxima_data[idx])})"
            labels.append(label)
        
        visibility = [False for _ in range(len(self.mask_history))]
        
        # Don't show any mask by default - let user choose
        
        check = CheckButtons(rax, labels, visibility)
        
        def toggle_mask(label):
            # Find which mask was toggled
            idx = labels.index(label)
            
            # Toggle overlay
            self.mask_overlays[idx].set_visible(not self.mask_overlays[idx].get_visible())
            
            # Toggle maxima scatter if it exists
            for scatter_idx, scatter in self.maxima_scatters:
                if scatter_idx == idx:
                    scatter.set_visible(not scatter.get_visible())
            
            plt.draw()
        
        check.on_clicked(toggle_mask)
        
        # Add info text with color legend
        color_names = ['Yellow/Red', 'Blue', 'Green', 'Purple', 'Orange']
        info_lines = ["Select masks to compare:\n"]
        for idx, desc in enumerate(self.mask_descriptions):
            color = color_names[idx % len(color_names)]
            info_lines.append(f"- {color}: {desc}")
            if idx in maxima_data:
                info_lines.append(f"  • Cyan dots = region maxima")
        info_text = "\n".join(info_lines)
        
        plt.figtext(0.05, 0.08, info_text, fontsize=8, 
                   bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5))
        
        plt.show()
        
        return fig, ax, check
    
    def save_mask(self, mask_idx=-1, output_prefix="masked"):
        """
        Save mask to FITS files
        
        Parameters:
        -----------
        mask_idx : int
            Index of mask to save (-1 for most recent)
        output_prefix : str
            Prefix for output filenames
        """
        if len(self.mask_history) == 0:
            print("No masks to save.")
            return
        
        mask = self.mask_history[mask_idx]
        description = self.mask_descriptions[mask_idx]
        
        # Create masked image (set masked pixels to NaN)
        # Convert to float to support NaN values
        masked_data = self.data.astype(np.float64)
        masked_data[mask] = np.nan
        
        # Create binary mask (1 = masked, 0 = not masked)
        binary_mask = mask.astype(np.uint8)
        
        # Generate filenames
        base_name = self.fits_file.replace('.fits', '').replace('.fit', '')
        masked_image_file = f"{base_name}_{output_prefix}_{description}.fits"
        binary_mask_file = f"{base_name}_{output_prefix}_{description}_binary.fits"
        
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
    
    def combine_masks(self, mask_indices, operation='OR', description=None):
        """
        Combine multiple masks using logical operations
        
        Parameters:
        -----------
        mask_indices : list
            Indices of masks to combine
        operation : str
            'OR' (union) or 'AND' (intersection)
        description : str
            Description for combined mask
        """
        if operation.upper() == 'OR':
            combined = np.zeros_like(self.mask_history[0], dtype=bool)
            for idx in mask_indices:
                combined |= self.mask_history[idx]
            op_str = "OR"
        elif operation.upper() == 'AND':
            combined = np.ones_like(self.mask_history[0], dtype=bool)
            for idx in mask_indices:
                combined &= self.mask_history[idx]
            op_str = "AND"
        else:
            raise ValueError("Operation must be 'OR' or 'AND'")
        
        if description is None:
            desc_parts = [self.mask_descriptions[i] for i in mask_indices]
            description = f"Combined_{op_str}_" + "_".join(desc_parts)
        
        self.mask_history.append(combined)
        self.mask_descriptions.append(description)
        self.current_mask = combined
        
        print(f"Combined mask created: {description}")
        print(f"Masked pixels: {np.sum(combined)} ({100*np.sum(combined)/combined.size:.2f}%)")
        
        return combined


# Example usage
if __name__ == "__main__":
    # Get the directory where this script is located
    script_dir = os.path.dirname(os.path.abspath(__file__))
    fits_file = os.path.join(script_dir, "mosaic.fits")
    
    # Check if file exists
    if not os.path.exists(fits_file):
        print(f"Error: Cannot find {fits_file}")
        print(f"Current directory: {os.getcwd()}")
        print(f"Script directory: {script_dir}")
        exit(1)
    
    # Initialize the tool
    tool = AstronomicalMaskTool(fits_file)
    
    print("\n" + "="*60)
    print("ALGORITHM 1: Simple Threshold")
    print("="*60)
    # Create a simple threshold mask (all pixels > 10000)
    tool.create_threshold_mask(threshold=10000, description="Simple_Threshold_10k")
    
    print("\n" + "="*60)
    print("ALGORITHM 2: Smart Mask (Threshold + Shape + Peak)")
    print("="*60)
    # Create smart mask: regions > 10k, but only mask if:
    # - elongation > 3.0 (likely cosmic rays/artifacts)
    # - OR peak value > 40000 (saturated regions)
    mask_smart, stats = tool.create_smart_mask(
        threshold=10000,           # Start with pixels > 10k
        elongation_threshold=3.0,  # Elongated features (cosmic rays)
        peak_threshold=40000,      # Very bright peaks (saturated)
        description="Smart_Elongation3_Peak40k"
    )
    
    # Save both masks
    print("\n" + "="*60)
    print("Saving masks...")
    print("="*60)
    tool.save_mask(mask_idx=0, output_prefix="masked")  # Simple threshold
    tool.save_mask(mask_idx=1, output_prefix="masked")  # Smart mask
    
    # Visualize interactively - you can toggle both masks to compare
    print("\n" + "="*60)
    print("Opening interactive visualization...")
    print("="*60)
    print("Tips:")
    print("- Check 'Simple_Threshold_10k' to see all pixels > 10k (Yellow/Red)")
    print("- Check 'Smart_Elongation3_Peak40k' to see refined mask (Blue)")
    print("  • Cyan dots show the maximum value point in each masked region")
    print("- Check both to see the difference!")
    print("- Blue regions that don't overlap with Yellow/Red = false positives removed")
    print("- Yellow/Red regions without Blue = regions that passed the smart filter")
    print("\nClose the window to end the program.")
    
    # Visualize with maxima points shown for the smart mask (index 1)
    tool.visualize_interactive(show_maxima=[1])
    
    # Optional: Create a difference mask to see what was filtered out
    print("\n" + "="*60)
    print("Creating comparison...")
    print("="*60)
    simple_mask = tool.mask_history[0]
    smart_mask = tool.mask_history[1]
    
    removed_pixels = np.sum(simple_mask & ~smart_mask)
    kept_pixels = np.sum(smart_mask)
    
    print(f"Simple threshold masked: {np.sum(simple_mask)} pixels")
    print(f"Smart mask masked: {np.sum(smart_mask)} pixels")
    print(f"Pixels removed by smart filter: {removed_pixels} ({100*removed_pixels/np.sum(simple_mask):.1f}% of simple mask)")
    print(f"Reduction: {100*(1-np.sum(smart_mask)/np.sum(simple_mask)):.1f}%")
    
    # To save a specific mask:
    # tool.save_mask(mask_idx=0, output_prefix="masked")