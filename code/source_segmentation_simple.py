import numpy as np
import matplotlib.pyplot as plt
from astropy.io import fits
from astropy.visualization import ZScaleInterval
from scipy import ndimage as ndi
from skimage import measure
import os
import warnings
warnings.filterwarnings('ignore')


class SimpleSourceSegmentation:
    """
    Simple source segmentation tool - segments bright sources and shows contours
    """
    
    def __init__(self, fits_file):
        """
        Initialize with FITS file
        
        Parameters:
        -----------
        fits_file : str
            Path to the FITS image file
        """
        self.fits_file = fits_file
        self.load_fits()
        self.segmentation_map = None
    
    def load_fits(self):
        """Load FITS file and extract image data"""
        with fits.open(self.fits_file) as hdul:
            self.data = hdul[0].data
            self.header = hdul[0].header
        print(f"Image loaded: shape {self.data.shape}")
        print(f"Data range: [{np.nanmin(self.data):.2f}, {np.nanmax(self.data):.2f}]")
    
    def segment_sources(self, sigma_thresh=3.0, min_area=5):
        """
        Segment image into individual light sources
        
        Parameters:
        -----------
        sigma_thresh : float
            Detection threshold in sigma units (default: 3.0)
        min_area : int
            Minimum area in pixels for a source (default: 5)
        
        Returns:
        --------
        segmentation_map : ndarray
            Labeled array where each source has a unique integer ID
        num_sources : int
            Number of detected sources
        """
        print("\n" + "="*60)
        print("SEGMENTING LIGHT SOURCES")
        print("="*60)
        
        # Estimate background and noise
        background = np.nanmedian(self.data)
        sigma_noise = np.nanstd(self.data)
        threshold = background + sigma_thresh * sigma_noise
        
        print(f"Background: {background:.2f}")
        print(f"Noise (sigma): {sigma_noise:.2f}")
        print(f"Threshold: {threshold:.2f} ({sigma_thresh}σ)")
        
        # Create binary mask above threshold
        mask = self.data > threshold
        
        # Morphological cleanup - remove small noise
        mask = ndi.binary_opening(mask, structure=np.ones((3, 3)))
        mask = ndi.binary_closing(mask, structure=np.ones((3, 3)))
        
        # Label connected components (8-connected)
        structure = np.ones((3, 3), dtype=bool)
        labeled, num_labels = ndi.label(mask, structure=structure)
        
        # Filter by minimum area
        if min_area > 1:
            print(f"Filtering sources smaller than {min_area} pixels...")
            sizes = ndi.sum(np.ones_like(labeled), labeled, index=np.arange(1, num_labels + 1))
            keep = np.where(sizes >= min_area)[0] + 1
            keep_mask = np.isin(labeled, keep)
            labeled, num_labels = ndi.label(keep_mask, structure=structure)
        
        self.segmentation_map = labeled
        
        print(f"✓ Segmentation complete: {num_labels} sources detected")
        
        return labeled, num_labels
    
    def extract_contours(self, segmentation_map=None):
        """
        Extract contours for all segmented sources
        
        Parameters:
        -----------
        segmentation_map : ndarray, optional
            Segmentation map. If None, uses self.segmentation_map
        
        Returns:
        --------
        contours : list of ndarray
            List of contour coordinates for each source
        """
        if segmentation_map is None:
            segmentation_map = self.segmentation_map
        
        if segmentation_map is None:
            raise ValueError("No segmentation map available. Run segment_sources() first.")
        
        print("\nExtracting contours...")
        
        contours = []
        num_sources = np.max(segmentation_map)
        
        for source_id in range(1, num_sources + 1):
            # Create binary mask for this source
            source_mask = (segmentation_map == source_id).astype(np.uint8)
            
            # Find contours using skimage
            source_contours = measure.find_contours(source_mask, 0.5)
            
            # Store contours for this source
            for contour in source_contours:
                if len(contour) > 2:  # Need at least 3 points
                    contours.append(contour)
        
        print(f"✓ Extracted {len(contours)} contours from {num_sources} sources")
        
        return contours
    
    def visualize(self, show_contours=True, contour_color='red', contour_linewidth=1.5):
        """
        Visualize the segmentation with contours
        
        Parameters:
        -----------
        show_contours : bool
            Whether to show contours (default: True)
        contour_color : str
            Color for contour lines (default: 'red')
        contour_linewidth : float
            Line width for contours (default: 1.5)
        """
        if self.segmentation_map is None:
            print("No segmentation available. Run segment_sources() first.")
            return
        
        # Create figure with subplots
        fig, axes = plt.subplots(1, 2, figsize=(16, 8))
        
        # Left panel: Original image with contours
        zscale = ZScaleInterval()
        vmin, vmax = zscale.get_limits(self.data)
        axes[0].imshow(self.data, origin='lower', cmap='gray', vmin=vmin, vmax=vmax)
        
        if show_contours:
            contours = self.extract_contours()
            for contour in contours:
                # Note: contour coordinates are (row, col) = (y, x)
                axes[0].plot(contour[:, 1], contour[:, 0], 
                           color=contour_color, linewidth=contour_linewidth, alpha=0.8)
        
        num_sources = np.max(self.segmentation_map)
        axes[0].set_title(f'Original Image with Source Contours\n({num_sources} sources detected)')
        axes[0].set_xlabel('X (pixels)')
        axes[0].set_ylabel('Y (pixels)')
        
        # Right panel: Segmentation map (colored regions, no IDs)
        seg_display = np.ma.masked_where(self.segmentation_map == 0, self.segmentation_map)
        im = axes[1].imshow(seg_display, origin='lower', cmap='nipy_spectral', interpolation='nearest')
        axes[1].set_title(f'Segmentation Map\n({num_sources} sources)')
        axes[1].set_xlabel('X (pixels)')
        axes[1].set_ylabel('Y (pixels)')
        
        # Add colorbar but without showing individual IDs
        cbar = plt.colorbar(im, ax=axes[1])
        cbar.set_label('Source ID (color-coded)')
        
        plt.tight_layout()
        plt.show()
        
        return fig, axes
    
    def save_segmentation(self, output_file=None):
        """
        Save segmentation map to FITS file
        
        Parameters:
        -----------
        output_file : str, optional
            Output filename. If None, auto-generates from input filename
        """
        if self.segmentation_map is None:
            print("No segmentation map to save.")
            return
        
        if output_file is None:
            base_name = os.path.splitext(os.path.basename(self.fits_file))[0]
            script_dir = os.path.dirname(os.path.abspath(__file__))
            output_file = os.path.join(script_dir, f"{base_name}_segmentation.fits")
        
        hdu = fits.PrimaryHDU(self.segmentation_map, header=self.header)
        hdu.header['SEGTYPE'] = ('Source segmentation', 'Type of segmentation')
        hdu.header['NSOURCE'] = (np.max(self.segmentation_map), 'Number of sources')
        hdu.writeto(output_file, overwrite=True)
        
        print(f"\n✓ Segmentation map saved to: {output_file}")
        
        return output_file


# Example usage
if __name__ == "__main__":
    # Get file path
    script_dir = os.path.dirname(os.path.abspath(__file__))
    fits_file = os.path.join(script_dir, "mosaic.fits")
    
    # Check if file exists
    if not os.path.exists(fits_file):
        print(f"Error: Cannot find {fits_file}")
        exit(1)
    
    print("="*60)
    print("SIMPLE SOURCE SEGMENTATION TOOL")
    print("="*60)
    
    # Initialize
    tool = SimpleSourceSegmentation(fits_file)
    
    # Segment sources
    # You can adjust these parameters:
    # - sigma_thresh: lower = more sources detected (try 2.0-5.0)
    # - min_area: minimum size in pixels (try 3-10)
    segmentation_map, num_sources = tool.segment_sources(
        sigma_thresh=3.0,  # Detection threshold (3σ)
        min_area=5         # Minimum 5 pixels per source
    )
    
    # Save segmentation map
    tool.save_segmentation()
    
    # Visualize with contours
    print("\nOpening visualization...")
    print("- Left: Original image with RED contours around each source")
    print("- Right: Segmentation map (each source has different color)")
    print("\nClose the window to end the program.")
    
    tool.visualize(
        show_contours=True,
        contour_color='red',      # Color of contour lines
        contour_linewidth=1.5     # Thickness of contour lines
    )
    
    print("\n" + "="*60)
    print("DONE!")
    print("="*60)
