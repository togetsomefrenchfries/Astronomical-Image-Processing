import numpy as np
import matplotlib.pyplot as plt
from astropy.io import fits
from astropy.visualization import ZScaleInterval
from scipy import ndimage
from skimage import measure
import os

class SmartMaskCombiner:
    """
    结合Source Detection和Mask的智能掩膜工具
    
    工作流程：
    1. 使用source_detection检测所有发光源
    2. 读取mask.py生成的binary mask（标记了cosmic rays等artifacts）
    3. 找出哪些发光源包含mask标记的像素
    4. 将这些源的整个区域作为最终mask
    """
    
    def __init__(self, fits_file, binary_mask_file, threshold=3800):
        """
        初始化
        
        Parameters:
        -----------
        fits_file : str
            原始FITS文件路径
        binary_mask_file : str
            mask.py生成的二值mask文件路径
        threshold : float
            源检测阈值
        """
        self.fits_file = fits_file
        self.binary_mask_file = binary_mask_file
        self.threshold = threshold
        
        # 读取原始图像
        print(f"Loading FITS file: {fits_file}")
        with fits.open(fits_file) as hdul:
            self.data = hdul[0].data
            self.header = hdul[0].header
        
        print(f"Image shape: {self.data.shape}")
        print(f"Data range: [{np.min(self.data):.2f}, {np.max(self.data):.2f}]")
        
        # 读取binary mask
        print(f"\nLoading binary mask: {binary_mask_file}")
        with fits.open(binary_mask_file) as hdul:
            self.input_mask = hdul[0].data.astype(bool)
        
        n_masked = np.sum(self.input_mask)
        print(f"Input mask pixels: {n_masked} ({100*n_masked/self.input_mask.size:.3f}%)")
        
        # ZScale归一化
        self.zscale = ZScaleInterval()
        self.vmin, self.vmax = self.zscale.get_limits(self.data)
        
        # 检测结果
        self.labeled_sources = None
        self.num_sources = 0
        self.source_info = []
        self.final_mask = None
        self.masked_sources = []
    
    def detect_sources(self):
        """检测所有发光源"""
        print(f"\n{'='*60}")
        print(f"Step 1: Detecting sources with threshold > {self.threshold}")
        print(f"{'='*60}")
        
        # 创建二值掩膜
        binary_mask = self.data > self.threshold
        num_bright_pixels = np.sum(binary_mask)
        print(f"  Bright pixels (>{self.threshold}): {num_bright_pixels}")
        print(f"  Percentage: {100 * num_bright_pixels / self.data.size:.3f}%")
        
        # 连通域标记
        structure = np.ones((3, 3), dtype=int)  # 8-connected
        self.labeled_sources, self.num_sources = ndimage.label(binary_mask, structure=structure)
        
        print(f"  Number of detected sources: {self.num_sources}")
        
        return self.num_sources
    
    def filter_sources_by_mask(self):
        """过滤源：只保留包含input_mask标记像素的源"""
        print(f"\n{'='*60}")
        print(f"Step 2: Filtering sources by mask overlap")
        print(f"{'='*60}")
        
        self.final_mask = np.zeros_like(self.data, dtype=bool)
        self.masked_sources = []
        
        for source_id in range(1, self.num_sources + 1):
            # 获取当前源的区域
            source_mask = (self.labeled_sources == source_id)
            
            # 检查是否与input_mask有重叠
            overlap = source_mask & self.input_mask
            has_overlap = np.any(overlap)
            
            if has_overlap:
                # 如果有重叠，将整个源区域添加到final_mask
                self.final_mask |= source_mask
                
                # 统计信息
                num_overlap_pixels = np.sum(overlap)
                num_source_pixels = np.sum(source_mask)
                overlap_percentage = 100 * num_overlap_pixels / num_source_pixels
                
                # 获取源的属性
                coords = np.where(source_mask)
                y_coords, x_coords = coords[0], coords[1]
                center_x = np.mean(x_coords)
                center_y = np.mean(y_coords)
                
                source_values = self.data[source_mask]
                flux_max = np.max(source_values)
                flux_sum = np.sum(source_values)
                
                info = {
                    'id': source_id,
                    'num_pixels': num_source_pixels,
                    'overlap_pixels': num_overlap_pixels,
                    'overlap_percentage': overlap_percentage,
                    'center': (center_x, center_y),
                    'flux_max': flux_max,
                    'flux_sum': flux_sum
                }
                self.masked_sources.append(info)
        
        n_masked_sources = len(self.masked_sources)
        n_total_masked_pixels = np.sum(self.final_mask)
        
        print(f"\nFiltering results:")
        print(f"  Total sources detected: {self.num_sources}")
        print(f"  Sources with mask overlap: {n_masked_sources} ({100*n_masked_sources/self.num_sources:.1f}%)")
        print(f"  Sources filtered out: {self.num_sources - n_masked_sources}")
        print(f"  Final masked pixels: {n_total_masked_pixels} ({100*n_total_masked_pixels/self.final_mask.size:.3f}%)")
        print(f"  Expansion ratio: {n_total_masked_pixels/np.sum(self.input_mask):.2f}x")
        
        # 打印前10个被mask的源
        self.masked_sources.sort(key=lambda x: x['flux_sum'], reverse=True)
        print(f"\nTop 10 masked sources (by flux):")
        print(f"{'ID':<5} {'Pixels':<8} {'Overlap%':<10} {'Center (x,y)':<20} {'Max Flux':<12}")
        print(f"{'-'*70}")
        for i, info in enumerate(self.masked_sources[:10]):
            print(f"{info['id']:<5} {info['num_pixels']:<8} {info['overlap_percentage']:<10.1f} "
                  f"({info['center'][0]:.1f}, {info['center'][1]:.1f}){'':<6} {info['flux_max']:<12.1f}")
        
        if n_masked_sources > 10:
            print(f"... and {n_masked_sources - 10} more masked sources")
        
        return n_masked_sources
    
    def visualize(self, mode='full'):
        """
        可视化对比结果
        
        Parameters:
        -----------
        mode : str
            'full' - 4张图完整对比（慢）
            'simple' - 只显示final mask（快）
        """
        if self.final_mask is None:
            print("Error: Please run filter_sources_by_mask() first!")
            return
        
        if mode == 'simple':
            # 简单模式：只显示final mask
            fig, ax = plt.subplots(1, 1, figsize=(12, 10))
            
            # 显示原始图像 + 最终mask轮廓（红色）
            im = ax.imshow(self.data, cmap='gray', origin='lower',
                          vmin=self.vmin, vmax=self.vmax, interpolation='nearest')
            ax.set_title(f'Final Mask (Smart Combined)\n({len(self.masked_sources)} sources masked, threshold={self.threshold})', 
                        fontsize=14, fontweight='bold')
            ax.set_xlabel('X (pixels)', fontsize=12)
            ax.set_ylabel('Y (pixels)', fontsize=12)
            
            # 绘制final mask的轮廓（红色）
            contours_final = measure.find_contours(self.final_mask.astype(np.uint8), level=0.5)
            for contour in contours_final:
                ax.plot(contour[:, 1], contour[:, 0], 'red', linewidth=1.5, alpha=0.9)
            
            plt.colorbar(im, ax=ax, label='Pixel Value')
            
            # 添加信息文本
            info_text = (f"Masked sources: {len(self.masked_sources)}\n"
                        f"Masked pixels: {np.sum(self.final_mask)} ({100*np.sum(self.final_mask)/self.final_mask.size:.3f}%)\n"
                        f"Detection threshold: {self.threshold}")
            ax.text(0.02, 0.98, info_text, transform=ax.transAxes,
                   fontsize=11, verticalalignment='top',
                   bbox=dict(boxstyle='round', facecolor='white', alpha=0.85))
            
            plt.tight_layout()
            
            # 保存图像
            output_file = os.path.splitext(self.fits_file)[0] + f'_smart_combined_final_t{self.threshold}.png'
            plt.savefig(output_file, dpi=150, bbox_inches='tight')
            print(f"\n✓ Visualization saved: {output_file}")
            
            plt.show()
            return
        
        # 完整模式：创建2x2子图
        fig, axes = plt.subplots(2, 2, figsize=(18, 16))
        
        # 图1: 原始图像 + input mask轮廓（黄色）
        ax1 = axes[0, 0]
        im1 = ax1.imshow(self.data, cmap='gray', origin='lower',
                        vmin=self.vmin, vmax=self.vmax, interpolation='nearest')
        ax1.set_title(f'Original Image + Input Mask Contours\n(mask.py output)', 
                     fontsize=12, fontweight='bold')
        
        # 绘制input mask的轮廓（黄色）
        contours_input = measure.find_contours(self.input_mask.astype(np.uint8), level=0.5)
        for contour in contours_input:
            ax1.plot(contour[:, 1], contour[:, 0], 'yellow', linewidth=1, alpha=0.8)
        
        plt.colorbar(im1, ax=ax1, label='Pixel Value')
        
        # 图2: 原始图像 + 所有检测到的源轮廓（彩色）
        ax2 = axes[0, 1]
        im2 = ax2.imshow(self.data, cmap='gray', origin='lower',
                        vmin=self.vmin, vmax=self.vmax, interpolation='nearest')
        ax2.set_title(f'All Detected Sources\n({self.num_sources} sources)', 
                     fontsize=12, fontweight='bold')
        
        # 绘制所有源的轮廓（彩色）
        colormap = plt.get_cmap('hsv')
        for source_id in range(1, self.num_sources + 1):
            source_mask = (self.labeled_sources == source_id).astype(np.uint8)
            contours = measure.find_contours(source_mask, level=0.5)
            color = colormap(source_id / self.num_sources)
            for contour in contours:
                ax2.plot(contour[:, 1], contour[:, 0], color=color, linewidth=0.8, alpha=0.7)
        
        plt.colorbar(im2, ax=ax2, label='Pixel Value')
        
        # 图3: 原始图像 + 最终mask轮廓（红色）
        ax3 = axes[1, 0]
        im3 = ax3.imshow(self.data, cmap='gray', origin='lower',
                        vmin=self.vmin, vmax=self.vmax, interpolation='nearest')
        ax3.set_title(f'Final Mask (Smart Combined)\n({len(self.masked_sources)} sources masked)', 
                     fontsize=12, fontweight='bold')
        
        # 绘制final mask的轮廓（红色）
        contours_final = measure.find_contours(self.final_mask.astype(np.uint8), level=0.5)
        for contour in contours_final:
            ax3.plot(contour[:, 1], contour[:, 0], 'red', linewidth=1.2, alpha=0.9)
        
        plt.colorbar(im3, ax=ax3, label='Pixel Value')
        
        # 图4: 对比图 - Input mask (黄) vs Final mask (红)
        ax4 = axes[1, 1]
        im4 = ax4.imshow(self.data, cmap='gray', origin='lower',
                        vmin=self.vmin, vmax=self.vmax, interpolation='nearest')
        ax4.set_title('Comparison: Input (Yellow) vs Final (Red)', 
                     fontsize=12, fontweight='bold')
        
        # 绘制input mask（黄色）
        for contour in contours_input:
            ax4.plot(contour[:, 1], contour[:, 0], 'yellow', linewidth=1, alpha=0.7, label='Input mask')
        
        # 绘制final mask（红色）
        for contour in contours_final:
            ax4.plot(contour[:, 1], contour[:, 0], 'red', linewidth=1.2, alpha=0.9, label='Final mask')
        
        # 只显示一次图例
        handles, labels = ax4.get_legend_handles_labels()
        by_label = dict(zip(labels, handles))
        ax4.legend(by_label.values(), by_label.keys(), loc='upper right')
        
        plt.colorbar(im4, ax=ax4, label='Pixel Value')
        
        plt.tight_layout()
        
        # 保存图像
        output_file = os.path.splitext(self.fits_file)[0] + f'_smart_combined_mask_t{self.threshold}.png'
        plt.savefig(output_file, dpi=150, bbox_inches='tight')
        print(f"\n✓ Visualization saved: {output_file}")
        
        plt.show()
    
    def save_mask(self):
        """保存最终mask"""
        if self.final_mask is None:
            print("Error: No mask to save!")
            return
        
        base_name = os.path.splitext(self.fits_file)[0]
        
        # 保存带有mask的图像（masked pixels设为NaN）
        masked_data = self.data.astype(np.float64)
        masked_data[self.final_mask] = np.nan
        
        masked_image_file = f"{base_name}_smart_combined_masked.fits"
        hdu_masked = fits.PrimaryHDU(masked_data, header=self.header)
        hdu_masked.header['MASKTYPE'] = ('Smart_Combined', 'Source detection + mask.py filter')
        hdu_masked.header['NPIXMASK'] = (np.sum(self.final_mask), 'Number of masked pixels')
        hdu_masked.header['NSOURCE'] = (len(self.masked_sources), 'Number of masked sources')
        hdu_masked.header['INPUTMSK'] = (os.path.basename(self.binary_mask_file), 'Input mask file')
        hdu_masked.writeto(masked_image_file, overwrite=True)
        print(f"✓ Masked image saved: {masked_image_file}")
        
        # 保存二值mask
        binary_mask_file = f"{base_name}_smart_combined_mask_binary.fits"
        hdu_binary = fits.PrimaryHDU(self.final_mask.astype(np.uint8), header=self.header)
        hdu_binary.header['MASKTYPE'] = ('Smart_Combined', 'Source detection + mask.py filter')
        hdu_binary.header['BUNIT'] = ('Boolean', 'Mask values: 1=masked, 0=not masked')
        hdu_binary.writeto(binary_mask_file, overwrite=True)
        print(f"✓ Binary mask saved: {binary_mask_file}")
        
        # 保存源目录
        catalog_file = f"{base_name}_smart_combined_catalog.txt"
        with open(catalog_file, 'w') as f:
            f.write(f"# Smart Combined Mask - Source Catalog\n")
            f.write(f"# Original FITS: {os.path.basename(self.fits_file)}\n")
            f.write(f"# Input mask: {os.path.basename(self.binary_mask_file)}\n")
            f.write(f"# Detection threshold: {self.threshold}\n")
            f.write(f"# Number of masked sources: {len(self.masked_sources)}\n")
            f.write(f"#\n")
            f.write(f"{'ID':<6} {'X_center':<12} {'Y_center':<12} {'Pixels':<10} "
                   f"{'Overlap_px':<12} {'Overlap_%':<10} {'Flux_max':<12} {'Flux_total':<12}\n")
            f.write(f"{'#' + '-'*100}\n")
            
            for info in self.masked_sources:
                cx, cy = info['center']
                f.write(f"{info['id']:<6} {cx:<12.2f} {cy:<12.2f} {info['num_pixels']:<10} "
                       f"{info['overlap_pixels']:<12} {info['overlap_percentage']:<10.1f} "
                       f"{info['flux_max']:<12.1f} {info['flux_sum']:<12.1f}\n")
        
        print(f"✓ Source catalog saved: {catalog_file}")


def main():
    # 获取文件路径
    script_dir = os.path.dirname(os.path.abspath(__file__))
    project_root = os.path.dirname(script_dir)
    
    fits_file = os.path.join(project_root, 'Fits_Data', 'mosaic.fits')
    binary_mask_file = os.path.join(project_root, 'Fits_Data', 
                                     'mosaic_masked_Smart_Elongation3_Peak40k_binary.fits')
    
    # 检查文件是否存在
    if not os.path.exists(fits_file):
        print(f"Error: FITS file not found at {fits_file}")
        return
    
    if not os.path.exists(binary_mask_file):
        print(f"Error: Binary mask file not found at {binary_mask_file}")
        print(f"Please run mask.py first to generate the binary mask.")
        return
    
    print("\n" + "="*60)
    print("Smart Mask Combiner")
    print("="*60)
    print("\nThis tool combines:")
    print("  1. Source detection (finds all bright sources)")
    print("  2. mask.py output (identifies artifacts/cosmic rays)")
    print("  → Result: Only mask sources that contain artifacts")
    print("="*60)
    
    # 询问是否需要可视化
    print("\nVisualization options:")
    print("  1. Skip visualization (fastest - only save mask files)")
    print("  2. Simple visualization (fast - only final mask, 1 figure)")
    print("  3. Full visualization (slowest - 4-panel comparison)")
    print("="*60)
    
    while True:
        viz_choice = input("\nEnter your choice (1, 2, or 3): ").strip()
        if viz_choice in ['1', '2', '3']:
            break
        print("Invalid input. Please enter 1, 2, or 3.")
    
    # 创建工具
    threshold = 3500  # 可以修改
    combiner = SmartMaskCombiner(fits_file, binary_mask_file, threshold=threshold)
    
    # 步骤1：检测所有源
    combiner.detect_sources()
    
    # 步骤2：过滤源（只保留包含mask的源）
    combiner.filter_sources_by_mask()
    
    # 步骤3：保存结果（快速）
    combiner.save_mask()
    
    # 步骤4：可视化（可选）
    if viz_choice == '1':
        print("\n✓ Skipping visualization for faster execution")
    elif viz_choice == '2':
        print("\nGenerating simple visualization (final mask only)...")
        combiner.visualize(mode='simple')
    elif viz_choice == '3':
        print("\nGenerating full visualization (this may take a while for many sources)...")
        combiner.visualize(mode='full')
    
    print(f"\n{'='*60}")
    print(f"Smart masking complete!")
    print(f"{'='*60}\n")


if __name__ == '__main__':
    main()
