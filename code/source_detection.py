import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from astropy.io import fits
from astropy.visualization import ZScaleInterval
from scipy import ndimage
from skimage import measure
import os

class SourceDetector:
    def __init__(self, fits_file, threshold=3800):
        """
        发光区域检测器
        
        Parameters:
        -----------
        fits_file : str
            FITS文件路径
        threshold : float
            检测阈值，像素值大于此值的点被认为是发光区域
        """
        self.fits_file = fits_file
        self.threshold = threshold
        self.data = None
        self.binary_mask = None
        self.labeled_image = None
        self.num_sources = 0
        self.source_info = []
        
        # 读取FITS文件
        print(f"Loading FITS file: {fits_file}")
        with fits.open(fits_file) as hdul:
            self.data = hdul[0].data
            self.header = hdul[0].header
        
        print(f"Image shape: {self.data.shape}")
        print(f"Data range: [{np.min(self.data):.2f}, {np.max(self.data):.2f}]")
        
        # ZScale归一化用于显示
        self.zscale = ZScaleInterval()
        self.vmin, self.vmax = self.zscale.get_limits(self.data)
    
    def crop_to_center(self):
        """裁剪到中心1/9区域（节省计算时间）"""
        h, w = self.data.shape
        # 计算中心1/9区域的边界
        y_center, x_center = h // 2, w // 2
        y_size, x_size = h // 3, w // 3
        
        y_start = y_center - y_size // 2
        y_end = y_center + y_size // 2
        x_start = x_center - x_size // 2
        x_end = x_center + x_size // 2
        
        # 裁剪数据
        self.data = self.data[y_start:y_end, x_start:x_end]
        
        # 重新计算ZScale
        self.vmin, self.vmax = self.zscale.get_limits(self.data)
        
        print(f"Cropped to center region: {self.data.shape}")
        print(f"Region: [{x_start}:{x_end}, {y_start}:{y_end}]")
    
    def detect_sources(self):
        """检测发光区域"""
        print(f"\n{'='*60}")
        print(f"Detecting sources with threshold > {self.threshold}")
        print(f"{'='*60}")
        
        # 步骤1：创建二值掩膜（像素值 > threshold 的为True）
        self.binary_mask = self.data > self.threshold
        num_bright_pixels = np.sum(self.binary_mask)
        print(f"\nStep 1: Binary mask created")
        print(f"  Bright pixels (>{self.threshold}): {num_bright_pixels}")
        print(f"  Percentage: {100 * num_bright_pixels / self.data.size:.3f}%")
        
        # 步骤2：连通域标记
        # structure定义连通性：8-连通（包括对角线）
        structure = np.ones((3, 3), dtype=int)  # 8-connected
        self.labeled_image, self.num_sources = ndimage.label(self.binary_mask, structure=structure)
        
        print(f"\nStep 2: Connected components labeling")
        print(f"  Number of detected sources: {self.num_sources}")
        
        # 步骤3：分析每个发光物体
        print(f"\nStep 3: Analyzing each source...")
        self.source_info = []
        
        for source_id in range(1, self.num_sources + 1):
            # 获取当前源的掩膜
            source_mask = self.labeled_image == source_id
            
            # 计算属性
            pixels = np.sum(source_mask)
            coords = np.where(source_mask)
            y_coords, x_coords = coords[0], coords[1]
            
            # 边界框
            y_min, y_max = y_coords.min(), y_coords.max()
            x_min, x_max = x_coords.min(), x_coords.max()
            
            # 中心位置（质心）
            center_y = np.mean(y_coords)
            center_x = np.mean(x_coords)
            
            # 像素值统计
            source_values = self.data[source_mask]
            flux_sum = np.sum(source_values)
            flux_max = np.max(source_values)
            flux_mean = np.mean(source_values)
            
            info = {
                'id': source_id,
                'num_pixels': pixels,
                'center': (center_x, center_y),
                'bbox': (x_min, y_min, x_max, y_max),
                'flux_sum': flux_sum,
                'flux_max': flux_max,
                'flux_mean': flux_mean
            }
            self.source_info.append(info)
        
        # 按总流量排序（最亮的在前）
        self.source_info.sort(key=lambda x: x['flux_sum'], reverse=True)
        
        # 打印前10个最亮的源
        print(f"\nTop 10 brightest sources:")
        print(f"{'ID':<5} {'Pixels':<8} {'Center (x,y)':<20} {'Max Flux':<12} {'Total Flux':<12}")
        print(f"{'-'*70}")
        for i, info in enumerate(self.source_info[:10]):
            print(f"{info['id']:<5} {info['num_pixels']:<8} "
                  f"({info['center'][0]:.1f}, {info['center'][1]:.1f}){'':<6} "
                  f"{info['flux_max']:<12.1f} {info['flux_sum']:<12.1f}")
        
        if self.num_sources > 10:
            print(f"... and {self.num_sources - 10} more sources")
        
        return self.num_sources
    
    def visualize(self):
        """可视化检测结果：原始图像（ZScale + Linear）+ 发光源轮廓"""
        if self.labeled_image is None:
            print("Error: Please run detect_sources() first!")
            return
        
        # 创建图形
        fig, ax = plt.subplots(figsize=(14, 10))
        
        # 显示原始图像 (ZScale + Linear)
        im = ax.imshow(self.data, cmap='gray', origin='lower', 
                      vmin=self.vmin, vmax=self.vmax, interpolation='nearest')
        ax.set_title(f'Detected Sources (threshold > {self.threshold}, {self.num_sources} sources)', 
                    fontsize=14, fontweight='bold')
        ax.set_xlabel('X (pixels)', fontsize=12)
        ax.set_ylabel('Y (pixels)', fontsize=12)
        
        # 添加colorbar
        cbar = plt.colorbar(im, ax=ax, label='Pixel Value')
        
        # 绘制每个发光源的轮廓（使用不同颜色）
        print(f"\nDrawing contours for {self.num_sources} sources with spectrum colors...")
        
        # 使用colormap为每个源分配不同颜色
        import matplotlib.cm as cm
        colormap = cm.get_cmap('hsv')  # 使用HSV色谱（彩虹色）
        
        for source_id in range(1, self.num_sources + 1):
            # 获取当前源的掩膜
            source_mask = (self.labeled_image == source_id).astype(np.uint8)
            
            # 使用skimage的find_contours提取平滑轮廓
            # 在0.5的level上找轮廓（二值图像的边界）
            contours = measure.find_contours(source_mask, level=0.5)
            
            # 为当前源分配颜色（根据ID循环分配）
            color = colormap(source_id / self.num_sources)
            
            # 绘制所有轮廓（一个源可能有多个轮廓，如果有孔洞）
            for contour in contours:
                # contour是(row, col)格式，需要转换为(x, y)
                # row对应y，col对应x
                ax.plot(contour[:, 1], contour[:, 0], color=color, linewidth=1.2, alpha=0.9)
        
        # 添加信息文本
        info_text = (f"Total sources: {self.num_sources}\n"
                    f"Detection threshold: {self.threshold}\n"
                    f"Image size: {self.data.shape[1]} x {self.data.shape[0]}")
        ax.text(0.02, 0.98, info_text, transform=ax.transAxes,
               fontsize=10, verticalalignment='top',
               bbox=dict(boxstyle='round', facecolor='white', alpha=0.8))
        
        plt.tight_layout()
        
        # 保存图像
        output_file = os.path.splitext(self.fits_file)[0] + f'_sources_contours_t{self.threshold}.png'
        plt.savefig(output_file, dpi=150, bbox_inches='tight')
        print(f"\n✓ Visualization saved: {output_file}")
        
        plt.show()
    
    def save_source_catalog(self):
        """保存源目录到文本文件"""
        if not self.source_info:
            print("Error: No sources detected!")
            return
        
        output_file = os.path.splitext(self.fits_file)[0] + f'_catalog_t{self.threshold}.txt'
        
        with open(output_file, 'w') as f:
            f.write(f"# Source Catalog\n")
            f.write(f"# FITS file: {os.path.basename(self.fits_file)}\n")
            f.write(f"# Threshold: {self.threshold}\n")
            f.write(f"# Number of sources: {self.num_sources}\n")
            f.write(f"#\n")
            f.write(f"{'ID':<6} {'X_center':<12} {'Y_center':<12} {'Pixels':<10} "
                   f"{'X_min':<8} {'Y_min':<8} {'X_max':<8} {'Y_max':<8} "
                   f"{'Flux_max':<12} {'Flux_mean':<12} {'Flux_total':<12}\n")
            f.write(f"{'#' + '-'*120}\n")
            
            for info in self.source_info:
                cx, cy = info['center']
                x_min, y_min, x_max, y_max = info['bbox']
                f.write(f"{info['id']:<6} {cx:<12.2f} {cy:<12.2f} {info['num_pixels']:<10} "
                       f"{x_min:<8} {y_min:<8} {x_max:<8} {y_max:<8} "
                       f"{info['flux_max']:<12.1f} {info['flux_mean']:<12.1f} {info['flux_sum']:<12.1f}\n")
        
        print(f"✓ Source catalog saved: {output_file}")


def main():
    # 获取FITS文件路径
    script_dir = os.path.dirname(os.path.abspath(__file__))
    project_root = os.path.dirname(script_dir)
    fits_file = os.path.join(project_root, 'Fits_Data', 'mosaic.fits')
    
    if not os.path.exists(fits_file):
        print(f"Error: FITS file not found at {fits_file}")
        return
    
    # 询问用户选择处理区域
    print("\n" + "="*60)
    print("Source Detection Tool")
    print("="*60)
    print("\nSelect processing region:")
    print("  1. Full image (slower, complete results)")
    print("  2. Center 1/9 region (faster, for testing)")
    print("="*60)
    
    while True:
        choice = input("\nEnter your choice (1 or 2): ").strip()
        if choice in ['1', '2']:
            break
        print("Invalid input. Please enter 1 or 2.")
    
    # 创建检测器
    threshold = 3660  # 可以修改这个阈值
    detector = SourceDetector(fits_file, threshold=threshold)
    
    # 根据选择处理
    if choice == '2':
        print("\n>>> Processing center 1/9 region...")
        detector.crop_to_center()
    else:
        print("\n>>> Processing full image...")
    
    # 检测发光源
    num_sources = detector.detect_sources()
    
    # 可视化
    detector.visualize()
    
    # 保存源目录
    detector.save_source_catalog()
    
    print(f"\n{'='*60}")
    print(f"Detection complete!")
    print(f"Total sources detected: {num_sources}")
    print(f"{'='*60}\n")


if __name__ == '__main__':
    main()
