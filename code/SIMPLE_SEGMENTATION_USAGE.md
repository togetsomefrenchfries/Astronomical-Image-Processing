# 简单光源分割工具使用说明

## 文件说明
**文件名**: `source_segmentation_simple.py`

这是一个简化的独立工具，专门用于：
1. ✅ 将图像中的亮源分割成独立区域
2. ✅ 为每个光源绘制红色轮廓
3. ✅ 可视化分割结果

**特点**：
- 不需要现有掩膜
- 不做掩膜操作
- 纯粹的分割和可视化

---

## 快速使用

### 运行命令
```bash
python source_segmentation_simple.py
```

### 输出
程序会显示两个面板的可视化窗口：

**左侧面板**：原始图像 + 红色轮廓
- 灰度显示原始天文图像
- 每个检测到的光源用**红色轮廓**勾出边界
- 不显示 ID 编号

**右侧面板**：分割地图
- 彩色显示，每个光源不同颜色
- 背景为黑色（ID=0）
- 可以清楚看到有多少个光源

---

## 参数调整

在代码中找到这一段：

```python
segmentation_map, num_sources = tool.segment_sources(
    sigma_thresh=3.0,  # Detection threshold (3σ)
    min_area=5         # Minimum 5 pixels per source
)
```

### sigma_thresh（检测阈值）
- **默认值**: 3.0（3倍标准差）
- **降低** (如 2.0)：检测更多暗弱源
- **提高** (如 5.0)：只检测明亮源

**示例**：
```python
# 检测更多源（包括暗弱源）
tool.segment_sources(sigma_thresh=2.0, min_area=5)

# 只检测明亮源
tool.segment_sources(sigma_thresh=5.0, min_area=5)
```

### min_area（最小面积）
- **默认值**: 5 像素
- **降低** (如 3)：保留更小的源
- **提高** (如 10)：过滤小源

**示例**：
```python
# 保留小源
tool.segment_sources(sigma_thresh=3.0, min_area=3)

# 只保留大源
tool.segment_sources(sigma_thresh=3.0, min_area=10)
```

---

## 轮廓样式调整

在代码中找到：

```python
tool.visualize(
    show_contours=True,
    contour_color='red',      # Color of contour lines
    contour_linewidth=1.5     # Thickness of contour lines
)
```

### 修改轮廓颜色
```python
tool.visualize(contour_color='cyan')    # 青色
tool.visualize(contour_color='yellow')  # 黄色
tool.visualize(contour_color='green')   # 绿色
tool.visualize(contour_color='white')   # 白色
```

### 修改轮廓粗细
```python
tool.visualize(contour_linewidth=1.0)   # 细线
tool.visualize(contour_linewidth=2.5)   # 粗线
tool.visualize(contour_linewidth=0.8)   # 很细的线
```

### 不显示轮廓（仅显示分割地图）
```python
tool.visualize(show_contours=False)
```

---

## 输出文件

**文件名**: `mosaic_segmentation.fits`

这是一个 FITS 格式的分割地图：
- 背景像素 = 0
- 第一个光源 = 1
- 第二个光源 = 2
- ...以此类推

**用途**：
- 可以加载到其他程序中使用
- 用于后续的掩膜操作
- 分析每个光源的属性

---

## 典型输出示例

```
============================================================
SIMPLE SOURCE SEGMENTATION TOOL
============================================================
Image loaded: shape (4611, 2570)
Data range: [0.00, 65535.00]

============================================================
SEGMENTING LIGHT SOURCES
============================================================
Background: 245.32
Noise (sigma): 89.45
Threshold: 513.67 (3.0σ)
Filtering sources smaller than 5 pixels...
✓ Segmentation complete: 1523 sources detected

Extracting contours...
✓ Extracted 1523 contours from 1523 sources

✓ Segmentation map saved to: mosaic_segmentation.fits

Opening visualization...
- Left: Original image with RED contours around each source
- Right: Segmentation map (each source has different color)

Close the window to end the program.
```

---

## 与其他工具的对比

| 工具 | 功能 | 输出 | 用途 |
|------|------|------|------|
| `source_segmentation_simple.py` | **光源分割** | 分割地图 + 轮廓可视化 | 查看有多少光源 |
| `mask.py` | 掩膜创建 | 掩膜文件 | 标记异常像素 |
| `mask_segmentation.py` | 掩膜优化 | 扩展掩膜 | 基于分割扩展掩膜 |

---

## 使用场景

### 场景 1：探索性分析
**目的**：想知道图像中有多少个光源，分布如何

```bash
python source_segmentation_simple.py
# 查看可视化，调整参数直到满意
```

### 场景 2：验证检测参数
**目的**：测试不同的检测阈值效果

```python
# 修改代码中的 sigma_thresh
tool.segment_sources(sigma_thresh=2.0, min_area=5)  # 测试
```

运行多次，比较不同参数下检测到的光源数量。

### 场景 3：生成分割地图用于后续分析
**目的**：生成 FITS 格式的分割地图

```bash
python source_segmentation_simple.py
# 使用生成的 mosaic_segmentation.fits
```

---

## 常见问题

### Q: 检测到太多光源（包括噪声）
**A**: 提高 `sigma_thresh` 或 `min_area`
```python
tool.segment_sources(sigma_thresh=4.0, min_area=8)
```

### Q: 检测到的光源太少
**A**: 降低 `sigma_thresh` 或 `min_area`
```python
tool.segment_sources(sigma_thresh=2.5, min_area=3)
```

### Q: 轮廓线看不清楚
**A**: 修改颜色或加粗线条
```python
tool.visualize(contour_color='yellow', contour_linewidth=2.5)
```

### Q: 某些重叠的光源没有分开
**A**: 这个简化版本不做去混叠。如果需要分离重叠光源，使用完整版 `mask_segmentation.py`

---

## 高级用法

### 在 Python 脚本中使用

```python
from source_segmentation_simple import SimpleSourceSegmentation

# 初始化
tool = SimpleSourceSegmentation("your_image.fits")

# 分割
seg_map, n_sources = tool.segment_sources(sigma_thresh=3.0, min_area=5)

# 获取轮廓
contours = tool.extract_contours()

# 分析每个光源
for source_id in range(1, n_sources + 1):
    source_mask = (seg_map == source_id)
    source_pixels = tool.data[source_mask]
    
    # 计算统计量
    max_value = np.max(source_pixels)
    total_flux = np.sum(source_pixels)
    
    print(f"Source {source_id}: max={max_value:.1f}, flux={total_flux:.1f}")
```

### 批量处理多个文件

```python
import glob

fits_files = glob.glob("*.fits")

for fits_file in fits_files:
    print(f"Processing {fits_file}...")
    tool = SimpleSourceSegmentation(fits_file)
    tool.segment_sources(sigma_thresh=3.0, min_area=5)
    tool.save_segmentation()
    # 不显示可视化，只保存结果
```

---

## 技术细节

### 分割算法
1. **阈值化**: 像素值 > (背景 + N×σ)
2. **形态学清理**: 
   - 开运算（去除孤立点）
   - 闭运算（填补小孔）
3. **连通分量标记**: 8-连通（对角相邻也算连接）
4. **面积过滤**: 移除小于最小面积的区域

### 轮廓提取
使用 `skimage.measure.find_contours` 方法：
- 在二值化掩膜上找到 0.5 水平集
- 生成平滑的轮廓线
- 亚像素精度

---

## 依赖库

需要安装以下 Python 包：
```bash
pip install numpy scipy astropy matplotlib scikit-image
```

---

## 下一步

1. ✅ 运行 `source_segmentation_simple.py` 查看光源分布
2. ✅ 调整参数获得满意的分割结果
3. ✅ 保存分割地图 FITS 文件
4. ⭕ 如需掩膜操作，使用 `mask.py` 和 `mask_segmentation.py`
