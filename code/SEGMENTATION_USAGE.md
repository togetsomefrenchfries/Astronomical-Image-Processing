# 基于分割的掩膜优化工具使用说明

## 功能概述

这个工具通过光源分割来优化掩膜，主要思路是：
1. **光源分割**：将图像中所有亮源分割成独立的区域
2. **交叉检测**：检查每个分割区域是否与已有掩膜重叠
3. **区域扩展**：如果分割区域与掩膜有任何重叠，则掩膜整个分割区域

这样可以确保异常像素周围的整个光源区域都被掩膜，避免遗漏。

## 算法流程

### 第一步：光源检测与分割
使用先进的光源检测算法：
- **阈值检测**：3σ 以上的像素作为候选
- **形态学清理**：去除孤立像素和噪声
- **连通分量标记**：将连接的像素标记为一个光源
- **去混叠（Deblending）**：
  - 检测多峰光源
  - 使用高斯拟合判断是否需要分离
  - 将重叠光源分割成独立组件

### 第二步：掩膜扩展
- 加载之前创建的掩膜（如 `Smart_Elongation3_Peak40k_binary.fits`）
- 对每个分割区域：
  - 检查是否与已有掩膜重叠
  - 如果重叠像素数 >= 阈值，则掩膜整个区域
  - 否则保留该区域

## 使用方法

### 运行脚本
```bash
python mask_segmentation.py
```

### 前置条件
需要先运行 `mask.py` 生成初始掩膜文件：
- `mosaic_masked_Smart_Elongation3_Peak40k_binary.fits`

## 参数说明

### 光源分割参数
```python
tool.segment_sources(
    sigma_thresh=3.0,  # 检测阈值（σ单位）
    min_area=5,        # 最小光源面积（像素）
    deblend=True       # 是否去混叠重叠光源
)
```

**参数调整建议**：
- `sigma_thresh`：
  - 降低（如 2.0）→ 检测更多暗弱源
  - 提高（如 5.0）→ 只检测明亮源
- `min_area`：
  - 降低（如 3）→ 保留更小的源
  - 提高（如 10）→ 过滤小源，只保留大源

### 掩膜扩展参数
```python
tool.create_segment_expanded_mask(
    overlap_threshold=1  # 最小重叠像素数
)
```

**参数含义**：
- `overlap_threshold=1`：任意1个像素重叠就掩膜整个分割区域
- `overlap_threshold=5`：至少5个像素重叠才掩膜

## 输出文件

### 1. 分割图 (Segmentation Map)
- **文件名**：`mosaic_segmented_map.fits`
- **内容**：整数数组，每个光源有唯一的标签ID
- **用途**：查看每个光源的边界和分布

### 2. 扩展掩膜
- **文件名**：`mosaic_segmented_Segment_Expanded_Mask.fits`
- **内容**：掩膜后的图像（掩膜区域 = NaN）

### 3. 二进制掩膜
- **文件名**：`mosaic_segmented_Segment_Expanded_Mask_binary.fits`
- **内容**：0/1 数组（1=掩膜，0=保留）

## 可视化功能

### 1. 分割地图可视化
显示两个面板：
- **左侧**：原始图像（ZScale 拉伸）
- **右侧**：分割地图（彩色，每个光源不同颜色）

### 2. 交互式掩膜对比
- 🔴 **红色**：原始智能掩膜
- 🔵 **蓝色**：分割扩展掩膜
- 可以同时勾选查看差异

## 统计输出

程序会输出详细统计信息：

```
Detected 150 connected components.
After deblending: 180 sources
Segments checked: 180
Segments masked (overlap >= 1): 25
Segments kept: 155
Total pixels masked: 85420 (0.72%)

Masked segments (top 10 by overlap):
  Segment 45: 1523 overlapping pixels, 2340 total pixels
  Segment 78: 892 overlapping pixels, 1567 total pixels
  ...

COMPARISON STATISTICS
Original mask: 80294 pixels
Expanded mask: 85420 pixels
Additional pixels masked: 5126 (6.4% increase)
```

## 算法优势

### 相比简单膨胀的优势
1. **智能边界**：遵循光源的实际形状，而非圆形膨胀
2. **避免过度掩膜**：只扩展到光源边界，不影响邻近天体
3. **物理意义**：掩膜完整的光源单元，而非任意区域

### 适用场景
- ✅ 异常像素周围有完整光源需要移除
- ✅ 宇宙线击中了星体中心
- ✅ 卫星轨迹穿过了星系
- ✅ 需要精确控制掩膜范围

## 工作流程示例

### 完整工作流
```bash
# 步骤 1: 创建初始智能掩膜
python mask.py

# 步骤 2: 基于分割扩展掩膜
python mask_segmentation.py

# 步骤 3: 检查结果并选择最佳掩膜
# 可能的选择：
# - mosaic_masked_Smart_Elongation3_Peak40k_binary.fits  (原始)
# - mosaic_segmented_Segment_Expanded_Mask_binary.fits   (扩展)
```

## 调试技巧

### 检查分割质量
如果分割过于细碎或过于粗糙：
- 调整 `sigma_thresh`
- 调整 `min_area`
- 检查 `deblend=True/False` 的影响

### 检查扩展效果
在交互可视化中：
1. 先勾选红色（原始掩膜）
2. 再勾选蓝色（扩展掩膜）
3. 蓝色比红色多的部分 = 新增掩膜区域
4. 检查这些区域是否合理

### 常见问题
**Q: 扩展掩膜增加太多像素？**
A: 提高 `overlap_threshold` 或调整分割参数使光源更分散

**Q: 有些异常区域没被完全覆盖？**
A: 降低 `overlap_threshold` 到 1，或检查原始掩膜是否遗漏

**Q: 去混叠太慢？**
A: 设置 `deblend=False` 跳过去混叠步骤

## 高级用法

### 自定义工作流
```python
from mask_segmentation import SegmentationMaskTool

# 初始化
tool = SegmentationMaskTool("mosaic.fits", "existing_mask.fits")

# 分割光源（自定义参数）
tool.segment_sources(sigma_thresh=2.5, min_area=10, deblend=True)

# 创建多个扩展掩膜
tool.create_segment_expanded_mask(overlap_threshold=1)
tool.create_segment_expanded_mask(overlap_threshold=5)

# 保存所有掩膜
tool.save_mask(mask_idx=0, output_prefix="expand_thresh1")
tool.save_mask(mask_idx=1, output_prefix="expand_thresh5")

# 可视化对比
tool.visualize_interactive()
```

## 注意事项

1. **内存使用**：分割和去混叠可能消耗较多内存
2. **运行时间**：去混叠步骤可能较慢（几分钟）
3. **依赖**：需要安装 `astropy` 的完整版本（包括 modeling）
4. **文件路径**：确保原始掩膜文件在同一目录

## 与 mask.py 的关系

| 特性 | mask.py | mask_segmentation.py |
|------|---------|---------------------|
| 检测方式 | 阈值 + 形状 | 光源分割 |
| 掩膜粒度 | 像素级 | 光源级 |
| 适用场景 | 初步筛选 | 精细化扩展 |
| 运行顺序 | 第一步 | 第二步 |
| 输出 | 初始掩膜 | 扩展掩膜 |
