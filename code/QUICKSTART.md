# 快速开始指南

## 两步掩膜工作流

### 第一步：创建初始智能掩膜
使用 `mask.py` 创建基于阈值、形状和峰值的智能掩膜。

```bash
python mask.py
```

**输出**：
- `mosaic_masked_Simple_Threshold_10k.fits` - 简单阈值掩膜
- `mosaic_masked_Smart_Elongation3_Peak40k.fits` - 智能掩膜
- 对应的 `_binary.fits` 文件

**特点**：
- ✅ 快速识别明显异常像素
- ✅ 基于伸长度过滤宇宙线
- ✅ 基于峰值过滤饱和像素

---

### 第二步：基于光源分割扩展掩膜（可选）
使用 `mask_segmentation.py` 将掩膜扩展到完整的光源区域。

```bash
python mask_segmentation.py
```

**输出**：
- `mosaic_segmented_map.fits` - 光源分割地图
- `mosaic_segmented_Segment_Expanded_Mask.fits` - 扩展掩膜
- 对应的 `_binary.fits` 文件

**特点**：
- ✅ 将掩膜扩展到完整光源边界
- ✅ 智能去混叠重叠光源
- ✅ 避免遗漏异常像素周围的区域

---

## 文件说明

### mask.py 的输出

| 文件名 | 描述 | 用途 |
|--------|------|------|
| `mosaic_masked_Simple_Threshold_10k.fits` | 简单阈值掩膜 | 查看所有 >10k 的像素 |
| `mosaic_masked_Simple_Threshold_10k_binary.fits` | 二进制掩膜 | 作为掩膜使用 |
| `mosaic_masked_Smart_Elongation3_Peak40k.fits` | 智能掩膜 | 推荐使用的初始掩膜 |
| `mosaic_masked_Smart_Elongation3_Peak40k_binary.fits` | 二进制掩膜 | 传递给 segmentation |

### mask_segmentation.py 的输出

| 文件名 | 描述 | 用途 |
|--------|------|------|
| `mosaic_segmented_map.fits` | 分割地图 | 查看光源分布 |
| `mosaic_segmented_Segment_Expanded_Mask.fits` | 扩展掩膜 | 最终推荐掩膜 |
| `mosaic_segmented_Segment_Expanded_Mask_binary.fits` | 二进制掩膜 | 最终掩膜文件 |

---

## 选择哪个掩膜？

### 保守策略（推荐用于精确测量）
使用 `mosaic_masked_Smart_Elongation3_Peak40k_binary.fits`
- 只掩膜明确的异常像素
- 保留更多天体信号
- 适合需要最大完整性的分析

### 激进策略（推荐用于安全性优先）
使用 `mosaic_segmented_Segment_Expanded_Mask_binary.fits`
- 掩膜完整的异常光源区域
- 避免任何残留异常像素
- 适合后续自动化流程

### 对比检查
运行两个脚本后，使用交互式可视化对比：
1. 在 `mask.py` 的可视化中对比简单 vs 智能掩膜
2. 在 `mask_segmentation.py` 的可视化中对比智能 vs 扩展掩膜
3. 根据你的需求选择最合适的掩膜

---

## 交互式可视化使用技巧

### mask.py 的可视化
- 🟡 **黄色/红色**：简单阈值（所有 >10k）
- 🔵 **蓝色**：智能掩膜（形状+峰值筛选）
- 🔵 **青色点**：每个掩膜区域的最大值点

**操作**：
1. 先勾选黄色查看所有候选
2. 再勾选蓝色查看筛选结果
3. 同时勾选对比差异

### mask_segmentation.py 的可视化
- 🔴 **红色**：原始智能掩膜
- 🔵 **蓝色**：分割扩展掩膜

**操作**：
1. 先勾选红色查看原始掩膜
2. 再勾选蓝色查看扩展后掩膜
3. 蓝色超出红色的部分 = 新增掩膜区域

---

## 常见工作流

### 场景 1：快速掩膜
只需要基本的异常像素移除：
```bash
python mask.py
# 使用：mosaic_masked_Smart_Elongation3_Peak40k_binary.fits
```

### 场景 2：完整掩膜
需要彻底移除异常源：
```bash
python mask.py
python mask_segmentation.py
# 使用：mosaic_segmented_Segment_Expanded_Mask_binary.fits
```

### 场景 3：对比分析
想要了解不同掩膜的影响：
```bash
python mask.py  # 运行并关闭可视化
python mask_segmentation.py  # 运行并对比
# 在可视化中同时勾选多个掩膜进行对比
```

---

## 参数调整

### 如果掩膜太少（遗漏异常像素）

**mask.py**：
```python
# 降低阈值
tool.create_threshold_mask(threshold=8000)  # 原来 10000

# 降低伸长度阈值
tool.create_smart_mask(elongation_threshold=2.5)  # 原来 3.0

# 降低峰值阈值
tool.create_smart_mask(peak_threshold=30000)  # 原来 40000
```

**mask_segmentation.py**：
```python
# 降低检测阈值
tool.segment_sources(sigma_thresh=2.0)  # 原来 3.0

# 降低最小面积
tool.segment_sources(min_area=3)  # 原来 5
```

### 如果掩膜太多（误杀天体信号）

**mask.py**：
```python
# 提高阈值
tool.create_threshold_mask(threshold=15000)

# 提高伸长度阈值
tool.create_smart_mask(elongation_threshold=4.0)

# 提高峰值阈值
tool.create_smart_mask(peak_threshold=50000)
```

**mask_segmentation.py**：
```python
# 提高检测阈值
tool.segment_sources(sigma_thresh=5.0)

# 提高最小面积
tool.segment_sources(min_area=10)

# 提高重叠阈值
tool.create_segment_expanded_mask(overlap_threshold=5)
```

---

## 输出示例

### mask.py 输出
```
ALGORITHM 1: Simple Threshold
Mask created: Simple_Threshold_10k
Masked pixels: 82295 (0.69%)

ALGORITHM 2: Smart Mask (Threshold + Shape + Peak)
Mask created: Smart_Elongation3_Peak40k
Total candidate regions: 93
Regions masked: 21 (peak: 11, elongation: 10)
Regions passed: 72
Total masked pixels: 80294 (0.68%)

Reduction: 2.4%
```

### mask_segmentation.py 输出
```
SEGMENTING LIGHT SOURCES
Detected 150 connected components.
After deblending: 180 sources
Segmentation complete: 180 segments

CREATING SEGMENT-EXPANDED MASK
Segments checked: 180
Segments masked (overlap >= 1): 25
Segments kept: 155
Total pixels masked: 85420 (0.72%)

COMPARISON STATISTICS
Original mask: 80294 pixels
Expanded mask: 85420 pixels
Additional pixels masked: 5126 (6.4% increase)
```

---

## 故障排除

### 问题：找不到文件
**解决**：确保在 `code` 目录下运行：
```bash
cd code
python mask.py
```

### 问题：缺少模块
**解决**：安装依赖：
```bash
pip install numpy scipy astropy matplotlib
```

### 问题：可视化窗口不显示
**解决**：确保使用支持 GUI 的 Python 环境，或使用 Jupyter Notebook

### 问题：segmentation 找不到现有掩膜
**解决**：先运行 `mask.py` 生成掩膜文件

---

## 下一步

1. ✅ 运行两个脚本生成掩膜
2. ✅ 使用交互式可视化检查结果
3. ✅ 选择合适的掩膜文件
4. ✅ 在后续分析中使用选定的掩膜

查看详细文档：
- `MASK_USAGE.md` - mask.py 详细说明
- `SEGMENTATION_USAGE.md` - mask_segmentation.py 详细说明
