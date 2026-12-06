# Fringe Projection Profilometry (MATLAB)

条纹投影轮廓术（Fringe Projection Profilometry, FPP）的 MATLAB 仿真实现，包含两种最常用的相位解调方法：

- **PSP**：相移法（Phase Shifting Profilometry），4 步相移
- **FTP**：傅里叶变换轮廓术（Fourier Transform Profilometry），2D FFT + 频域滤波

两个脚本都是自包含的合成数据仿真，直接运行即可得到条纹图、相位恢复结果与误差分析。

---

## 1. 原理简介

### 1.1 条纹投影轮廓术

条纹投影轮廓术是一种非接触式三维面形测量技术。投影仪向被测物体投射正弦条纹，物体表面的高度变化会调制条纹的相位；相机拍摄被调制的变形条纹，从中解调出相位分布，再通过相位—高度映射恢复三维面形。

相机采集到的条纹光强可以表示为：

$$
I(x,y) = A(x,y) + B(x,y)\cos\left(\varphi(x,y)\right)
$$

其中 $A$ 为背景光强，$`B`$ 为条纹调制度，$`\varphi(x,y)`$ 为包含物体高度信息的相位。FPP 的核心问题就是**从单幅或多幅条纹图中把 $\varphi(x,y)$ 解调出来**。

### 1.2 相位—高度映射

在远心/平行投影近似下，相位差与高度成线性关系：

$$
h(x,y) = \frac{\Delta\varphi(x,y)}{K}, \qquad K = \frac{2\pi f_0 D}{L}
$$

- $f_0$：条纹基频（cycles/pixel）
- $L$：相机/投影仪到参考面的距离
- $D$：相机与投影仪之间的距离
- $\Delta\varphi = \varphi_{\text{def}} - \varphi_{\text{ref}}$：变形条纹与参考条纹的相位差

两个脚本均采用这一线性模型，因此只需标定出 $K$ 即可把相位转换为高度。

---

## 2. 方法一：相移法 PSP

**文件**：`psp_simulation.m`

### 原理

对同一场景投射 $N$ 幅（本实现 $N=4$）相位依次平移的条纹：

$$
I_n(x,y) = A + B\cos\left(\varphi(x,y) + \delta_n\right), \quad
\delta_n = 0,\ \frac{\pi}{2},\ \pi,\ \frac{3\pi}{2}
$$

4 步相移的相位解调公式为：

$$
\varphi_w(x,y) = \arctan\!\frac{I_4 - I_2}{I_1 - I_3}
$$

该式对背景光强 $A$ 和调制度 $B$ 不敏感，因此对光照不均和反射率变化有较好的鲁棒性。

### 处理流程

1. 生成 4 幅参考条纹 $I^{\text{ref}}_n = \cos(kx + \delta_n)$
2. 生成 4 幅变形条纹 $`I^{\text{def}}_n = \cos(kx + \delta_n + \varphi_{\text{obj}})`$
3. 分别用 4 步公式得到包裹相位 $\varphi_w \in (-\pi, \pi]$
4. 二维相位展开（先按行、再按列做 1D `unwrap`）
5. 相位差 $\Delta\varphi$，再按 $h = \Delta\varphi / K$ 转高度
6. 与真值比较，输出 RMSE 与最大误差

### 可切换的仿真物体

| `object_choice` | 物体 | 特点 |
| --- | --- | --- |
| 1 | Gaussian（高斯钟形） | 平滑曲面，默认 |
| 2 | Pyramid（金字塔） | 含尖锐棱边，考验相位展开 |
| 3 | Two Peaks（双峰） | 两个高斯峰叠加 |

### 输出

- 图 1：4 幅参考条纹 + 4 幅变形条纹
- 图 2：包裹相位、展开相位差、误差图、中心行剖面（真值 vs 恢复值）
- 图 3：恢复相位的三维显示

---

## 3. 方法二：傅里叶变换轮廓术 FTP

**文件**：`ftp_simulation.m`

### 原理

FTP 只需要**单幅**变形条纹图。将条纹改写为载波形式：

$$
I(x,y) = A + B\cos\left(2\pi f_0 x + \varphi(x,y)\right)
$$

利用欧拉公式可展开为三项：

$$
I = A + \tfrac{1}{2}B e^{j\varphi}e^{j2\pi f_0 x} + \tfrac{1}{2}B e^{-j\varphi}e^{-j2\pi f_0 x}
$$

在频域上，这三项分别对应**零频（直流）**、**+1 级**和 **−1 级**频谱。只要基频 $f_0$ 足够高，三级频谱彼此分离，就可以用带通滤波器单独取出 +1 级频谱：

1. 对条纹做 2D FFT 并 `fftshift`
2. 在以 $(f_0, 0)$ 为中心的 +1 级谱上应用带通滤波
3. 逆 FFT 得到复信号 $\tfrac{1}{2}B e^{j\varphi}$
4. 取 `angle` 得到包裹相位，再展开

### 滤波器设置

脚本中通过 `use_gaussian` 切换两种滤波器：

| `use_gaussian` | 滤波器 | 参数 |
| --- | --- | --- |
| 0 | 理想圆形带通（默认） | `filter_radius = 0.045` |
| 1 | 高斯带通 | `filter_sigma = 0.025` |

滤波器带宽是 FTP 的关键权衡：**带宽过大**会混入零频或 −1 级频谱导致误差；**带宽过小**会丢失细节、使陡峭边缘模糊。

### 输出

- 图 1：参考条纹、变形条纹、真实物体面形
- 图 2：参考/变形条纹的频谱（标注载频位置）、所用带通滤波器
- 图 3：恢复相位、二维相位误差图、中心行剖面

---

## 4. 两种方法对比

| 指标 | PSP | FTP |
| --- | --- | --- |
| 所需图像 | 多幅（≥3） | 单幅 |
| 测量速度 | 慢（需多次投影） | 快（可动态测量） |
| 精度 | 高 | 中 |
| 对噪声/背景的鲁棒性 | 好（公式本身消除 $A$、$B$） | 依赖频域滤波质量 |
| 适用场景 | 静态高精度测量 | 动态/快速测量 |
| 主要误差来源 | 相移误差、相位展开 | 频谱混叠、滤波带宽选择 |

---

## 5. 运行方法

需要 MATLAB（建议 R2019b 及以上，脚本使用 `sgtitle` 与 `atan2`）。

```matlab
% 相移法
run('psp_simulation.m')

% 傅里叶变换轮廓术
run('ftp_simulation.m')
```

在脚本开头的「参数设置」区可修改：

- `N`：图像尺寸（默认 512×512）
- `f0`：条纹基频（默认 1/16 cycles/pixel）
- `L`、`D`：系统几何参数
- `object_choice`：切换仿真物体
- `filter_sigma` / `filter_radius` / `use_gaussian`（仅 FTP）

运行结束后命令窗口会打印相位 RMSE 与最大误差。

### 参数调整建议

- **降低 `f0`**：频谱更集中，但零频与 ±1 级更容易混叠，FTP 误差变大
- **增大 `f0`**：频谱分离更好，但条纹过密会欠采样
- **`object_choice = 2`（金字塔）**：可直观看到相位展开在棱边处的困难

---

## 6. 文件结构

```
.
├── psp_simulation.m   # 4 步相移法仿真
├── ftp_simulation.m   # 傅里叶变换轮廓术仿真
├── README.md
└── .gitignore
```

---

## 7. 参考文献

1. Takeda, M., & Mutoh, K. (1983). Fourier transform profilometry for the automatic measurement of 3-D object shapes. *Applied Optics*, 22(24), 3977–3982.
2. Srinivasan, V., Liu, H. C., & Halioua, M. (1984). Automated phase-measuring profilometry of 3-D diffuse objects. *Applied Optics*, 23(18), 3105–3108.
3. Ghiglia, D. C., & Pritt, M. D. (1998). *Two-Dimensional Phase Unwrapping: Theory, Algorithms, and Software*. Wiley.
4. Zuo, C., Huang, L., Zhang, M., Chen, Q., & Asundi, A. (2018). Temporal phase unwrapping algorithms for fringe projection profilometry: A comparative review. *Optics and Lasers in Engineering*, 85, 84–103.

---

## License

MIT License
