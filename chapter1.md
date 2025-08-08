# 第1章：3D打印基础原理与技术概览

3D打印，正式称为增材制造（Additive Manufacturing, AM），是通过逐层堆积材料来构建三维物体的制造技术。与传统减材制造（车削、铣削）或等材制造（铸造、锻造）不同，增材制造直接从数字模型生成物理实体，实现了从比特到原子的直接转换。本章将从第一性原理出发，建立对主流3D打印技术的数学理解，为后续深入各专题奠定理论基础。

## 1.1 增材制造技术分类与对比

### 1.1.1 技术分类体系

根据ISO/ASTM 52900标准，增材制造技术可分为七大类：

1. **材料挤出（Material Extrusion）**
   - 代表技术：FDM（Fused Deposition Modeling）、FFF（Fused Filament Fabrication）
   - 材料形态：热塑性丝材、膏状材料
   - 相变机制：熔融→固化

2. **光聚合（Vat Photopolymerization）**
   - 代表技术：SLA（Stereolithography）、DLP（Digital Light Processing）
   - 材料形态：液态光敏树脂
   - 相变机制：液态→固态（光交联）

3. **粉末床熔融（Powder Bed Fusion）**
   - 代表技术：SLS（Selective Laser Sintering）、SLM（Selective Laser Melting）
   - 材料形态：粉末（聚合物、金属、陶瓷）
   - 相变机制：粉末→烧结/熔化→固化

4. **材料喷射（Material Jetting）**
   - 代表技术：PolyJet、MultiJet
   - 材料形态：液态光敏材料
   - 相变机制：喷射→光固化

5. **粘结剂喷射（Binder Jetting）**
   - 材料形态：粉末+液态粘结剂
   - 相变机制：选择性粘结→后处理固化

6. **定向能量沉积（Directed Energy Deposition）**
   - 代表技术：LENS、DMD
   - 材料形态：粉末或丝材
   - 相变机制：熔化→凝固

7. **薄片叠层（Sheet Lamination）**
   - 代表技术：LOM（Laminated Object Manufacturing）
   - 材料形态：片材
   - 相变机制：切割→粘合

### 1.1.2 性能指标对比矩阵

设定评价向量 $\mathbf{P} = [精度, 速度, 成本, 材料多样性, 强度]^T$，各技术的性能可表示为：

| 技术类别 | 精度(μm) | 构建速度(cm³/h) | 设备成本($) | 材料成本($/kg) | 零件强度(MPa) |
|---------|----------|-----------------|-------------|----------------|---------------|
| FDM/FFF | 100-400  | 10-50          | 200-5k      | 20-100        | 20-70         |
| SLA/DLP | 25-100   | 5-20           | 3k-500k     | 50-500        | 30-60         |
| SLS/SLM | 50-200   | 10-100         | 100k-2M     | 30-300        | 200-1000      |
| PolyJet | 15-30    | 20-40          | 50k-500k    | 200-1000      | 20-60         |

### 1.1.3 技术选择决策模型

给定应用需求向量 $\mathbf{r} = [r_1, r_2, ..., r_n]$ 和权重向量 $\mathbf{w} = [w_1, w_2, ..., w_n]$，最优技术选择可通过加权评分获得：

$$S_i = \sum_{j=1}^{n} w_j \cdot \frac{p_{ij} - p_{j,min}}{p_{j,max} - p_{j,min}}$$

其中 $p_{ij}$ 是技术 $i$ 在指标 $j$ 上的性能值。

### 1.1.4 材料-工艺-性能三角关系

任何增材制造过程都可以用状态转换函数描述：

$$\mathbf{P}_{final} = f(\mathbf{M}, \mathbf{Pr}, \mathbf{E})$$

其中：
- $\mathbf{M}$：材料属性张量（粘度、表面张力、热导率等）
- $\mathbf{Pr}$：工艺参数向量（温度、速度、功率等）
- $\mathbf{E}$：环境条件（温度、湿度、气氛）
- $\mathbf{P}_{final}$：最终零件性能（强度、精度、表面质量）

## 1.2 FDM/FFF工作原理与数学模型

### 1.2.1 挤出流动动力学

熔融材料通过喷嘴的体积流率由Hagen-Poiseuille方程描述：

$$Q = \frac{\pi \Delta P R^4}{8 \eta L}$$

其中：
- $Q$：体积流率 (mm³/s)
- $\Delta P$：压降 (Pa)
- $R$：喷嘴半径 (mm)
- $\eta$：熔体粘度 (Pa·s)
- $L$：喷嘴长度 (mm)

考虑非牛顿流体特性，使用幂律模型：

$$\eta = K \dot{\gamma}^{n-1}$$

其中 $K$ 是稠度系数，$n$ 是幂律指数，剪切速率 $\dot{\gamma} = \frac{4Q}{\pi R^3}$。

### 1.2.2 热传递模型

打印过程的温度场演化遵循三维热传导方程：

$$\rho c_p \frac{\partial T}{\partial t} = \nabla \cdot (k \nabla T) + \dot{q}$$

边界条件包括：
- 对流换热：$q_{conv} = h(T - T_{\infty})$
- 辐射换热：$q_{rad} = \epsilon \sigma (T^4 - T_{amb}^4)$
- 层间接触热阻：$R_{contact} = \frac{1}{h_c A}$

### 1.2.3 层间结合强度模型

层间结合强度取决于分子链扩散和缠结，可用爬行理论（Reptation Theory）描述：

$$\sigma_{bond} = \sigma_{bulk} \cdot \left(\frac{t_{contact}}{t_{rep}}\right)^{1/4}$$

其中：
- $t_{contact}$：层间接触时间
- $t_{rep}$：爬行时间 $= \frac{3 M^3 \eta_0}{T \rho^2 R_g^2}$
- $M$：分子量
- $R_g$：回转半径

### 1.2.4 精度限制因素

FDM打印精度受多因素限制：

1. **喷嘴直径限制**：最小特征尺寸 $\geq 1.2d_{nozzle}$
2. **热膨胀误差**：$\Delta L = \alpha L \Delta T$
3. **挤出膨胀**：Die swell ratio $B = \frac{d_{extrudate}}{d_{nozzle}} = 1 + 0.13\psi_1^{0.5}$
   其中 $\psi_1$ 是第一法向应力差系数

### 1.2.5 打印速度优化

最大打印速度受限于：

$$v_{max} = \min\left\{v_{melt}, v_{motor}, v_{cooling}\right\}$$

其中：
- $v_{melt} = \frac{Q_{max}}{A_{layer}}$：熔化速率限制
- $v_{motor} = f_{step} \cdot \Delta x_{step}$：步进电机限制
- $v_{cooling} = \frac{k \Delta T_{solidify}}{c_p \rho h_{layer}}$：冷却速率限制

## 1.3 SLA/DLP光聚合动力学

### 1.3.1 光化学反应动力学

光聚合反应速率遵循自由基聚合动力学：

$$R_p = k_p [M] \sqrt{\frac{\Phi I_{abs}}{k_t}}$$

其中：
- $R_p$：聚合速率
- $k_p, k_t$：链增长和终止速率常数
- $[M]$：单体浓度
- $\Phi$：量子产率
- $I_{abs}$：吸收光强

### 1.3.2 固化深度方程

经典的Jacobs工作曲线：

$$C_d = D_p \ln\left(\frac{E}{E_c}\right)$$

其中：
- $C_d$：固化深度
- $D_p$：穿透深度 $= \frac{1}{\alpha}$（$\alpha$ 为吸收系数）
- $E$：曝光能量密度
- $E_c$：临界能量密度

### 1.3.3 分辨率限制

横向分辨率受限于：
1. **像素尺寸**（DLP）：$\Delta x = \frac{L_{build}}{N_{pixels}}$
2. **光斑直径**（SLA）：$d_{spot} = 1.22 \frac{\lambda f}{D}$（衍射极限）
3. **光散射**：Mie散射导致的展宽

纵向分辨率：
$$\Delta z_{min} = D_p \ln\left(1 + \frac{E_{max}}{E_c}\right)$$

### 1.3.4 氧阻聚效应

CLIP（连续液界面生产）利用氧阻聚创建死区：

$$\delta_{dead} = \sqrt{\frac{D_{O_2} [O_2]}{k_{inh} [PI]}}$$

其中 $D_{O_2}$ 是氧扩散系数，$k_{inh}$ 是阻聚速率常数。

## 1.4 SLS/SLM粉末烧结物理

### 1.4.1 激光-粉末相互作用

激光能量吸收遵循Beer-Lambert定律：

$$I(z) = I_0 (1-R) e^{-\alpha_{eff} z}$$

有效吸收系数：
$$\alpha_{eff} = \alpha_{bulk} \cdot \left(1 - \phi + \phi \cdot \frac{3}{2d/\lambda}\right)$$

其中 $\phi$ 是粉末床孔隙率，$d$ 是颗粒直径。

### 1.4.2 熔池动力学

熔池温度分布（Rosenthal解）：

$$T(r) - T_0 = \frac{P \eta}{2\pi k r} \exp\left(-\frac{v(r+x)}{2\alpha}\right)$$

其中：
- $P$：激光功率
- $\eta$：吸收率
- $v$：扫描速度
- $\alpha$：热扩散率

### 1.4.3 烧结颈生长模型

两球烧结模型（Frenkel模型）：

$$\left(\frac{x}{a}\right)^2 = \frac{3\gamma t}{2\eta a}$$

其中 $x$ 是烧结颈半径，$a$ 是颗粒半径，$\gamma$ 是表面张力。

### 1.4.4 致密化动力学

相对密度演化：

$$\frac{d\rho}{dt} = \frac{3\gamma}{2\eta r_p} (1-\rho) \left[\frac{1}{(1-\rho)^{1/3}} - \frac{1}{2}\right]$$

## 1.5 精度、速度、成本三角关系

### 1.5.1 帕累托最优边界

定义多目标优化问题：

$$\min_{\mathbf{x}} \mathbf{F}(\mathbf{x}) = [f_1(\mathbf{x}), f_2(\mathbf{x}), f_3(\mathbf{x})]^T$$

其中：
- $f_1$：精度误差 $= \sqrt{\sum_i (x_i - x_{i,target})^2}$
- $f_2$：构建时间 $= \frac{V_{part}}{Q(\mathbf{x})}$
- $f_3$：成本 $= C_{machine} t + C_{material} m + C_{energy} E$

### 1.5.2 约束优化模型

精度-速度权衡：

$$v_{opt} = \argmin_v \left[ w_1 \cdot \sigma(v) + w_2 \cdot \frac{1}{v} \right]$$

其中误差 $\sigma(v) = \sigma_0 + k_1 v + k_2 v^2$（振动和热效应）。

### 1.5.3 成本分解模型

单件成本：

$$C_{unit} = \frac{C_{machine}}{N_{lifetime}} + C_{material} \cdot \rho \cdot V \cdot (1+w_{support}) + C_{labor} \cdot t_{total} + C_{post}$$

规模效应：
$$C_{batch}(n) = C_{unit} \cdot n^{\alpha}$$

其中 $\alpha < 1$ 反映批量生产的规模经济。

## 1.6 层厚与分辨率的理论极限

### 1.6.1 阶梯效应量化

倾斜表面的阶梯误差：

$$e_{cusp} = \frac{h}{2} \left| \cos\theta \right|$$

其中 $h$ 是层厚，$\theta$ 是表面法向与构建方向夹角。

总体积误差：
$$E_{vol} = \iint_S e_{cusp} \, dS = h \cdot A_{projected} \cdot \overline{|\cos\theta|}$$

### 1.6.2 自适应层厚算法

最优层厚分布：

$$h(z) = \min\left\{ h_{max}, \frac{\epsilon_{tol}}{|\nabla_z \kappa(z)|} \right\}$$

其中 $\kappa(z)$ 是 $z$ 高度处的最大曲率。

### 1.6.3 物理分辨率极限

**机械限制**：
- 定位精度：$\Delta x_{min} = \frac{pitch}{steps \cdot microsteps}$
- 挤出控制：$\Delta V_{min} = \pi r^2 \cdot \Delta x_{extruder}$

**材料限制**：
- 表面张力：$r_{min} \sim \frac{\gamma}{\rho g h}$
- 粘度：雷诺数 $Re = \frac{\rho v d}{\mu} < Re_{critical}$

**热力学限制**：
- 最小熔池：$d_{melt} \geq 2\sqrt{\alpha t_{dwell}}$
- 热影响区：$HAZ = 2\sqrt{\alpha t_{exposure}}$

### 1.6.4 信息论视角

打印分辨率的信息熵：

$$H = -\sum_{i,j,k} p_{ijk} \log_2 p_{ijk}$$

其中 $p_{ijk}$ 是体素 $(i,j,k)$ 被填充的概率。

信息传输速率：
$$R = \frac{H}{t_{build}} \leq C_{channel}$$

其中 $C_{channel}$ 是由物理过程决定的信道容量。
