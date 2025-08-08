# 第11章：数学优化与计算设计

本章深入探讨3D打印中的数学优化方法，从拓扑优化的理论基础到实际可制造性约束的处理。我们将建立严格的数学框架，理解各种优化算法的原理，并学习如何将优化结果转化为可打印的实际设计。通过掌握这些计算设计技术，您将能够创建轻量化、高性能的3D打印结构。

## 11.1 拓扑优化理论与SIMP方法

拓扑优化是在给定设计域内寻找最优材料分布的数学方法，广泛应用于轻量化设计。SIMP（Solid Isotropic Material with Penalization）方法是最成熟和应用最广的拓扑优化方法之一。

### 11.1.1 结构优化的数学框架

结构优化问题可以分为三个层次：尺寸优化、形状优化和拓扑优化。拓扑优化是最一般的形式，允许在设计域内任意分布材料。

标准的拓扑优化问题可以表述为：

$$\min_{\rho} c(\rho) = \mathbf{U}^T\mathbf{K}\mathbf{U} = \sum_{e=1}^{N} \rho_e^p \mathbf{u}_e^T \mathbf{k}_0 \mathbf{u}_e$$

约束条件：
$$\begin{cases}
\mathbf{K}\mathbf{U} = \mathbf{F} \\
V(\rho) = \sum_{e=1}^{N} v_e \rho_e \leq V_0 \\
0 < \rho_{min} \leq \rho_e \leq 1
\end{cases}$$

其中：
- $\rho_e$ 是单元 $e$ 的相对密度（设计变量）
- $c(\rho)$ 是柔度（compliance），即结构柔性的度量
- $\mathbf{K}$ 是全局刚度矩阵
- $\mathbf{U}$ 是位移向量
- $\mathbf{F}$ 是外力向量
- $V_0$ 是允许的材料体积
- $p$ 是惩罚因子（通常取3）

### 11.1.2 SIMP方法的核心思想

SIMP方法通过引入惩罚因子，使中间密度值（灰度单元）在优化过程中变得不利，从而推动解向0-1分布（黑白设计）收敛。

材料插值模型：
$$E_e(\rho_e) = \rho_e^p E_0$$

其中 $E_0$ 是实体材料的杨氏模量。当 $p > 1$ 时，中间密度的材料刚度相对其质量贡献被削弱，优化算法倾向于产生明确的实体或空洞区域。

```
密度-刚度关系图示（p=3）：
      E/E₀
      1.0 |                    ●
          |                 ●
      0.5 |            ●
          |        ●
      0.0 |●●●●●
          +--------------------→ ρ
          0    0.5    1.0
```

### 11.1.3 灵敏度分析与优化算法

优化求解需要计算目标函数对设计变量的灵敏度。对于柔度最小化问题：

$$\frac{\partial c}{\partial \rho_e} = -p\rho_e^{p-1} \mathbf{u}_e^T \mathbf{k}_0 \mathbf{u}_e$$

这个表达式表明，灵敏度与单元应变能成正比。物理意义是：在应变能高的区域增加材料能有效降低结构柔度。

常用的优化算法包括：

1. **优化准则法（OC）**：基于Kuhn-Tucker条件的启发式更新
   $$\rho_e^{new} = \begin{cases}
   \max(\rho_{min}, \rho_e - m) & \text{if } \rho_e B_e^{\eta} \leq \max(\rho_{min}, \rho_e - m) \\
   \min(1, \rho_e + m) & \text{if } \rho_e B_e^{\eta} \geq \min(1, \rho_e + m) \\
   \rho_e B_e^{\eta} & \text{otherwise}
   \end{cases}$$

2. **移动渐近线法（MMA）**：更稳定的数学规划方法，适合处理多约束问题

3. **水平集方法**：隐式表示拓扑边界，自然满足0-1约束

### 11.1.4 过滤技术与数值稳定性

直接求解拓扑优化问题常遇到两个数值问题：

1. **棋盘格现象**：相邻单元密度交替变化
2. **网格依赖性**：细化网格产生完全不同的拓扑

密度过滤是最常用的解决方案：
$$\tilde{\rho}_e = \frac{\sum_{i \in N_e} H_{ei} v_i \rho_i}{\sum_{i \in N_e} H_{ei} v_i}$$

其中权重函数：
$$H_{ei} = \max(0, r_{min} - \text{dist}(e, i))$$

过滤半径 $r_{min}$ 控制最小特征尺寸，通常取2-3倍单元尺寸。

```
过滤示意图：
原始密度场          过滤后密度场
█ □ █ □           ▓ ▓ ▓ ▒
□ █ □ █    →      ▓ ▓ ▓ ▒
█ □ █ □           ▓ ▓ ▓ ▒
□ █ □ █           ▒ ▒ ▒ ░
```

### 11.1.5 投影方法与离散化

为获得清晰的0-1设计，可在密度过滤后应用投影函数：

$$\bar{\rho}_e = \frac{\tanh(\beta \eta) + \tanh(\beta(\tilde{\rho}_e - \eta))}{\tanh(\beta \eta) + \tanh(\beta(1 - \eta))}$$

其中 $\beta$ 控制投影陡度，$\eta$ 是阈值（通常取0.5）。随优化进程逐渐增大 $\beta$，实现从连续到离散的平滑过渡。

### 11.1.6 约束处理与多物理场

实际问题常包含多种约束：

1. **应力约束**：防止局部应力集中
   $$\sigma_{vm,e} \leq \sigma_{yield} / SF$$
   
   挑战：应力是高度局部化的，需要大量约束（每个单元一个）

2. **位移约束**：限制特定点的变形
   $$|u_i| \leq u_{max}$$

3. **频率约束**：避免共振
   $$\omega_1 \geq \omega_{min}$$

4. **屈曲约束**：防止失稳
   $$\lambda_{cr} \geq \lambda_{min}$$

多物理场问题需要考虑热-力耦合：
$$\min_{\rho} \alpha_1 c_{mech}(\rho) + \alpha_2 c_{thermal}(\rho)$$

其中热柔度：
$$c_{thermal} = \mathbf{T}^T\mathbf{K}_{thermal}\mathbf{T}$$

## 11.2 晶格结构设计与均质化

晶格结构通过周期性微结构实现优异的比强度和比刚度，是增材制造独特优势的体现。均质化理论提供了从微观到宏观的严格数学桥梁。

### 11.2.1 周期性微结构的数学描述

考虑具有特征长度 $\epsilon$ 的周期性结构，其位移场可展开为：

$$\mathbf{u}^{\epsilon}(\mathbf{x}) = \mathbf{u}^0(\mathbf{x}) + \epsilon \mathbf{u}^1(\mathbf{x}, \mathbf{y}) + \epsilon^2 \mathbf{u}^2(\mathbf{x}, \mathbf{y}) + ...$$

其中 $\mathbf{y} = \mathbf{x}/\epsilon$ 是快变量，描述微观尺度的变化。

单胞（unit cell）定义域：
$$Y = [0, 1]^d, \quad d \in \{2, 3\}$$

周期性边界条件：
$$\mathbf{u}(\mathbf{y}) \text{ 在 } \partial Y \text{ 上满足周期性}$$

### 11.2.2 均质化方法

通过渐近展开和尺度分离，可导出均质化的弹性张量：

$$C_{ijkl}^H = \frac{1}{|Y|} \int_Y C_{ijkl}(\mathbf{y}) \left( \delta_{ik}\delta_{jl} - \frac{\partial \chi^{kl}_i}{\partial y_j} \right) d\mathbf{y}$$

其中 $\chi^{kl}$ 是特征位移场，满足单胞问题：

$$\frac{\partial}{\partial y_j} \left( C_{ijmn}(\mathbf{y}) \frac{\partial \chi^{kl}_m}{\partial y_n} \right) = \frac{\partial C_{ijkl}}{\partial y_j} \quad \text{in } Y$$

对于各向同性材料，均质化张量可简化为两个独立参数：

$$C^H = \begin{bmatrix}
\lambda + 2\mu & \lambda & 0 \\
\lambda & \lambda + 2\mu & 0 \\
0 & 0 & \mu
\end{bmatrix}$$

### 11.2.3 典型晶格类型与性能

常见晶格结构的相对密度-性能关系：

1. **立方晶格（Cubic）**：
   - 相对弹性模量：$E/E_s = \rho^2$
   - 屈服强度：$\sigma_y/\sigma_{ys} = \rho^{1.5}$

2. **八面体晶格（Octet-truss）**：
   - 相对弹性模量：$E/E_s = \rho$
   - 屈服强度：$\sigma_y/\sigma_{ys} = \rho$
   - 拉伸主导，接近理论极限

3. **Gyroid TPMS**：
   - 隐式方程：$\sin(2\pi x/L)\cos(2\pi y/L) + \sin(2\pi y/L)\cos(2\pi z/L) + \sin(2\pi z/L)\cos(2\pi x/L) = t$
   - 各向同性，光滑连续
   - 相对弹性模量：$E/E_s \approx 0.3\rho^{1.6}$

```
晶格类型对比图：
          拉伸主导              弯曲主导
    Octet  Diamond        Cubic   Kelvin
E/Es  ρ     ρ^1.2         ρ^2     ρ^2.3
σy    ρ     ρ^1.2         ρ^1.5   ρ^1.8
```

### 11.2.4 梯度晶格设计

变密度晶格通过空间变化的相对密度实现性能梯度：

$$\rho(\mathbf{x}) = \rho_{min} + (\rho_{max} - \rho_{min}) \cdot f(\mathbf{x})$$

梁径调制（对于strut-based晶格）：
$$d(\mathbf{x}) = d_0 \sqrt{\rho(\mathbf{x})/\rho_0}$$

TPMS厚度调制：
$$t(\mathbf{x}) = t_0 \cdot g(\rho(\mathbf{x}))$$

其中 $g$ 是通过数值拟合得到的映射函数。

### 11.2.5 多尺度优化

结合拓扑优化和晶格设计的多尺度方法：

**两尺度优化问题**：
$$\min_{\rho, \mathbf{d}} c(\rho, \mathbf{d}) = \mathbf{U}^T\mathbf{K}(\rho, C^H(\mathbf{d}))\mathbf{U}$$

其中：
- $\rho$ 控制宏观材料分布
- $\mathbf{d}$ 是微结构设计变量（如支柱直径、单胞尺寸）

**并发优化策略**：
1. 固定微结构，优化宏观拓扑
2. 固定拓扑，优化微结构参数
3. 迭代直至收敛

### 11.2.6 晶格的失效模式

晶格结构的失效不仅包括材料屈服，还有特殊的失稳模式：

**局部屈曲临界应力**（对于细长支柱）：
$$\sigma_{cr} = \frac{\pi^2 E I}{(KL)^2 A}$$

其中 $K$ 是有效长度系数（取决于边界条件）。

**整体失稳**：需要考虑晶格的等效连续体模型，进行屈曲分析：
$$(\mathbf{K} - \lambda \mathbf{K}_G)\boldsymbol{\phi} = 0$$

**疲劳性能**：应力集中系数
$$K_t = 1 + 2\sqrt{a/\rho}$$

其中 $a$ 是节点处的缺口半径，$\rho$ 是曲率半径。

## 11.3 形状优化与灵敏度分析

形状优化通过调整结构边界来改善性能，保持拓扑不变。这种方法特别适合精细调整已有设计，是拓扑优化后的重要后处理步骤。

### 11.3.1 形状参数化方法

形状优化的关键是选择合适的参数化方法来描述和控制边界变化。

**1. 基于CAD参数的方法**：
直接使用CAD模型中的设计参数（如圆角半径、厚度等）：
$$\mathbf{x}(\mathbf{p}) = \sum_{i=1}^n p_i \mathbf{f}_i(\mathbf{u}, \mathbf{v})$$

其中 $\mathbf{p}$ 是设计参数向量，$\mathbf{f}_i$ 是基函数。

**2. 基于网格节点的方法**：
直接移动边界节点：
$$\mathbf{x}_{new} = \mathbf{x}_{old} + \delta \mathbf{x}$$

需要平滑约束防止网格扭曲：
$$\nabla^2 \delta \mathbf{x} = 0 \quad \text{(Laplacian smoothing)}$$

**3. 基于基函数的方法**：
使用B样条或NURBS描述边界：
$$\mathbf{x}(t) = \sum_{i=0}^n N_i^p(t) \mathbf{P}_i$$

其中 $N_i^p$ 是p次B样条基函数，$\mathbf{P}_i$ 是控制点。

### 11.3.2 形状灵敏度分析

考虑一般目标函数 $J(\Omega, u(\Omega))$，其中 $\Omega$ 是设计域，$u$ 是状态变量（如位移场）。

**物质导数法**：
形状导数可表示为边界积分：
$$\frac{dJ}{d\Omega} = \int_{\partial \Omega} g(\mathbf{x}) V_n(\mathbf{x}) ds$$

其中 $V_n$ 是边界法向速度，$g$ 是形状梯度密度。

对于柔度最小化：
$$g = -\frac{1}{2} \boldsymbol{\sigma}:\boldsymbol{\varepsilon}$$

**伴随法**：
为避免计算每个设计变量的状态灵敏度，引入伴随方程：
$$\mathbf{K}^T \boldsymbol{\lambda} = -\frac{\partial J}{\partial \mathbf{u}}$$

则灵敏度：
$$\frac{dJ}{dp_i} = \frac{\partial J}{\partial p_i} + \boldsymbol{\lambda}^T \frac{\partial \mathbf{K}}{\partial p_i} \mathbf{u}$$

### 11.3.3 速度场计算与正则化

从形状梯度到速度场需要求解扩展方程：

$$-\alpha \nabla^2 \mathbf{V} + \mathbf{V} = -g \mathbf{n} \quad \text{on } \partial \Omega$$
$$\mathbf{V} = 0 \quad \text{in } \Omega$$

其中 $\alpha$ 是正则化参数，控制速度场的光滑度。

**Hilbertian方法**：
将 $L^2$ 内积替换为 $H^1$ 内积：
$$\langle \mathbf{V}, \mathbf{W} \rangle_{H^1} = \int_{\partial \Omega} (\mathbf{V} \cdot \mathbf{W} + \epsilon^2 \nabla \mathbf{V} : \nabla \mathbf{W}) ds$$

### 11.3.4 网格变形技术

边界移动后需要更新内部网格，常用方法：

**1. 弹性类比法**：
将网格视为弹性体：
$$\nabla \cdot (E(\mathbf{x}) \nabla \mathbf{u}) = 0$$

其中弹性模量与单元质量成反比：
$$E = \frac{1}{V_e^p}$$

**2. RBF插值**：
$$\mathbf{u}(\mathbf{x}) = \sum_{i=1}^n \alpha_i \phi(||\mathbf{x} - \mathbf{x}_i||) + \mathbf{p}(\mathbf{x})$$

常用径向基函数：
- Wendland函数：$\phi(r) = (1-r)^4_+(4r+1)$
- 薄板样条：$\phi(r) = r^2 \log r$

### 11.3.5 约束处理

形状优化常见约束：

**1. 体积约束**：
$$V(\Omega) = \int_{\Omega} d\Omega \leq V_{max}$$

灵敏度：
$$\frac{dV}{d\Omega} = \int_{\partial \Omega} V_n ds$$

**2. 周长约束**（2D）或表面积约束（3D）：
$$P(\partial \Omega) = \int_{\partial \Omega} ds \leq P_{max}$$

灵敏度（2D）：
$$\frac{dP}{d\Omega} = \int_{\partial \Omega} \kappa V_n ds$$

其中 $\kappa$ 是曲率。

**3. 最小/最大厚度约束**：
使用骨架法（medial axis）计算局部厚度：
$$t_{min} \leq t(\mathbf{x}) \leq t_{max}$$

### 11.3.6 形状优化算法

**1. 最速下降法**：
$$\Omega_{k+1} = \Omega_k - \alpha_k \nabla J(\Omega_k)$$

步长 $\alpha_k$ 通过线搜索确定。

**2. 拟牛顿法（L-BFGS）**：
近似Hessian矩阵，收敛更快：
$$\mathbf{H}_{k+1} = \mathbf{H}_k + \text{rank-2 update}$$

**3. 水平集方法**：
通过Hamilton-Jacobi方程演化水平集函数：
$$\frac{\partial \phi}{\partial t} + V_n |\nabla \phi| = 0$$

其中 $\phi = 0$ 定义边界。