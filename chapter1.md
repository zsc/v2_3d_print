# 第1章：3D打印基础原理与技术概览

本章作为全书的基础，系统介绍3D打印（增材制造）的核心原理、主流技术路线及其数学模型。我们将从物理原理出发，建立各种打印技术的定量分析框架，为后续深入讨论精度控制、参数优化等问题奠定理论基础。通过本章学习，读者将掌握不同3D打印技术的工作机制、适用场景，以及精度-速度-成本之间的权衡关系。

## 1.1 增材制造技术分类与对比

增材制造（Additive Manufacturing, AM）是通过逐层堆积材料来构建三维实体的制造技术总称。与传统的减材制造（如CNC加工）和等材制造（如注塑成型）相比，增材制造具有独特的优势：设计自由度高、无需模具、小批量成本优势明显。

从信息论角度看，3D打印本质上是一个从数字信息（CAD模型）到物理实体的转换过程。这个过程可以用信息熵的概念来理解：原始CAD模型包含了完整的几何信息（低熵状态），经过切片离散化后信息熵增加，最终通过材料沉积将信息固化为物理形态。每种打印技术在这个信息传递链中的保真度不同，这直接决定了其精度上限。

增材制造的经济学模型也与传统制造截然不同。传统制造的单位成本曲线呈现典型的规模经济特征：

$$C_{unit,traditional} = \frac{C_{tooling}}{N} + C_{material} + C_{labor}$$

其中模具成本$C_{tooling}$被产量N分摊。而增材制造的成本结构则相对平坦：

$$C_{unit,AM} = C_{material} + \frac{C_{machine} \cdot t_{print}}{T_{lifetime}} + C_{labor}$$

这种成本结构使得增材制造在小批量、定制化生产中具有显著优势。交叉点产量$N_{crossover}$可通过求解两条成本曲线的交点获得，通常在几百到几千件之间，具体取决于零件复杂度和材料选择。

### 1.1.1 技术分类体系

根据ISO/ASTM 52900标准，3D打印技术可分为七大类。这种分类主要基于材料状态转换机制：固-液-固（熔融类）、液-固（光聚合类）、粉-固（烧结类）、以及其他特殊转换路径。每种机制的物理约束决定了其应用边界。

从能量密度角度，不同技术覆盖了极宽的范围：从FDM的低能量密度（~10 J/mm³）到SLM的高能量密度（~100-1000 J/mm³）。能量密度E可表示为：

$$E = \frac{P}{v \cdot h \cdot w}$$

其中P是功率，v是扫描速度，h是层厚，w是线宽。这个参数直接影响材料的微观结构和最终性能。

1. **材料挤出（Material Extrusion）**
   - 代表技术：FDM (Fused Deposition Modeling), FFF (Fused Filament Fabrication)
   - 原理：热塑性材料通过加热喷嘴挤出并逐层堆积
   - 材料形态：丝材（直径1.75mm或2.85mm）
   - 物理过程：材料经历玻璃化转变（Tg）或熔融（Tm），在半熔融状态下通过压力驱动流经收缩喷嘴，发生剪切变稀现象。挤出物在空气中快速冷却，与已沉积层通过分子扩散形成界面结合。整个过程涉及非等温非牛顿流体力学、传热学和高分子物理的耦合。
   - 关键参数：温度场分布$T(x,y,z,t)$、剪切速率$\dot{\gamma} = 4Q/(\pi r^3)$、冷却速率$dT/dt$

2. **光聚合（Vat Photopolymerization）**
   - 代表技术：SLA (Stereolithography), DLP (Digital Light Processing), LCD
   - 原理：液态光敏树脂在紫外光照射下选择性固化
   - 光源类型：激光点扫描(SLA)、投影面曝光(DLP)、LCD掩膜(MSLA)
   - 化学机制：光引发剂吸收光子跃迁至激发态，产生自由基或阳离子引发聚合。反应速率遵循Trommsdorff-Norrish效应，即凝胶效应导致的自加速现象。转化率α与时间的关系可用Kamal-Sourour模型描述：
   $$\frac{d\alpha}{dt} = (k_1 + k_2\alpha^m)(1-\alpha)^n$$
   其中$k_1$、$k_2$是速率常数，m、n是反应级数。光强分布的非均匀性通过点扩散函数(PSF)描述，决定了横向分辨率极限。

3. **粉末床熔融（Powder Bed Fusion）**
   - 代表技术：SLS (Selective Laser Sintering), SLM (Selective Laser Melting), EBM
   - 原理：激光或电子束选择性熔化/烧结粉末颗粒
   - 材料范围：塑料粉末、金属粉末、陶瓷粉末
   - 传热机制：激光能量通过表面吸收转化为热能，形成温度梯度驱动的热传导。熔池内部存在Marangoni对流（表面张力梯度驱动）和浮力对流，其无量纲数表征：
   $$Ma = \frac{\partial\gamma/\partial T \cdot \Delta T \cdot L}{\mu \alpha}$$
   $$Ra = \frac{g\beta\Delta T L^3}{\nu\alpha}$$
   其中Ma是Marangoni数，Ra是Rayleigh数。当Ma > 10⁵时表面张力对流主导，影响熔池形貌和缺陷形成。

4. **材料喷射（Material Jetting）**
   - 代表技术：PolyJet, MultiJet
   - 原理：喷墨打印头逐点喷射光敏材料并固化
   - 特点：多材料、全彩打印能力

5. **粘结剂喷射（Binder Jetting）**
   - 原理：喷射粘结剂将粉末颗粒粘结成型
   - 后处理：需要脱脂烧结等步骤
   - 应用：砂型铸造、金属零件批量生产

6. **定向能量沉积（Directed Energy Deposition）**
   - 代表技术：LENS, EBAM
   - 原理：聚焦能量束熔化同步送入的材料
   - 特点：可修复零件、添加特征

7. **薄材叠层（Sheet Lamination）**
   - 代表技术：LOM (Laminated Object Manufacturing), UAM
   - 原理：逐层粘结并切割薄片材料
   - 材料：纸张、塑料膜、金属箔

### 1.1.2 性能指标对比

不同技术在关键性能指标上存在显著差异。这些差异源于底层物理机制的本质区别：相变动力学、传热传质速率、以及材料流变特性。理解这些差异有助于技术选型和参数优化。

精度的理论极限由三个因素决定：(1)最小可控单元尺寸（如激光光斑、喷嘴直径）；(2)材料的最小特征尺寸（如粉末粒径、聚合物链尺度）；(3)物理扩散长度（热扩散、分子扩散）。实际精度通常由这三者中的最大值决定：

$$\Delta_{min} = \max(\Delta_{control}, \Delta_{material}, \Delta_{diffusion})$$

速度限制则主要来自能量传递速率。对于热过程，最大速度受限于：

$$v_{max} \propto \frac{k\Delta T}{\rho c_p L_{melt}}$$

其中k是热导率，ΔT是温差，$L_{melt}$是相变潜热。这解释了为什么金属打印（高热导率、高熔点）比塑料打印慢一个数量级。

```
技术类型    精度(μm)   速度(cm³/h)   材料成本($/kg)   设备成本($)
FDM/FFF     100-400     10-100        20-100          200-5k
SLA         25-100      5-50          50-200          2k-50k
DLP         35-100      10-80         50-200          3k-100k
SLS         50-150      20-60         30-500          100k-1M
SLM         20-100      2-20          100-1000        200k-2M
PolyJet     15-30       5-30          200-500         50k-500k
```

### 1.1.3 材料特性矩阵

材料选择直接影响打印质量和应用场景。从材料科学角度，3D打印材料需要满足特定的加工窗口和性能要求。这个加工窗口可以用多维相空间表示，其中关键维度包括：温度T、剪切速率$\dot{\gamma}$、冷却速率$\dot{T}$，以及特征时间尺度比如松弛时间$\tau_{relax}$。

材料的可打印性指数(Printability Index, PI)可定义为：

$$PI = \frac{(T_{process} - T_{degradation})}{T_{process} - T_{solidification}} \cdot \frac{\tau_{solidification}}{\tau_{flow}} \cdot f(\eta, \dot{\gamma})$$

其中第一项表征热稳定窗口，第二项表征流动-固化时间匹配，第三项是流变特性函数。PI > 1表示材料具有良好的可打印性。

不同材料体系的时间-温度-转变(TTT)图谱决定了其加工路径。例如，半结晶聚合物需要控制冷却速率以获得合适的结晶度：

$$X_c(t) = 1 - \exp\left(-\int_0^t K(T(\tau))d\tau\right)$$

其中K(T)是温度相关的结晶速率常数，遵循Hoffman-Lauritzen理论。

- **热塑性塑料**（FDM）：PLA、ABS、PETG、TPU、Nylon、PC
  - 玻璃化温度Tg范围：55°C (PLA) - 150°C (PC)
  - 拉伸强度：20-110 MPa
  - 断裂伸长率：2-600%

- **光敏树脂**（SLA/DLP）：标准、韧性、耐高温、生物相容
  - 固化波长：365-405 nm
  - 粘度：100-5000 cP @ 25°C
  - 收缩率：2-7%

- **粉末材料**（SLS/SLM）：
  - 粒径分布：D50 = 20-60 μm
  - 球形度：> 0.9
  - 流动性：霍尔流速 < 30 s/50g

## 1.2 FDM/FFF工作原理与数学模型

熔融沉积成型（FDM/FFF）是应用最广泛的桌面级3D打印技术。理解其物理过程和数学模型对于优化打印参数至关重要。FDM技术的核心在于精确控制热塑性材料的相变过程：从固态丝材到熔融态，再到最终的固化成型。

从Fourier传热定律出发，挤出过程的温度场满足：

$$\nabla \cdot (k\nabla T) + \dot{q} = \rho c_p \frac{\partial T}{\partial t} + \rho c_p \mathbf{v} \cdot \nabla T$$

其中最后一项是对流项，在高速挤出时不可忽略。该方程的解决定了挤出物的温度历史，进而影响微观结构和力学性能。

挤出系统的设计从根本上是一个多物理场耦合问题。需要同时考虑：(1)机械驱动的力传递；(2)热场的建立与维持；(3)流体的剪切流动；(4)材料的相变动力学。这些过程相互影响，构成了复杂的非线性系统。

### 1.2.1 挤出过程建模

材料在挤出系统中经历三个阶段：固体输送、熔融、熔体流动。每个阶段的物理机制不同，需要分别建模。

**固体输送段**的推力平衡方程：

$$F_{push} = F_{friction} + F_{pressure}$$

其中推力来自步进电机通过齿轮施加：

$$F_{push} = \frac{\tau_{motor} \cdot r_{gear}}{r_{filament}}$$

摩擦力取决于丝材与导管的接触状态。对于Bowden系统（远程挤出），摩擦损失遵循Coulomb模型：

$$F_{friction} = \mu N \cdot L_{tube} = \mu \frac{F_{push}}{R_{curvature}} \cdot L_{tube}$$

其中$R_{curvature}$是导管曲率半径。这解释了为什么Bowden系统对柔性材料（如TPU）效果较差——柔性材料在压缩下屈曲，增加了法向力和摩擦损失。

直驱系统（Direct Drive）的优势在于消除了长距离传输的摩擦损失，但代价是增加了打印头的质量。这导致惯性增加：

$$a_{max} = \frac{F_{motor} - F_{friction,linear}}{m_{printhead} + m_{extruder}}$$

因此存在速度-精度的权衡。

**熔融段**的能量平衡：

$$\dot{m} \cdot c_p \cdot (T_{melt} - T_{feed}) + \dot{m} \cdot H_f = \dot{Q}_{heater} - \dot{Q}_{loss}$$

其中：
- $\dot{m}$ = 质量流率 (kg/s)
- $c_p$ = 比热容 (J/kg·K)  
- $H_f$ = 熔融潜热 (J/kg)
- $\dot{Q}_{heater}$ = 加热功率 (W)
- $\dot{Q}_{loss}$ = 热损失 (W)

熔融区的长度$L_{melt}$是关键参数，它决定了最大挤出速率。根据Tadmor模型，熔融长度与进料速度的关系为：

$$L_{melt} = \frac{k(T_{heater} - T_{melt})}{\dot{m}c_p} \cdot \ln\left(\frac{T_{heater} - T_{feed}}{T_{heater} - T_{melt}}\right)$$

当$L_{melt}$超过加热块长度时，会出现未完全熔化的“硬芯”，导致挤出不均匀或堵头。这就是为什么高速打印需要更长的加热区或更高的温度。

热损失主要通过三种途径：(1)向散热器的导热；(2)向环境的对流和辐射；(3)通过丝材的轴向导热。热管理（heat break）的设计就是为了最小化第三种损失：

$$\dot{Q}_{axial} = kA\frac{dT}{dx} \approx \frac{kA(T_{hot} - T_{cold})}{L_{heatbreak}}$$

通常使用低热导率材料（如不锈钢、钳合金）制作热管理。

**喷嘴流动**遵循Hagen-Poiseuille定律（假设牛顿流体）：

$$\Delta P = \frac{8 \mu L Q}{\pi r^4}$$

其中：
- $\Delta P$ = 压降 (Pa)
- $\mu$ = 动力粘度 (Pa·s)
- $L$ = 喷嘴长度 (m)
- $Q$ = 体积流率 (m³/s)
- $r$ = 喷嘴半径 (m)

然而，大多数热塑性聚合物呈现非牛顿流体特性，特别是剪切变稀。粘度与剪切速率的关系可用Power-law模型描述：

$$\mu(\dot{\gamma}) = K\dot{\gamma}^{n-1}$$

其中K是稠度系数，n是流动指数（n < 1表示剪切变稀）。对于大多数FDM材料，n在0.3-0.6之间。

考虑非牛顿效应后的压降修正为：

$$\Delta P = \frac{2KL}{r}\left(\frac{3n+1}{n}\right)^n\left(\frac{Q}{\pi r^3}\right)^n$$

这表明压降与流量的关系不再是线性的，而是幂次关系。这对于设计挤出系统和预测最大挤出速率具有重要意义。

温度对粘度的影响可用Williams-Landel-Ferry (WLF)方程描述：

$$\log\left(\frac{\mu(T)}{\mu(T_r)}\right) = -\frac{C_1(T-T_r)}{C_2+(T-T_r)}$$

其中$T_r$是参考温度，$C_1$、$C_2$是WLF常数。这解释了为什么温度的微小变化会显著影响挤出行为。

### 1.2.2 丝材膨胀与收缩

挤出的熔融材料会发生膨胀（die swell），膨胀比B定义为：

$$B = \frac{D_{extrudate}}{D_{nozzle}} = 1 + \frac{1}{2}\left(\frac{\tau_w}{\sigma_y}\right)^{0.5}$$

其中$\tau_w$是壁面剪切应力，$\sigma_y$是屈服应力。

Die swell的物理机制源于弹性回复。聚合物链在喷嘴内部受到剪切变形后储存了弹性能，离开喷嘴后这部分能量释放，导致径向膨胀。Weissenberg数可以表征这种弹性效应：

$$Wi = \lambda \dot{\gamma} = \lambda \frac{4Q}{\pi r^3}$$

其中$\lambda$是松弛时间。当Wi > 1时，弹性效应主导，die swell显著。

实际挤出宽度的预测需要考虑多个因素：

$$w_{actual} = D_{nozzle} \cdot B \cdot f_{stretch} \cdot f_{gravity}$$

其中：
- $f_{stretch} = (v_{print}/v_{exit})^{-0.5}$ 是拉伸因子
- $f_{gravity} = 1 + \frac{\rho g h^2}{8\sigma}$ 是重力下垂因子

这些因子解释了为什么实际挤出宽度通常是喷嘴直径的1.1-1.3倍。

冷却过程的体积收缩率：

$$\varepsilon_v = \alpha \cdot (T_{extrude} - T_{ambient}) + \beta \cdot \chi$$

其中：
- $\alpha$ = 热膨胀系数 (1/K)
- $\beta$ = 结晶收缩系数
- $\chi$ = 结晶度

收缩应力的积累是翁曲的主要原因。每一层的收缩都会在前一层中产生内应力。当积累应力超过床面附着力时：

$$\sigma_{accumulated} = E\alpha\Delta T \cdot n_{layers} > \tau_{adhesion}$$

就会发生翁曲。预防翁曲的策略包括：(1)加热床减小ΔT；(2)使用低收缩率材料；(3)优化零件取向减小截面积；(4)添加brim或raft增加附着面积。

### 1.2.3 层间结合模型

层间结合强度取决于分子链扩散和缠结，可用reptation理论描述：

$$\sigma_{bond} = \sigma_{bulk} \cdot \left(\frac{t_{contact}}{t_{reptation}}\right)^{1/4}$$

其中reptation时间：

$$t_{reptation} = \frac{\zeta N^3 b^2}{k_B T}$$

- $\zeta$ = 摩擦系数
- $N$ = 链段数
- $b$ = Kuhn长度
- $k_B$ = 玻尔兹曼常数

层间结合的微观过程可分为五个阶段：

1. **表面接触**：新挤出的熔融材料与已固化层接触
2. **表面润湿**：熔体在表面张力作用下铺展
3. **热激活**：已固化层的表层分子被重新加热至Tg以上
4. **分子扩散**：聚合物链跨过界面相互渗透
5. **缠结固化**：随着冷却，分子链缠结形成牢固结合

界面温度的演化可用半无限体热传导模型近似：

$$T_{interface}(t) = T_{new} - (T_{new} - T_{old})\cdot\text{erfc}\left(\frac{z}{2\sqrt{\alpha t}}\right)$$

其中erfc是互补误差函数。当$T_{interface} > T_g$的时间越长，结合强度越高。

扩散深度可用de Gennes的scaling理论估算：

$$\delta(t) \sim \left(\frac{Dt}{N}\right)^{1/4} \cdot N^{1/2}b$$

其中D是链段扩散系数。当$\delta$超过回转半径$R_g$时，才能形成有效的机械缠结。

温度对结合的影响通过Arrhenius关系描述：

$$D(T) = D_0 \exp\left(-\frac{E_a}{RT}\right)$$

结合强度的实验测量通常使用拉伸、剪切或剥离测试。结果表明，层间结合强度通常只有本体强度的20-80%。影响因素包括：

- **挤出温度**：温度每增加10°C，结合强度约增加10-15%
- **层厚**：较薄的层厚有利于热传递和重新加热
- **打印速度**：速度过快减少接触时间，不利于扩散
- **填充图案**：相邻线条的重叠程度影响接触面积

### 1.2.4 打印速度限制

最大打印速度受多个因素限制：

1. **熔化速率限制**：
   $$v_{max,melt} = \frac{\dot{Q}_{heater}}{\rho \cdot A_{filament} \cdot (c_p \Delta T + H_f)}$$

2. **挤出力限制**：
   $$v_{max,force} = \frac{F_{max} \cdot \pi r_{nozzle}^4}{8 \mu L A_{filament}}$$

3. **运动系统限制**：
   $$v_{max,motion} = \min(v_{max,x}, v_{max,y}, \sqrt{a_{max} \cdot r_{corner}})$$

实际最大速度：
$$v_{print,max} = \min(v_{max,melt}, v_{max,force}, v_{max,motion})$$

每个限制因素在不同情况下会成为瓶颈：

**熔化速率瓶颈**通常出现在：
- 大流量打印（厚层、宽线宽）
- 低温打印（ΔT较小）
- 高熔点材料（PC、Nylon）

解决方案：增加加热功率、提高温度、使用火山喷嘴（增加加热区长度）。

**挤出力瓶颈**常见于：
- 高粘度材料
- 长Bowden系统
- 小喷嘴直径（< 0.3mm）

解决方案：使用高扭矩挤出机、直驱系统、优化温度。

**运动系统瓶颈**主要影响：
- 小特征打印
- 高加速度要求
- 复杂路径

加速度限制由步进电机扭矩和惯性决定：

$$a_{max} = \frac{\tau_{motor} \cdot i_{reduction} \cdot \eta}{(m_{moving} + \frac{J_{rotor}}{r_{pulley}^2}) \cdot r_{pulley}}$$

其中$J_{rotor}$是转子转动惯量，η是传动效率。

速度波动对质量的影响可用脉动流量模型描述：

$$Q(t) = Q_0(1 + A\sin(\omega t))$$

其中A是波动幅度，ω是频率。这会导致表面波纹（ghosting/ringing），可通过输入整形（input shaping）抑制。

## 1.3 SLA/DLP光聚合动力学

光聚合3D打印通过紫外光引发液态树脂的聚合反应实现选择性固化。理解其反应动力学对于控制固化深度和精度至关重要。

光聚合技术的发展经历了多个阶段：从最早的点扫描SLA，到面曝光DLP，再到连续CLIP技术。每次技术迭代都是对光化学反应控制的深化理解。

光聚合的本质是将光子能量转化为化学键能。这个过程的量子效率Φ决定了能量利用率：

$$\Phi = \frac{\text{number of reacted molecules}}{\text{number of absorbed photons}}$$

对于高效光引发剂，Φ可以大于1（链式反应），但通常在0.1-0.5之间。这意味着大部分光能被转化为热能，需要考虑热效应。

### 1.3.1 光聚合反应机理

自由基光聚合包含三个步骤：

**引发（Initiation）**：
$$PI \xrightarrow{h\nu} PI^* \rightarrow R^\bullet$$

引发速率：
$$R_i = 2f\phi I_0 [PI] \left(1 - e^{-2.303\varepsilon[PI]z}\right)$$

其中：
- $f$ = 引发效率
- $\phi$ = 量子产率
- $I_0$ = 入射光强 (mW/cm²)
- $[PI]$ = 光引发剂浓度 (mol/L)
- $\varepsilon$ = 摩尔消光系数 (L/mol·cm)

光引发剂的选择至关重要。理想的光引发剂应具有：
- 在工作波长处有高吸收（ε > 100 L/mol·cm）
- 高量子产率（Φ > 0.3）
- 与树脂体系相容
- 存储稳定性

常用的光引发剂包括：
- Type I：裂解型（如DMPA、Irgacure 184）
- Type II：夺氢型（如二苯甲酮/胺类体系）

**增长（Propagation）**：
$$R_n^\bullet + M \xrightarrow{k_p} R_{n+1}^\bullet$$

增长速率：
$$R_p = k_p[M][R^\bullet]$$

**终止（Termination）**：
$$R_n^\bullet + R_m^\bullet \xrightarrow{k_t} P_{n+m}$$

终止速率：
$$R_t = 2k_t[R^\bullet]^2$$

### 1.3.2 固化深度方程

Jacob工作曲线描述固化深度与曝光剂量的关系：

$$C_d = D_p \ln\left(\frac{E}{E_c}\right)$$

其中：
- $C_d$ = 固化深度 (μm)
- $D_p$ = 透射深度 (μm)
- $E$ = 曝光剂量 (mJ/cm²)
- $E_c$ = 临界曝光剂量 (mJ/cm²)

透射深度由Beer-Lambert定律决定：

$$D_p = \frac{1}{2.303(\varepsilon_{PI}[PI] + \varepsilon_{resin}[resin])}$$

但实际情况更复杂。树脂的光学性质会随着固化发生变化：

$$\varepsilon(\alpha) = \varepsilon_0(1-\alpha) + \varepsilon_{polymer}\alpha$$

其中α是转化率。这种变化导致固化前沿不是理想的阶跃，而是渐变过渡。

横向固化宽度也遵循类似规律：

$$W_c = W_p \ln\left(\frac{E_{max}}{E_c}\right)$$

其中$W_p$是光束半宽，$E_{max}$是光束中心强度。这解释了为什么实际线宽大于光束直径。

### 1.3.3 氧阻聚效应

氧气作为自由基清除剂会抑制聚合：

$$R^\bullet + O_2 \xrightarrow{k_{O_2}} ROO^\bullet$$

氧阻聚层厚度：

$$\delta_{O_2} = \sqrt{\frac{D_{O_2}[O_2]}{k_{O_2}[R^\bullet]}}$$

其中$D_{O_2}$是氧气扩散系数（~10⁻⁵ cm²/s）。

CLIP技术利用氧阻聚创建"死区"实现连续打印：

$$h_{dead} = \sqrt{\frac{2D_{O_2}[O_2]_0}{R_i}}$$

### 1.3.4 像素尺寸与分辨率

DLP系统的理论分辨率：

$$\Delta x = \frac{L_{build}}{N_{pixels}}$$

实际分辨率受光散射影响：

$$PSF(r) = \frac{I_0}{2\pi\sigma^2} \exp\left(-\frac{r^2}{2\sigma^2}\right)$$

其中点扩散函数的标准差：

$$\sigma = \sqrt{\sigma_{optical}^2 + \sigma_{scatter}^2 + \sigma_{diffusion}^2}$$

## 1.4 SLS/SLM粉末烧结物理

选择性激光烧结/熔化技术通过高能激光束选择性加热粉末床，实现颗粒间的烧结或完全熔化。

### 1.4.1 激光-粉末相互作用

激光能量吸收遵循Beer-Lambert定律：

$$I(z) = I_0 (1-R) e^{-\alpha z}$$

其中反射率R与入射角相关（Fresnel方程）：

$$R = \frac{1}{2}\left[\frac{(n-1)^2 + k^2}{(n+1)^2 + k^2} + \frac{(n-1/\cos\theta)^2 + k^2}{(n+1/\cos\theta)^2 + k^2}\right]$$

有效吸收系数考虑多重散射：

$$\alpha_{eff} = \alpha_{bulk} \cdot \frac{1-\rho_{powder}}{\rho_{powder}} \cdot \frac{1}{1-R_{multiple}}$$

### 1.4.2 熔池动力学

熔池温度场由热传导方程描述：

$$\rho c_p \frac{\partial T}{\partial t} = \nabla \cdot (k\nabla T) + Q$$

移动热源的准稳态解（Rosenthal解）：

$$T(r) - T_0 = \frac{Q}{2\pi kr} \exp\left(-\frac{v(r+x)}{2\alpha}\right)$$

其中热扩散率：
$$\alpha = \frac{k}{\rho c_p}$$

熔池尺寸估算：

$$W_{melt} = 2\sqrt{\frac{2P}{\pi e \rho c_p v (T_m - T_0)}}$$

$$D_{melt} = \frac{P}{\pi k(T_m - T_0)}$$

### 1.4.3 烧结颈生长模型

两球烧结的颈部生长遵循Frenkel模型：

$$\left(\frac{x}{a}\right)^2 = \frac{3\gamma t}{2\eta a}$$

其中：
- $x$ = 烧结颈半径
- $a$ = 颗粒半径
- $\gamma$ = 表面张力
- $\eta$ = 粘度

对于晶体材料的扩散烧结（Coble模型）：

$$\left(\frac{x}{a}\right)^5 = \frac{40D_s\gamma\Omega t}{k_B T a^3}$$

其中$D_s$是表面扩散系数，$\Omega$是原子体积。

### 1.4.4 残余应力与变形

快速凝固产生的热应力：

$$\sigma_{thermal} = E\alpha(T_{solidus} - T_{ambient})$$

温度梯度引起的应力：

$$\sigma_{gradient} = \frac{E\alpha}{1-\nu} \int_0^L \frac{\partial T}{\partial z} dz$$

变形预测（简化梁模型）：

$$\delta = \frac{M L^2}{2EI}$$

其中弯矩$M = \sigma \cdot h \cdot t$。

## 1.5 精度、速度、成本三角关系

3D打印的三个核心指标——精度、速度、成本——存在内在的权衡关系。理解这种关系对于选择合适的技术和优化参数至关重要。

### 1.5.1 精度-速度权衡

打印精度与速度的关系可用以下模型描述：

$$\varepsilon = \varepsilon_0 + k_v \cdot v^n$$

其中：
- $\varepsilon$ = 总误差
- $\varepsilon_0$ = 静态误差（机械精度）
- $k_v$ = 速度相关系数
- $n$ = 指数（通常1.5-2.5）

动态误差来源：

1. **振动误差**：
   $$\varepsilon_{vibration} = \frac{F_{inertia}}{k_{stiffness}} = \frac{ma}{k}$$

2. **热误差**：
   $$\varepsilon_{thermal} = L \cdot \alpha \cdot \Delta T(v)$$
   
   其中温升与速度相关：
   $$\Delta T(v) = \frac{P_{motor}(v)}{\dot{m}_{coolant} c_p}$$

3. **控制误差**：
   $$\varepsilon_{control} = \frac{v \cdot T_{sample}}{2}$$

### 1.5.2 速度-成本模型

单位体积的打印成本：

$$C_{unit} = \frac{C_{machine}}{V_{lifetime}} + \frac{C_{material}}{U_{material}} + \frac{C_{labor} \cdot t_{print}}{V_{part}} + C_{energy}$$

打印时间与速度的关系：

$$t_{print} = \frac{V_{part}}{v_{deposit} \cdot A_{cross}} + t_{travel} + t_{setup}$$

吞吐量优化：

$$\text{Throughput} = \frac{V_{build} \cdot \rho_{packing}}{t_{print} + t_{post}}$$

其中打包密度$\rho_{packing}$取决于零件几何和排布算法。

### 1.5.3 精度-成本关系

实现更高精度的成本呈指数增长：

$$C_{machine}(\varepsilon) = C_0 \cdot \left(\frac{\varepsilon_0}{\varepsilon}\right)^\beta$$

其中$\beta$通常为2-3。

精度相关的运营成本：

1. **校准成本**：
   $$C_{calibration} = f_{calibration}(\varepsilon) \cdot t_{calibration} \cdot C_{labor}$$

2. **质检成本**：
   $$C_{QC} = P_{defect}(\varepsilon) \cdot C_{rework}$$
   
   缺陷率与精度的关系：
   $$P_{defect} = 1 - \exp\left(-\left(\frac{\sigma_{process}}{\text{tolerance}}\right)^2\right)$$

### 1.5.4 多目标优化

综合优化目标函数：

$$F = w_1 \cdot \frac{\varepsilon}{\varepsilon_{target}} + w_2 \cdot \frac{t_{print}}{t_{target}} + w_3 \cdot \frac{C_{total}}{C_{budget}}$$

约束条件：
- 精度约束：$\varepsilon \leq \varepsilon_{max}$
- 时间约束：$t_{print} \leq t_{deadline}$
- 成本约束：$C_{total} \leq C_{budget}$

Pareto前沿可通过多目标优化算法（如NSGA-II）求解。

### 1.5.5 技术选择决策矩阵

基于应用需求的技术选择：

```
应用场景          精度权重  速度权重  成本权重  推荐技术
原型验证          0.3      0.5      0.2      FDM/SLA
功能测试          0.5      0.2      0.3      SLA/SLS
批量生产          0.2      0.3      0.5      FDM/Binder
医疗植入物        0.8      0.1      0.1      SLM/EBM
艺术品            0.6      0.1      0.3      PolyJet/SLA
```

## 1.6 层厚与分辨率的理论极限

层厚是3D打印的基本参数，直接影响表面质量、打印时间和机械性能。理解其理论极限有助于优化打印策略。

### 1.6.1 阶梯效应与表面粗糙度

倾斜表面的阶梯误差：

$$e_{stair} = \frac{h}{2} \sin\theta$$

其中$h$是层厚，$\theta$是表面与水平面的夹角。

表面粗糙度Ra的理论值：

$$Ra = \frac{h}{4} |\cos\theta|$$

考虑材料流动和表面张力后的修正：

$$Ra_{actual} = Ra_{theoretical} \cdot f_{material}(\mu, \gamma)$$

### 1.6.2 最小层厚限制

不同技术的最小层厚受不同因素限制：

**FDM/FFF**：
- 机械限制：$h_{min} = \frac{p_{stepper}}{n_{microsteps} \cdot r_{reduction}}$
- 流动限制：$h_{min} = 0.04 \cdot d_{nozzle}$（经验值）
- 粘附限制：$h_{min} > h_{critical}$（取决于材料）

**SLA/DLP**：
- 光学限制：$h_{min} = D_p \cdot \ln(1 + \varepsilon_{threshold})$
- 机械限制：$h_{min} = \Delta z_{motor}$
- 剥离力限制：$F_{peel} = A_{cross} \cdot \sigma_{adhesion} < F_{max}$

**SLS/SLM**：
- 粉末粒径：$h_{min} = k \cdot D_{50}$（k = 1.5-3）
- 铺粉质量：$\rho_{layer} > 0.5 \cdot \rho_{tap}$
- 熔透深度：$h_{min} < D_{melt}$

### 1.6.3 自适应层厚算法

基于曲率的自适应层厚：

$$h(z) = h_{min} + (h_{max} - h_{min}) \cdot \exp\left(-\kappa^2/\kappa_0^2\right)$$

其中曲率：
$$\kappa = \frac{|f''(z)|}{(1 + f'(z)^2)^{3/2}}$$

误差约束下的最优层厚：

$$h_{opt} = \sqrt{\frac{2\varepsilon_{allowed}}{|\sin\theta \cdot \cos\theta|}}$$

### 1.6.4 各向异性与分辨率

3D打印的分辨率具有各向异性：

- **XY平面分辨率**：
  - FDM: $\Delta_{xy} = \max(d_{nozzle}, \Delta_{motor})$
  - SLA: $\Delta_{xy} = \max(d_{laser}, PSF_{width})$
  - DLP: $\Delta_{xy} = L_{build}/N_{pixels}$

- **Z轴分辨率**：
  - 通常优于XY：$\Delta_z < \Delta_{xy}/10$

分辨率张量表示：

$$R = \begin{bmatrix}
\Delta_x & 0 & 0 \\
0 & \Delta_y & 0 \\
0 & 0 & \Delta_z
\end{bmatrix}$$

有效各向同性分辨率：
$$\Delta_{iso} = (\Delta_x \cdot \Delta_y \cdot \Delta_z)^{1/3}$$

### 1.6.5 理论极限与实际限制

**物理极限**：

1. 分子尺度：$\Delta_{molecular} \approx 1$ nm（聚合物链尺寸）
2. 光学衍射：$\Delta_{diffraction} = 0.61\lambda/NA$（约200 nm@405nm）
3. 热扩散：$\Delta_{thermal} = 2\sqrt{\alpha t}$（约10 μm）

**实际限制因素**：

- 材料流变性
- 表面张力效应
- 重力变形
- 支撑结构需求
- 后处理收缩

**未来发展方向**：

- 双光子聚合：亚微米分辨率
- 连续液面生产（CLIP）：消除层间界面
- 体积3D打印：真正的三维成型

## 本章小结

本章系统介绍了3D打印技术的基础原理和数学模型，主要内容包括：

1. **技术分类体系**：七大类增材制造技术各有特点，选择需考虑精度、速度、成本和材料需求
2. **FDM/FFF原理**：掌握了挤出过程的热力学模型、流变学分析和层间结合机理
3. **光聚合动力学**：理解了SLA/DLP的光化学反应、固化深度控制和分辨率限制
4. **粉末烧结物理**：分析了激光-粉末相互作用、熔池动力学和残余应力形成
5. **性能权衡关系**：建立了精度-速度-成本的定量关系模型
6. **分辨率极限**：探讨了不同技术的理论极限和实际限制因素

关键公式汇总：

- Hagen-Poiseuille流动：$\Delta P = \frac{8 \mu L Q}{\pi r^4}$
- Jacob固化深度：$C_d = D_p \ln(E/E_c)$
- Rosenthal温度场：$T(r) - T_0 = \frac{Q}{2\pi kr} \exp(-\frac{v(r+x)}{2\alpha})$
- 阶梯误差：$e_{stair} = \frac{h}{2} \sin\theta$
- 精度-速度关系：$\varepsilon = \varepsilon_0 + k_v \cdot v^n$

## 练习题

### 基础题

**习题1.1** FDM打印机使用直径1.75mm的PLA丝材，喷嘴直径0.4mm，熔融段长度10mm。若PLA熔体粘度为200 Pa·s，计算在体积流率Q = 10 mm³/s时的压降。

<details>
<summary>提示</summary>
使用Hagen-Poiseuille方程，注意单位转换。
</details>

<details>
<summary>答案</summary>

将参数代入Hagen-Poiseuille方程：
- r = 0.2 mm = 2×10⁻⁴ m
- L = 10 mm = 0.01 m  
- Q = 10 mm³/s = 10⁻⁸ m³/s
- μ = 200 Pa·s

$$\Delta P = \frac{8 \times 200 \times 0.01 \times 10^{-8}}{\pi \times (2 \times 10^{-4})^4}$$

$$\Delta P = \frac{1.6 \times 10^{-8}}{3.14 \times 1.6 \times 10^{-14}} = 3.18 \times 10^5 \text{ Pa} = 318 \text{ kPa}$$

这个压降需要由挤出机构提供相应的推力。
</details>

**习题1.2** DLP打印机使用405nm紫外光，树脂的透射深度Dp = 150 μm，临界曝光剂量Ec = 10 mJ/cm²。要实现100 μm的固化深度，需要多少曝光剂量？

<details>
<summary>提示</summary>
使用Jacob工作曲线方程。
</details>

<details>
<summary>答案</summary>

根据Jacob方程：$C_d = D_p \ln(E/E_c)$

代入已知参数：
$$100 = 150 \ln(E/10)$$

$$\ln(E/10) = 100/150 = 0.667$$

$$E/10 = e^{0.667} = 1.948$$

$$E = 19.48 \text{ mJ/cm}^2$$

因此需要约19.5 mJ/cm²的曝光剂量。
</details>

**习题1.3** SLS系统使用功率P = 50W的激光，扫描速度v = 1000 mm/s，材料熔点Tm = 180°C，环境温度T0 = 25°C。假设材料热导率k = 0.2 W/(m·K)，估算熔池深度。

<details>
<summary>提示</summary>
使用简化的熔池深度公式。
</details>

<details>
<summary>答案</summary>

使用熔池深度估算公式：
$$D_{melt} = \frac{P}{\pi k(T_m - T_0)}$$

代入参数：
$$D_{melt} = \frac{50}{\pi \times 0.2 \times (180 - 25)}$$

$$D_{melt} = \frac{50}{3.14 \times 0.2 \times 155} = \frac{50}{97.34} = 0.514 \text{ mm}$$

熔池深度约为514 μm，这决定了可用的最大层厚。
</details>

**习题1.4** 计算45°倾斜表面使用0.2mm层厚打印时的理论表面粗糙度Ra。

<details>
<summary>提示</summary>
使用表面粗糙度公式Ra = h|cosθ|/4。
</details>

<details>
<summary>答案</summary>

根据公式：
$$Ra = \frac{h}{4} |\cos\theta|$$

代入h = 0.2 mm，θ = 45°：
$$Ra = \frac{0.2}{4} \times |\cos(45°)|$$

$$Ra = 0.05 \times 0.707 = 0.0354 \text{ mm} = 35.4 \text{ μm}$$

理论表面粗糙度为35.4 μm。
</details>

### 挑战题

**习题1.5** 某FDM打印机的最大挤出速率为15 mm³/s，喷嘴直径0.6mm，打印速度60 mm/s。计算：(a) 最大可用层厚；(b) 若使用0.3mm层厚，最大打印速度是多少？考虑挤出宽度为喷嘴直径的1.2倍。

<details>
<summary>提示</summary>
体积流率 = 层厚 × 挤出宽度 × 打印速度。
</details>

<details>
<summary>答案</summary>

(a) 挤出宽度w = 0.6 × 1.2 = 0.72 mm

根据体积守恒：
$$Q_{max} = h \times w \times v$$

$$15 = h \times 0.72 \times 60$$

$$h = \frac{15}{0.72 \times 60} = \frac{15}{43.2} = 0.347 \text{ mm}$$

最大可用层厚约为0.35 mm。

(b) 使用h = 0.3 mm时：
$$15 = 0.3 \times 0.72 \times v_{max}$$

$$v_{max} = \frac{15}{0.3 \times 0.72} = \frac{15}{0.216} = 69.4 \text{ mm/s}$$

最大打印速度约为69.4 mm/s。
</details>

**习题1.6** 设计一个自适应层厚算法，使得表面阶梯误差始终小于0.05mm。模型表面角度在0°到75°之间变化，可用层厚范围0.1-0.3mm。推导层厚与表面角度的关系式。

<details>
<summary>提示</summary>
从阶梯误差公式出发，求解满足误差约束的层厚。
</details>

<details>
<summary>答案</summary>

阶梯误差公式：$e_{stair} = \frac{h}{2} \sin\theta$

要求：$e_{stair} < 0.05$ mm

因此：$h < \frac{0.1}{\sin\theta}$

同时考虑层厚范围限制：
$$h(\theta) = \begin{cases}
0.3 \text{ mm} & \text{if } \sin\theta < 0.333 (\theta < 19.5°) \\
\frac{0.1}{\sin\theta} & \text{if } 0.333 \leq \sin\theta \leq 1 \\
0.1 \text{ mm} & \text{if } \frac{0.1}{\sin\theta} < 0.1
\end{cases}$$

简化为：
$$h(\theta) = \max\left(0.1, \min\left(0.3, \frac{0.1}{\sin\theta}\right)\right)$$

这个算法确保阶梯误差始终小于0.05mm，同时满足打印机的层厚限制。
</details>

**习题1.7** 光聚合3D打印中，树脂的吸光系数ε = 0.01 μm⁻¹，光引发剂浓度[PI] = 0.02 mol/L。若要控制固化深度在200±10 μm范围内，曝光剂量的容差是多少？假设Dp = 100 μm，Ec = 8 mJ/cm²。

<details>
<summary>提示</summary>
对Jacob方程求微分，分析灵敏度。
</details>

<details>
<summary>答案</summary>

从Jacob方程：$C_d = D_p \ln(E/E_c)$

对E求导：
$$\frac{dC_d}{dE} = \frac{D_p}{E}$$

在Cd = 200 μm处：
$$200 = 100 \ln(E/8)$$
$$\ln(E/8) = 2$$
$$E = 8e^2 = 59.1 \text{ mJ/cm}^2$$

灵敏度：
$$\frac{dC_d}{dE} = \frac{100}{59.1} = 1.69 \text{ μm/(mJ/cm}^2\text{)}$$

要控制ΔCd = ±10 μm：
$$\Delta E = \frac{\Delta C_d}{dC_d/dE} = \frac{10}{1.69} = 5.9 \text{ mJ/cm}^2$$

因此曝光剂量应控制在59.1 ± 5.9 mJ/cm²范围内，相对容差约±10%。
</details>

**习题1.8** 某打印服务需要在精度≤0.1mm、成本≤$50/kg、速度≥20 cm³/h的约束下选择技术。已知各技术参数如题干所述，用线性规划方法确定可行技术集合。若客户最看重精度（权重0.6），速度次之（0.3），成本最后（0.1），推荐哪种技术？

<details>
<summary>提示</summary>
建立约束不等式组，计算加权得分。
</details>

<details>
<summary>答案</summary>

根据1.1.2节的性能指标表，检查约束条件：

精度≤100μm的技术：SLA, DLP, SLM, PolyJet
成本≤$50/kg的技术：FDM/FFF, SLS (部分材料)
速度≥20 cm³/h的技术：FDM/FFF, DLP, SLS

同时满足三个约束的可行集合：无

放宽约束重新分析：
- SLA: 精度25-100μm (✓), 成本50-200$/kg (边界), 速度5-50 cm³/h (部分✓)
- DLP: 精度35-100μm (✓), 成本50-200$/kg (边界), 速度10-80 cm³/h (部分✓)

计算归一化得分（0-1scale）：
- SLA: 精度0.9, 速度0.4, 成本0.5
  加权得分 = 0.6×0.9 + 0.3×0.4 + 0.1×0.5 = 0.71
  
- DLP: 精度0.8, 速度0.6, 成本0.5
  加权得分 = 0.6×0.8 + 0.3×0.6 + 0.1×0.5 = 0.71

SLA和DLP得分相近，考虑到DLP速度更快且批量生产能力更强，推荐DLP技术。
</details>

## 常见陷阱与错误 (Gotchas)

### 材料选择误区

1. **盲目追求低成本材料**：便宜的丝材可能含有杂质，导致喷嘴堵塞和打印失败率上升
2. **忽视材料存储条件**：吸湿性材料（如尼龙、PVA）未密封保存会严重影响打印质量
3. **混用不兼容材料**：某些材料组合会产生化学反应或热膨胀系数差异过大

### 参数设置陷阱

1. **过高的打印速度**：超过熔化速率限制会导致欠挤出和层间结合不良
2. **层厚与喷嘴直径不匹配**：层厚通常应在喷嘴直径的25%-75%范围内
3. **忽视回抽设置**：不当的回抽会导致拉丝或断料
4. **首层设置不当**：首层过高导致附着力不足，过低导致喷嘴刮擦

### 机械校准错误

1. **Z轴偏移未校准**：导致首层问题和整体尺寸偏差
2. **挤出倍率(E-steps)错误**：导致系统性的过挤出或欠挤出
3. **皮带张力不一致**：造成不同方向的精度差异
4. **热床不平整**：局部区域打印质量差异

### 切片软件误用

1. **支撑生成过度或不足**：浪费材料或导致打印失败
2. **填充率设置不当**：影响强度和打印时间的平衡
3. **忽视打印方向优化**：影响强度、精度和支撑需求
4. **壁厚设置错误**：薄壁结构可能无法打印

### 后处理失误

1. **过早移除支撑**：模型未完全冷却可能变形
2. **化学处理过度**：丙酮熏蒸时间过长会损失细节
3. **打磨方向错误**：垂直于层纹方向打磨会加重层纹
4. **固化不充分**（光敏树脂）：影响最终强度和尺寸稳定性

## 最佳实践检查清单

### 打印前准备

- [ ] 检查模型水密性和法线方向
- [ ] 优化打印方向以减少支撑需求
- [ ] 验证壁厚满足最小要求（≥2倍喷嘴直径）
- [ ] 检查模型尺寸是否超出打印范围
- [ ] 确认材料干燥状态（尤其是尼龙、PVA）
- [ ] 清洁打印平台并确保调平
- [ ] 检查喷嘴无堵塞

### 参数优化

- [ ] 层厚设置在喷嘴直径的25%-75%范围
- [ ] 打印温度在材料推荐范围内
- [ ] 首层速度降低到正常速度的30%-50%
- [ ] 首层高度适当增加（通常120%-150%）
- [ ] 外壁速度低于填充速度以提高表面质量
- [ ] 回抽距离和速度针对材料优化
- [ ] 冷却风扇设置适合材料特性

### 质量控制

- [ ] 首层打印时密切观察附着情况
- [ ] 定期检查层间结合质量
- [ ] 监控挤出一致性
- [ ] 检查是否有翘曲迹象
- [ ] 验证关键尺寸精度
- [ ] 记录成功的参数组合
- [ ] 建立材料-参数数据库

### 维护计划

- [ ] 每周清洁喷嘴和挤出机构
- [ ] 每月检查皮带张力和滑轮
- [ ] 每季度润滑直线轴承和丝杠
- [ ] 每半年校准挤出倍率
- [ ] 定期更换易损件（PTFE管、喷嘴）
- [ ] 保持固件更新
- [ ] 记录维护日志和故障历史

### 安全规范

- [ ] 确保通风良好（特别是ABS、树脂打印）
- [ ] 佩戴适当的个人防护装备
- [ ] 热床和喷嘴冷却后再进行维护
- [ ] 正确处置废料和化学品
- [ ] 设置烟雾报警器和灭火器
- [ ] 了解材料的MSDS信息
- [ ] 建立紧急处理程序
