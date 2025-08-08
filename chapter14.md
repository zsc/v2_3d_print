# 第14章：物理后处理工艺

## 开篇导言

3D打印完成后的物理后处理是将原始打印件转化为最终成品的关键环节。本章深入探讨各类后处理技术的物理化学原理，建立定量分析模型，为工艺参数优化提供理论基础。我们将从支撑去除的力学分析开始，经过表面处理的材料去除机制，深入化学平滑的扩散动力学，探索热处理的相变理论，最后建立完整的质量评估体系。

## 14.1 支撑去除策略与工具

支撑结构的去除看似简单，实则涉及复杂的力学问题。不当的去除方式可能导致零件损伤、表面缺陷甚至功能失效。

### 14.1.1 支撑断裂力学模型

支撑与主体的连接可视为预制裂纹的断裂问题。根据线弹性断裂力学(LEFM)，支撑断裂的临界载荷为：

$$F_c = \frac{K_{IC} \cdot A}{\sqrt{\pi a} \cdot Y}$$

其中：
- $K_{IC}$：材料断裂韧性 (MPa·√m)
- $A$：支撑接触面积 (mm²)
- $a$：等效裂纹长度 (mm)
- $Y$：几何形状因子（典型值1.0-1.5）

对于FDM打印的层间结合，断裂韧性与层间结合强度相关：

$$K_{IC} = \sigma_b \sqrt{\pi a_{eff}} \cdot f(\theta)$$

其中$\sigma_b$为层间拉伸强度，$f(\theta)$为打印角度修正函数。

### 14.1.2 去除力的优化分布

为最小化零件损伤，需优化施力点和方向。采用有限元分析可得应力集中系数：

$$K_t = \frac{\sigma_{max}}{\sigma_{nom}} = 1 + 2\sqrt{\frac{a}{\rho}}$$

其中$\rho$为支撑根部圆角半径。通过增大$\rho$可显著降低应力集中。

剪切去除相比拉伸去除的优势在于：
1. 剪切强度约为拉伸强度的0.6-0.7倍
2. 剪切变形更加局部化，减少对主体的影响

### 14.1.3 工具选择与操作参数

不同工具的去除机制：

**手工工具**（钳子、刀具）：
- 集中载荷，易产生应力集中
- 适用力范围：5-50 N
- 控制精度：±2 mm

**超声切割**：
- 振动频率：20-40 kHz
- 振幅：10-50 μm
- 切割速度与振幅关系：$v_c = k \cdot A \cdot f^{0.5}$

**热切割**（热刀、激光）：
- 温度需控制在$T_g < T < T_m$
- 热影响区(HAZ)宽度：$\delta = 2\sqrt{\alpha t}$
- 其中$\alpha$为热扩散系数，$t$为加热时间

## 14.2 表面处理：打磨、喷砂、抛光

3D打印件的表面粗糙度主要源于层纹效应和支撑痕迹。表面处理通过材料去除或重分布实现光滑化。

### 14.2.1 表面粗糙度的定量描述

层纹造成的理论粗糙度：

$$R_a = \frac{h}{4} \cdot \left|1 - \cos\theta\right|$$

其中$h$为层高，$\theta$为表面与构建方向夹角。

实际表面轮廓可用Fourier级数展开：

$$z(x) = \sum_{n=1}^{\infty} A_n \sin\left(\frac{2\pi n x}{\lambda}\right) + B_n \cos\left(\frac{2\pi n x}{\lambda}\right)$$

功率谱密度(PSD)描述不同频率成分的贡献：

$$S(f) = \lim_{L \to \infty} \frac{1}{L} |Z(f)|^2$$

### 14.2.2 机械打磨的材料去除模型

打磨过程遵循Preston方程：

$$\frac{dh}{dt} = K_p \cdot P \cdot v$$

其中：
- $K_p$：Preston系数 (m²/N)
- $P$：接触压力 (Pa)
- $v$：相对速度 (m/s)

磨粒尺寸与去除率的关系：

$$MRR = C \cdot d_g^{1.5} \cdot P^{0.75} \cdot v^{0.85}$$

不同目数砂纸的特性：
- 180目：$d_g \approx 82μm$，初步整平
- 400目：$d_g \approx 35μm$，去除层纹
- 800目：$d_g \approx 22μm$，精细打磨
- 2000目：$d_g \approx 10μm$，镜面预处理

### 14.2.3 喷砂工艺参数优化

喷砂的材料去除基于颗粒冲击侵蚀：

$$E = K \cdot \rho_p \cdot v_p^n \cdot d_p^m \cdot \sin^q\alpha$$

其中：
- $\rho_p$：磨料密度
- $v_p$：颗粒速度
- $d_p$：颗粒直径
- $\alpha$：冲击角度
- $n \approx 2.3-2.5$，$m \approx 0.5$，$q \approx 1.5-2$

最优冲击角度：
- 脆性材料：$\alpha_{opt} = 90°$
- 韧性材料：$\alpha_{opt} = 15-30°$

喷砂均匀性的统计控制：

$$CV = \frac{\sigma_h}{\bar{h}} < 0.1$$

其中CV为变异系数，要求小于10%。

### 14.2.4 抛光的微观机制

机械化学抛光(CMP)同时涉及机械去除和化学反应：

$$R_{total} = R_{mech} + R_{chem} + R_{synergy}$$

抛光液中颗粒的Stokes沉降速度：

$$v_s = \frac{2(\rho_p - \rho_f)gr^2}{9\mu}$$

需保证$v_s < v_{flow}$以维持悬浮状态。

表面光洁度演化模型：

$$\frac{dR_a}{dt} = -k \cdot R_a^n$$

积分得：$$R_a(t) = \left[R_a^{1-n}(0) - k(1-n)t\right]^{\frac{1}{1-n}}$$

典型参数：$n \approx 1.5$，$k \approx 0.01-0.1$ min⁻¹

## 14.3 化学平滑动力学模型

化学平滑利用溶剂对聚合物的部分溶解和重新沉积，实现表面的分子级平滑。这一过程涉及复杂的传质、扩散和相变现象。

### 14.3.1 溶剂-聚合物相互作用理论

Flory-Huggins理论描述混合自由能：

$$\Delta G_m = RT\left[\frac{\phi_1}{V_1}\ln\phi_1 + \frac{\phi_2}{V_2}\ln\phi_2 + \chi\phi_1\phi_2\right]$$

其中：
- $\phi_i$：组分i的体积分数
- $V_i$：摩尔体积
- $\chi$：Flory-Huggins相互作用参数

溶解度参数匹配原则：

$$\chi = \frac{V_s}{RT}(\delta_p - \delta_s)^2$$

当$|\delta_p - \delta_s| < 2$ (MPa)^{1/2}时，溶剂对聚合物有良好溶解性。

### 14.3.2 蒸汽平滑的传质模型

蒸汽相平滑过程包含三个步骤：
1. 溶剂蒸汽扩散到表面
2. 表面溶解形成凝胶层
3. 表面张力驱动的流平

扩散控制的吸收速率：

$$j = k_m(C_{\infty} - C_s)$$

其中传质系数：$$k_m = \frac{Sh \cdot D}{L} = \frac{2.0 + 0.6Re^{1/2}Sc^{1/3} \cdot D}{L}$$

凝胶层厚度演化：

$$\frac{\partial h_g}{\partial t} = D_{eff}\frac{\partial^2 C}{\partial z^2} - v_r$$

其中$v_r$为回流速度。

### 14.3.3 表面流平的流体力学

表面张力驱动的流动遵循thin film方程：

$$\frac{\partial h}{\partial t} = -\nabla \cdot \left[\frac{h^3}{3\mu}\nabla(\gamma\nabla^2h)\right]$$

特征流平时间：

$$\tau = \frac{\mu L^4}{\gamma h^3}$$

对于正弦波纹$h = h_0 + A\sin(2\pi x/\lambda)$，振幅衰减：

$$A(t) = A_0 \exp\left(-\frac{16\pi^4\gamma h_0^3}{3\mu\lambda^4}t\right)$$

短波长波纹衰减更快，解释了化学平滑的选择性。

### 14.3.4 工艺参数优化

最优暴露时间由两个竞争过程决定：
- 溶解深度：$\delta_d = 2\sqrt{D_{eff} \cdot t}$
- 流平程度：$S = 1 - \exp(-t/\tau)$

目标函数：$$J = w_1 \cdot S - w_2 \cdot \delta_d/h_{layer}$$

典型参数范围：
- 温度：$T = T_g - 20°C$ 至 $T_g + 10°C$
- 蒸汽浓度：20-80% 饱和度
- 处理时间：30s - 5min
- 样品旋转：5-20 rpm（确保均匀性）

## 14.4 退火与应力消除

3D打印过程中的快速冷却导致残余应力累积，影响尺寸稳定性和力学性能。退火处理通过控制的热循环实现应力松弛和结晶度调控。

### 14.4.1 残余应力的形成机制

打印过程中的热应力：

$$\sigma_{thermal} = E \cdot \alpha \cdot \Delta T \cdot f(\xi)$$

其中约束函数$f(\xi)$取决于几何约束程度，完全约束时$f=1$。

层间应力分布（基于经典层合板理论）：

$$\sigma_z = \sum_{k=1}^{n} E_k \alpha_k (T_k - T_{ref}) \cdot H(z-z_k)$$

其中$H$为Heaviside阶跃函数。

翘曲变形的Timoshenko双金属片模型：

$$\kappa = \frac{6(\alpha_1 - \alpha_2)\Delta T(1+m)^2}{h[3(1+m)^2 + (1+mn)(m^2 + 1/mn)]}$$

其中$m = h_1/h_2$，$n = E_1/E_2$。

### 14.4.2 应力松弛的粘弹性模型

Maxwell模型描述应力松弛：

$$\sigma(t) = \sigma_0 \exp(-t/\tau_r)$$

松弛时间的Arrhenius关系：

$$\tau_r = \tau_0 \exp\left(\frac{E_a}{RT}\right)$$

对于半结晶聚合物，采用KWW拉伸指数：

$$\sigma(t) = \sigma_0 \exp\left[-\left(\frac{t}{\tau_r}\right)^\beta\right]$$

其中$\beta = 0.3-0.7$反映松弛时间分布的宽度。

### 14.4.3 结晶动力学与热处理

等温结晶的Avrami方程：

$$X_c(t) = 1 - \exp(-K t^n)$$

其中：
- $X_c$：结晶度
- $K$：结晶速率常数
- $n$：Avrami指数（1-4，取决于成核和生长机制）

非等温结晶的Ozawa修正：

$$X_c(T) = 1 - \exp\left[-\frac{K(T)}{\beta^m}\right]$$

其中$\beta$为冷却速率。

二次结晶过程：

$$X_c^{II}(t) = X_c^{\infty}[1 - \exp(-k_2 t)]$$

### 14.4.4 退火工艺优化策略

多段退火程序设计：

**预热段**：$T_1 = T_g - 30°C$，$t_1 = L/10$ min
- 目的：均匀化温度场
- 升温速率：< 5°C/min

**主退火段**：$T_2 = T_g + (10-20)°C$，$t_2$由应力松弛要求决定
- 应力降低：$\sigma/\sigma_0 = \exp(-t_2/\tau_r)$
- 目标：$\sigma/\sigma_0 < 0.1$

**结晶段**（仅对半结晶材料）：$T_3 = T_{c,max}$，$t_3$由目标结晶度决定
- $T_{c,max} = (T_g + T_m)/2$（最大结晶速率温度）

**冷却段**：控制冷却防止新应力
- 冷却速率：< 2°C/min
- 可采用阶梯冷却减少应力

尺寸变化预测：

$$\Delta L/L = \alpha_{eff}(T_{anneal} - T_{room}) + \epsilon_{relax} + \epsilon_{crystal}$$

其中：
- $\epsilon_{relax} = -\sigma_0/E \cdot [1-\exp(-t/\tau_r)]$
- $\epsilon_{crystal} = (1/\rho_c - 1/\rho_a) \cdot \Delta X_c$

## 14.5 涂装与电镀工艺

表面涂层不仅提供美观效果，还能赋予功能性（导电、防腐、生物相容等）。涂层质量取决于基材预处理、涂层材料选择和工艺控制。

### 14.5.1 表面能与润湿理论

Young方程描述接触角：

$$\cos\theta = \frac{\gamma_{SV} - \gamma_{SL}}{\gamma_{LV}}$$

Wenzel模型考虑粗糙度影响：

$$\cos\theta_W = r \cdot \cos\theta_Y$$

其中$r$为粗糙度因子（实际面积/投影面积）。

Cassie-Baxter模型（复合表面）：

$$\cos\theta_{CB} = f_1\cos\theta_1 + f_2\cos\theta_2$$

涂层附着功：

$$W_a = \gamma_L(1 + \cos\theta)$$

临界表面张力（Zisman plot）：
$$\cos\theta = 1 - \beta(\gamma_L - \gamma_c)$$

### 14.5.2 底漆与表面活化

化学活化（火焰、等离子、臭氧）：
- 增加极性基团密度：$\rho_{OH} = \rho_0[1 - \exp(-kt)]$
- 表面能增加：$\Delta\gamma = \gamma_p^{new} - \gamma_p^{old}$

底漆层厚度优化：

$$h_{primer} = \left(\frac{3\eta v R}{\gamma \cos\theta}\right)^{1/3}$$

其中$v$为涂布速度，$R$为特征尺寸。

### 14.5.3 喷涂动力学与雾化

喷嘴雾化的Rayleigh-Plateau不稳定性：

$$\lambda_{max} = 2\pi\sqrt{2}r_j$$

液滴尺寸分布（Rosin-Rammler）：

$$F(d) = 1 - \exp\left[-\left(\frac{d}{d_0}\right)^n\right]$$

Sauter平均直径：

$$d_{32} = \frac{\sum n_i d_i^3}{\sum n_i d_i^2}$$

液滴撞击与铺展：

Weber数：$We = \frac{\rho v^2 D}{\sigma}$
Reynolds数：$Re = \frac{\rho v D}{\mu}$

最大铺展直径：

$$\beta_{max} = \frac{D_{max}}{D_0} = \sqrt{\frac{We + 12}{3(1 - \cos\theta) + 4We/\sqrt{Re}}}$$

### 14.5.4 电镀的电化学基础

Faraday定律（镀层厚度）：

$$h = \frac{M \cdot I \cdot t}{n \cdot F \cdot \rho \cdot A} \cdot \eta_c$$

其中：
- $M$：摩尔质量
- $I$：电流
- $n$：电子转移数
- $F$：Faraday常数
- $\eta_c$：电流效率

Wagner数（厚度均匀性）：

$$Wa = \frac{RT\kappa}{nF\alpha i_0 L}$$

$Wa > 1$时镀层均匀性好。

极化曲线（Butler-Volmer）：

$$i = i_0\left[\exp\left(\frac{\alpha nF\eta}{RT}\right) - \exp\left(-\frac{(1-\alpha)nF\eta}{RT}\right)\right]$$

扩散控制时的极限电流：

$$i_L = \frac{nFDC_b}{\delta}$$

### 14.5.5 固化动力学

UV固化（自由基聚合）：

$$R_p = k_p[M]\sqrt{\frac{2f\Phi I_a}{k_t}}$$

其中：
- $\Phi$：量子产率
- $I_a$：吸收光强
- $f$：引发效率

热固化（环氧体系）的Kamal模型：

$$\frac{d\alpha}{dt} = (k_1 + k_2\alpha^m)(1-\alpha)^n$$

玻璃化转变的DiBenedetto方程：

$$\frac{T_g - T_{g0}}{T_{g\infty} - T_{g0}} = \frac{\lambda\alpha}{1 - (1-\lambda)\alpha}$$

## 14.6 机械性能测试标准

后处理对机械性能的影响需要通过标准化测试评估。理解测试原理和数据分析方法对工艺优化至关重要。

### 14.6.1 拉伸测试与各向异性

标准试样（ASTM D638/ISO 527）的应力-应变关系：

$$\sigma = E\epsilon \quad (\epsilon < \epsilon_y)$$

屈服后的Ramberg-Osgood模型：

$$\epsilon = \frac{\sigma}{E} + K\left(\frac{\sigma}{\sigma_y}\right)^n$$

层间结合强度的Tsai-Hill失效准则：

$$\left(\frac{\sigma_1}{X}\right)^2 - \frac{\sigma_1\sigma_2}{X^2} + \left(\frac{\sigma_2}{Y}\right)^2 + \left(\frac{\tau_{12}}{S}\right)^2 = 1$$

各向异性比：

$$r_{aniso} = \frac{\sigma_{0°}}{\sigma_{90°}}$$

典型值：FDM打印件$r_{aniso} = 1.5-3.0$

### 14.6.2 冲击韧性与断裂机制

Charpy/Izod冲击能量：

$$E_{impact} = mgh_1 - mgh_2$$

断裂韧性的J积分方法：

$$J = \int_{\Gamma} \left(W dy - T_i \frac{\partial u_i}{\partial x}ds\right)$$

其中$W$为应变能密度，$T_i$为牵引力向量。

动态断裂韧性的速率依赖性：

$$K_{Id} = K_{IC}\left(1 + \left(\frac{\dot{a}}{C}\right)^m\right)$$

断面分析的分形维数：

$$D_f = \lim_{\epsilon \to 0} \frac{\log N(\epsilon)}{\log(1/\epsilon)}$$

粗糙断面：$D_f = 2.2-2.5$
光滑断面：$D_f \approx 2.0$

### 14.6.3 疲劳性能评估

S-N曲线的Basquin关系：

$$\sigma_a = \sigma_f'(2N_f)^b$$

其中$b \approx -0.05$ 至 $-0.12$。

裂纹扩展的Paris定律：

$$\frac{da}{dN} = C(\Delta K)^m$$

应力强度因子范围：

$$\Delta K = Y\sigma\sqrt{\pi a}$$

疲劳寿命预测（Miner准则）：

$$D = \sum_{i=1}^{k} \frac{n_i}{N_i} = 1$$

### 14.6.4 蠕变与长期性能

蠕变的Andrade模型：

$$\epsilon(t) = \epsilon_0 + \beta t^{1/3} + \dot{\epsilon}_s t$$

时间-温度叠加（WLF方程）：

$$\log a_T = \frac{-C_1(T - T_r)}{C_2 + (T - T_r)}$$

标准值：$C_1 = 17.44$，$C_2 = 51.6K$（对$T_r = T_g$）

加速老化的Arrhenius模型：

$$t_{service} = t_{test} \exp\left[\frac{E_a}{R}\left(\frac{1}{T_{service}} - \frac{1}{T_{test}}\right)\right]$$

### 14.6.5 统计质量控制

Weibull分布描述强度分散性：

$$P_f = 1 - \exp\left[-\left(\frac{\sigma}{\sigma_0}\right)^m\right]$$

其中$m$为Weibull模数（材料均匀性指标）。

过程能力指数：

$$C_p = \frac{USL - LSL}{6\sigma}$$

$$C_{pk} = \min\left(\frac{USL - \mu}{3\sigma}, \frac{\mu - LSL}{3\sigma}\right)$$

要求：$C_{pk} > 1.33$（4σ质量）

控制图的控制限：

$$UCL = \bar{X} + 3\frac{\bar{R}}{d_2}$$
$$LCL = \bar{X} - 3\frac{\bar{R}}{d_2}$$

其中$d_2$为与样本量相关的常数。

## 本章小结

物理后处理是3D打印工艺链的关键环节，直接决定最终产品的表面质量、尺寸精度和机械性能。本章建立了各类后处理技术的定量分析框架：

**关键公式汇总**：

1. **支撑去除力学**：$F_c = \frac{K_{IC} \cdot A}{\sqrt{\pi a} \cdot Y}$
2. **表面粗糙度演化**：$R_a(t) = [R_a^{1-n}(0) - k(1-n)t]^{1/(1-n)}$
3. **化学平滑流平时间**：$\tau = \frac{\mu L^4}{\gamma h^3}$
4. **应力松弛**：$\sigma(t) = \sigma_0 \exp(-t/\tau_r)$
5. **涂层附着功**：$W_a = \gamma_L(1 + \cos\theta)$
6. **电镀厚度**：$h = \frac{M \cdot I \cdot t}{n \cdot F \cdot \rho \cdot A} \cdot \eta_c$
7. **疲劳寿命**：$\frac{da}{dN} = C(\Delta K)^m$
8. **Weibull可靠性**：$P_f = 1 - \exp[-(σ/σ_0)^m]$

**工艺参数优化原则**：
- 支撑去除：最小化应力集中，优选剪切模式
- 表面处理：逐级细化，控制材料去除率
- 化学平滑：平衡流平效果与尺寸损失
- 退火处理：多段程序，控制升降温速率
- 涂装电镀：表面活化，优化附着性
- 性能测试：统计控制，确保一致性

## 练习题

### 基础题

**习题14.1** 一个FDM打印的PLA零件，支撑接触面积为4 mm²，材料断裂韧性$K_{IC} = 2.5$ MPa·√m，等效裂纹长度$a = 0.2$ mm。计算去除支撑所需的临界力（假设形状因子$Y = 1.2$）。

<details>
<summary>提示</summary>
使用支撑断裂的临界载荷公式，注意单位换算。
</details>

<details>
<summary>答案</summary>

$$F_c = \frac{K_{IC} \cdot A}{\sqrt{\pi a} \cdot Y} = \frac{2.5 \times 10^6 \times 4 \times 10^{-6}}{\sqrt{\pi \times 0.2 \times 10^{-3}} \times 1.2}$$

$$F_c = \frac{10}{0.025 \times 1.2} = 333.3 \text{ N}$$

</details>

**习题14.2** 层高为0.2 mm的打印件，表面与构建方向成45°角。计算理论表面粗糙度$R_a$。如果通过打磨将$R_a$从50 μm降至5 μm，打磨参数$n = 1.5$，$k = 0.05$ min⁻¹，需要多长时间？

<details>
<summary>提示</summary>
先用层纹粗糙度公式计算理论值，再用表面光洁度演化模型计算时间。
</details>

<details>
<summary>答案</summary>

理论粗糙度：
$$R_a = \frac{h}{4}|1 - \cos\theta| = \frac{0.2}{4}|1 - \cos45°| = 0.05 \times 0.293 = 14.6 \text{ μm}$$

打磨时间：
$$R_a(t) = [R_a^{1-n}(0) - k(1-n)t]^{1/(1-n)}$$

$$5 = [50^{-0.5} - 0.05 \times (-0.5) \times t]^{-2}$$

$$t = \frac{50^{-0.5} - 5^{-0.5}}{0.025} = 14.8 \text{ min}$$

</details>

**习题14.3** 化学平滑处理中，表面张力$\gamma = 30$ mN/m，粘度$\mu = 100$ Pa·s，凝胶层厚度$h = 50$ μm，特征长度$L = 1$ mm。计算流平时间常数。

<details>
<summary>提示</summary>
使用thin film流平时间公式，注意单位一致性。
</details>

<details>
<summary>答案</summary>

$$\tau = \frac{\mu L^4}{\gamma h^3} = \frac{100 \times (10^{-3})^4}{30 \times 10^{-3} \times (50 \times 10^{-6})^3}$$

$$\tau = \frac{100 \times 10^{-12}}{30 \times 10^{-3} \times 125 \times 10^{-18}} = 26.7 \text{ s}$$

</details>

### 挑战题

**习题14.4** 设计一个多段退火程序，目标是将PLA打印件（$T_g = 60°C$，$E_a = 80$ kJ/mol）的残余应力降至初始值的5%。已知室温下松弛时间$\tau_0 = 10^6$ s。分析不同温度下的处理时间，并考虑尺寸变化（线膨胀系数$\alpha = 70 \times 10^{-6}$ K⁻¹）。

<details>
<summary>提示</summary>
使用Arrhenius关系计算不同温度下的松弛时间，然后用应力松弛模型确定处理时间。同时计算热膨胀导致的尺寸变化。
</details>

<details>
<summary>答案</summary>

目标：$\sigma/\sigma_0 = 0.05$，即$\exp(-t/\tau_r) = 0.05$

所需时间：$t = -\tau_r \ln(0.05) = 3\tau_r$

不同温度下的松弛时间：
- $T = 50°C = 323K$：$\tau_r = 10^6 \exp(80000/8.314 \times (1/323 - 1/298)) = 2.1 \times 10^4$ s
- $T = 70°C = 343K$：$\tau_r = 10^6 \exp(80000/8.314 \times (1/343 - 1/298)) = 180$ s
- $T = 80°C = 353K$：$\tau_r = 10^6 \exp(80000/8.314 \times (1/353 - 1/298)) = 25$ s

处理时间：
- 50°C：17.5小时（不实际）
- 70°C：9分钟
- 80°C：1.25分钟

尺寸变化（100 mm零件）：
- 70°C：$\Delta L = 100 \times 70 \times 10^{-6} \times 50 = 0.35$ mm
- 80°C：$\Delta L = 100 \times 70 \times 10^{-6} \times 60 = 0.42$ mm

推荐：70°C处理10分钟，平衡效率与尺寸控制。

</details>

**习题14.5** 电镀铜层到3D打印导电基材上。电流密度2 A/dm²，要求镀层厚度25 μm，均匀性>90%。铜的原子量63.5，密度8.96 g/cm³，电流效率95%。计算：(a)电镀时间；(b)Wagner数要求（假设$\kappa = 0.5$ S/cm，$i_0 = 0.01$ A/cm²）。

<details>
<summary>提示</summary>
使用Faraday定律计算电镀时间，Wagner数评估均匀性。
</details>

<details>
<summary>答案</summary>

(a) 电镀时间：
$$t = \frac{h \cdot n \cdot F \cdot \rho}{M \cdot I/A \cdot \eta_c}$$

其中：$n = 2$（Cu²⁺ + 2e⁻ → Cu）

$$t = \frac{25 \times 10^{-4} \times 2 \times 96485 \times 8.96}{63.5 \times 0.02 \times 0.95} = 3626 \text{ s} = 60.4 \text{ min}$$

(b) Wagner数：
均匀性90%要求$Wa > 1$

$$Wa = \frac{RT\kappa}{nF\alpha i_0 L}$$

假设$\alpha = 0.5$，$L = 10$ cm：

$$Wa = \frac{8.314 \times 298 \times 0.5}{2 \times 96485 \times 0.5 \times 0.01 \times 10} = 1.28$$

满足均匀性要求。

</details>

**习题14.6** 开放性思考：比较化学平滑与机械抛光对不同打印技术（FDM、SLA、SLS）的适用性。考虑材料特性、几何复杂度、批量处理能力等因素，设计决策矩阵。

<details>
<summary>提示</summary>
考虑每种技术的材料类型、初始表面质量、几何可达性、处理效率等维度。
</details>

<details>
<summary>答案</summary>

决策矩阵：

| 因素 | FDM | SLA | SLS |
|------|-----|-----|-----|
| **化学平滑** |
| 材料兼容性 | 高(热塑性) | 低(热固性) | 中(PA为主) |
| 效果 | 优秀(层纹消除) | 有限 | 良好 |
| 复杂几何 | 优秀 | - | 良好 |
| 批量能力 | 高 | - | 中 |
| **机械抛光** |
| 可达性 | 限于外表面 | 限于外表面 | 限于外表面 |
| 效果 | 良好 | 优秀 | 中等 |
| 自动化潜力 | 低 | 中 | 低 |
| 尺寸控制 | 差 | 良好 | 中等 |

推荐策略：
- FDM：首选化学平滑（特别是ABS丙酮蒸汽）
- SLA：机械抛光+UV后固化
- SLS：喷砂+化学平滑组合

</details>

## 常见陷阱与错误 (Gotchas)

1. **过度去除支撑**：用力过猛导致主体损伤。应使用合适工具，必要时预热软化连接处。

2. **化学平滑过度**：长时间暴露导致细节丢失、尺寸超差。建议分段处理，实时监控。

3. **退火变形**：无支撑退火导致重力变形。大型件需设计专用退火夹具。

4. **打磨热损伤**：高速打磨产生局部高温，导致表面熔融。使用水冷或降低转速。

5. **涂层附着失败**：表面能不匹配或污染。必须彻底清洁并适当活化表面。

6. **电镀不均**：电流分布不均或气泡附着。使用辅助阳极、搅拌或超声波。

7. **测试样品代表性**：后处理可能引入各向异性。测试样品应与实际零件同批处理。

8. **统计样本不足**：机械性能分散性大，需要足够样本量（n≥5）进行统计分析。

## 最佳实践检查清单

### 支撑去除
- [ ] 识别关键支撑和装饰支撑
- [ ] 选择合适的去除顺序
- [ ] 使用适当的工具和角度
- [ ] 检查是否有残留痕迹
- [ ] 必要时进行局部修整

### 表面处理
- [ ] 评估初始表面质量
- [ ] 选择合适的处理方法组合
- [ ] 逐级递进（粗→细）
- [ ] 控制材料去除量
- [ ] 检查尺寸公差
- [ ] 清洁去除研磨残留

### 化学处理
- [ ] 材料-溶剂兼容性验证
- [ ] 通风和安全防护
- [ ] 温度和浓度控制
- [ ] 处理时间优化
- [ ] 均匀性保证（旋转/翻转）
- [ ] 后处理清洗和干燥

### 热处理
- [ ] 确定材料热性能参数
- [ ] 设计多段温度程序
- [ ] 控制升降温速率
- [ ] 防止氧化（惰性气氛）
- [ ] 夹具设计防变形
- [ ] 记录处理曲线

### 涂装电镀
- [ ] 表面预处理充分
- [ ] 底漆选择合适
- [ ] 工艺参数优化
- [ ] 厚度均匀性控制
- [ ] 附着力测试
- [ ] 外观检查标准

### 质量检测
- [ ] 制定检测计划
- [ ] 选择合适的测试标准
- [ ] 样品制备规范
- [ ] 数据统计分析
- [ ] 建立质量基准
- [ ] 持续改进机制
