# 第7章：校准与质量控制

精确的校准是3D打印成功的基石。本章深入探讨从机械几何到材料特性的全方位校准方法，建立定量化的质量评估体系。我们将通过数学模型理解各项参数的物理意义，通过系统化流程确保打印结果的一致性和可重复性。

## 7.1 几何校准流程与工具

### 7.1.1 坐标系正交性校准

3D打印机的坐标系偏差直接影响打印精度。设打印机名义坐标系为 $(x, y, z)$，实际坐标系为 $(x', y', z')$，两者关系可用变换矩阵表示：

$$
\begin{bmatrix} x' \\ y' \\ z' \end{bmatrix} = 
\begin{bmatrix}
s_x & \gamma_{xy} & \gamma_{xz} \\
0 & s_y & \gamma_{yz} \\
0 & 0 & s_z
\end{bmatrix}
\begin{bmatrix} x \\ y \\ z \end{bmatrix}
$$

其中 $s_i$ 为各轴缩放系数，$\gamma_{ij}$ 为轴间倾斜角（弧度）。

**XY正交性测试**：打印100mm正方形，测量对角线长度 $d_1, d_2$：

$$
\gamma_{xy} = \arccos\left(\frac{d_1^2 + d_2^2 - 4L^2}{2L^2}\right)
$$

其中 $L$ 为正方形边长。当 $|d_1 - d_2| > 0.5\text{mm}$ 时需要机械调整。

### 7.1.2 步进校准（Steps/mm）

步进电机每毫米步数的精确标定：

$$
\text{steps/mm} = \frac{N_{\text{steps}} \times M_{\text{micro}}}{L_{\text{move}}}
$$

- $N_{\text{steps}}$：电机每转步数（通常200或400）
- $M_{\text{micro}}$：微步细分（1/16, 1/32等）
- $L_{\text{move}}$：每转移动距离

对于皮带传动：$L_{\text{move}} = N_{\text{teeth}} \times P_{\text{pitch}}$
对于丝杆传动：$L_{\text{move}} = P_{\text{lead}}$

**迭代校准法**：
1. 移动距离 $L_{\text{commanded}} = 100\text{mm}$
2. 实测距离 $L_{\text{actual}}$
3. 新系数：$S_{\text{new}} = S_{\text{old}} \times \frac{L_{\text{commanded}}}{L_{\text{actual}}}$
4. 重复直到 $|L_{\text{commanded}} - L_{\text{actual}}| < 0.1\text{mm}$

### 7.1.3 反向间隙补偿

机械传动的反向间隙（backlash）造成位置滞后：

```
    正向运动 →
    ├─────────────┤
    │             │ ← 间隙 δ
    ├─────────────┤
    ← 反向运动
```

补偿模型：
$$
x_{\text{compensated}} = x_{\text{target}} + \delta \cdot \text{sign}(\Delta x) \cdot H(-\Delta x \cdot \Delta x_{\text{prev}})
$$

其中 $H$ 为Heaviside阶跃函数，仅在方向改变时激活补偿。

### 7.1.4 平面度校准

打印平台的平面度用最小二乘法拟合：

$$
z(x, y) = a_0 + a_1 x + a_2 y + a_3 x^2 + a_4 xy + a_5 y^2
$$

测量网格点 $(x_i, y_i, z_i)$，最小化误差：

$$
E = \sum_{i=1}^{n} [z_i - z(x_i, y_i)]^2
$$

通过求解法方程 $\mathbf{A}^T\mathbf{A}\vec{a} = \mathbf{A}^T\vec{z}$ 得到系数。

## 7.2 挤出系数标定方法

### 7.2.1 理论挤出量计算

挤出体积流率：

$$
Q = A_{\text{nozzle}} \times v_{\text{filament}} = \frac{\pi d_{\text{filament}}^2}{4} \times v_{\text{extruder}}
$$

线宽与层高的关系（椭圆模型）：

$$
W = \sqrt{(\frac{4Q}{\pi h v_{\text{print}}})^2 - h^2}
$$

### 7.2.2 单壁校准法

打印单层矩形框，测量壁厚：

$$
E_{\text{multiplier}} = \frac{W_{\text{target}}}{W_{\text{measured}}}
$$

迭代优化直到误差 $< 2\%$。

### 7.2.3 体积校准法

打印20mm立方体，测量质量：

$$
\rho_{\text{effective}} = \frac{m_{\text{measured}}}{V_{\text{nominal}}}
$$

与材料密度对比：

$$
E_{\text{flow}} = \frac{\rho_{\text{material}}}{\rho_{\text{effective}}} \times F_{\text{infill}}
$$

其中 $F_{\text{infill}}$ 为填充率。

## 7.3 温度塔与回抽测试

### 7.3.1 温度-粘度关系

聚合物熔体粘度遵循Arrhenius方程：

$$
\eta(T) = \eta_0 \exp\left(\frac{E_a}{RT}\right)
$$

- $E_a$：活化能 (J/mol)
- $R$：气体常数
- $T$：绝对温度

最佳打印温度范围：
$$
T_g + 100°C < T_{\text{print}} < T_{\text{degradation}} - 20°C
$$

### 7.3.2 温度塔设计

分段温度测试模型，每段5mm高度：

$$
T(z) = T_{\text{start}} + \left\lfloor \frac{z}{h_{\text{segment}}} \right\rfloor \times \Delta T
$$

评估指标：
- 层间结合强度
- 表面光泽度
- 跨桥能力
- 细节分辨率

### 7.3.3 回抽参数优化

回抽长度与速度的优化目标函数：

$$
J = w_1 \cdot S_{\text{stringing}} + w_2 \cdot U_{\text{under-extrusion}} + w_3 \cdot T_{\text{time}}
$$

其中：
- $S_{\text{stringing}}$：拉丝程度（0-10分）
- $U_{\text{under-extrusion}}$：欠挤出缺陷（0-10分）
- $T_{\text{time}}$：回抽时间开销

Bowden系统的弹性补偿：
$$
L_{\text{effective}} = L_{\text{commanded}} \times (1 - \frac{k_{\text{tube}}}{k_{\text{filament}}})
$$

## 7.4 压力提前补偿调试

### 7.4.1 喷嘴压力动力学

喷嘴内压力响应的一阶模型：

$$
\tau \frac{dP}{dt} + P = K \cdot v_{\text{extrude}}
$$

其中时间常数 $\tau = \frac{\eta V_{\text{melt}}}{A_{\text{nozzle}}^2}$

### 7.4.2 Linear Advance算法

Marlin固件的LA因子：

$$
v_{\text{extruder}}' = v_{\text{extruder}} + K \cdot \frac{dv_{\text{print}}}{dt}
$$

最优K值的实验确定：
1. 打印速度梯度测试线
2. 测量线宽变化 $\Delta W(v)$
3. 最小化方差：$K_{\text{opt}} = \arg\min_K \text{Var}[\Delta W(v, K)]$

### 7.4.3 压力-流率标定

稳态流动的Hagen-Poiseuille方程：

$$
Q = \frac{\pi r^4 \Delta P}{8 \eta L}
$$

动态补偿量：
$$
\Delta E = \frac{V_{\text{melt}} \cdot \Delta P}{B_{\text{polymer}}}
$$

其中 $B_{\text{polymer}}$ 为聚合物体积模量。

## 7.5 网床自动调平算法

### 7.5.1 探针测量原理

探针类型与精度：
- 机械探针：重复精度 ±0.01mm
- 电感探针：±0.005mm（金属床）
- BLTouch：±0.005mm（全材质）
- 应变片：±0.002mm

测量误差模型：
$$
z_{\text{measured}} = z_{\text{true}} + \epsilon_{\text{probe}} + \delta_{\text{thermal}}(T) + \delta_{\text{tilt}}(x, y)
$$

### 7.5.2 网格插值算法

双线性插值：
$$
z(x, y) = (1-u)(1-v)z_{00} + u(1-v)z_{10} + (1-u)v z_{01} + uv z_{11}
$$

其中 $u = (x - x_0) / \Delta x$，$v = (y - y_0) / \Delta y$

三次样条插值（更平滑）：
$$
z(x, y) = \sum_{i=0}^{3}\sum_{j=0}^{3} a_{ij} x^i y^j
$$

### 7.5.3 动态Z轴补偿

实时Z轴调整：
$$
z_{\text{motor}} = z_{\text{gcode}} - z_{\text{mesh}}(x, y) \cdot F_{\text{fade}}(z)
$$

淡出函数：
$$
F_{\text{fade}}(z) = \max\left(0, 1 - \frac{z}{z_{\text{fade}}}\right)
$$

### 7.5.4 倾斜校正矩阵

三点调平的仿射变换：

$$
\mathbf{R} = \begin{bmatrix}
1 & 0 & -\frac{\partial z}{\partial x} \\
0 & 1 & -\frac{\partial z}{\partial y} \\
0 & 0 & 1
\end{bmatrix}
$$

## 7.6 打印质量定量评估

### 7.6.1 尺寸精度指标

统计过程能力指数：

$$
C_p = \frac{USL - LSL}{6\sigma}
$$

$$
C_{pk} = \min\left(\frac{USL - \mu}{3\sigma}, \frac{\mu - LSL}{3\sigma}\right)
$$

目标：$C_{pk} > 1.33$ 表示过程能力充足。

### 7.6.2 表面粗糙度量化

算术平均粗糙度：
$$
R_a = \frac{1}{L} \int_0^L |z(x)| dx
$$

均方根粗糙度：
$$
R_q = \sqrt{\frac{1}{L} \int_0^L z^2(x) dx}
$$

理论层纹高度：
$$
R_{\text{theoretical}} = h \cdot \left(1 - \cos\left(\arctan\frac{h}{W}\right)\right)
$$

### 7.6.3 机械性能测试

层间结合强度（拉伸测试）：
$$
\sigma_{\perp} = \frac{F_{\text{max}}}{A_{\text{cross-section}}}
$$

各向异性比：
$$
\lambda = \frac{\sigma_{\parallel}}{\sigma_{\perp}}
$$

优质打印：$\lambda < 1.5$

### 7.6.4 几何形状评估

圆度误差：
$$
e_{\text{roundness}} = R_{\text{max}} - R_{\text{min}}
$$

垂直度误差（打印立方体）：
$$
e_{\text{perpendicular}} = \max_{i \neq j} |\vec{n}_i \cdot \vec{n}_j|
$$

其中 $\vec{n}_i$ 为各面法向量。

## 本章小结

校准是确保3D打印质量的系统工程，涵盖机械、热力学和流体力学多个层面：

1. **几何校准**奠定精度基础：步进校准决定绝对精度，正交性校准消除形变，平面度校准确保首层质量
2. **材料参数**优化打印性能：挤出系数匹配理论与实际，温度优化平衡流动性与强度，回抽参数消除缺陷
3. **动态补偿**提升细节表现：压力提前补偿改善转角质量，网床补偿适应不完美硬件
4. **定量评估**实现持续改进：统计过程控制量化稳定性，多维度测试揭示系统短板

关键公式汇总：
- 步进校准：$S_{\text{new}} = S_{\text{old}} \times \frac{L_{\text{commanded}}}{L_{\text{actual}}}$
- 挤出流率：$Q = \frac{\pi d^2}{4} v_{\text{extruder}}$
- Linear Advance：$v' = v + K \cdot \frac{dv}{dt}$
- 过程能力：$C_{pk} = \min\left(\frac{USL - \mu}{3\sigma}, \frac{\mu - LSL}{3\sigma}\right)$

## 练习题

### 基础题

**7.1** 一台3D打印机使用GT2皮带（齿距2mm）和20齿同步轮，步进电机为1.8°/步（200步/转），使用1/16微步。计算理论steps/mm值。

<details>
<summary>提示</summary>
考虑电机每转对应的直线位移，以及微步对总步数的影响。
</details>

<details>
<summary>答案</summary>

每转移动距离：$L = 20 \times 2 = 40\text{mm}$

总步数/转：$N = 200 \times 16 = 3200$

Steps/mm：$\frac{3200}{40} = 80$ steps/mm

</details>

**7.2** 打印100mm测试线，实测长度为99.2mm。原始steps/mm为80，计算修正后的值。

<details>
<summary>提示</summary>
使用比例关系：实际移动不足说明steps/mm偏小。
</details>

<details>
<summary>答案</summary>

$S_{\text{new}} = 80 \times \frac{100}{99.2} = 80.645$ steps/mm

</details>

**7.3** PLA材料密度1.24 g/cm³，打印20×20×20mm立方体（100%填充），实测质量9.5g。计算有效挤出率。

<details>
<summary>提示</summary>
比较理论质量与实际质量。
</details>

<details>
<summary>答案</summary>

理论质量：$m = 1.24 \times 8 = 9.92\text{g}$

有效挤出率：$\frac{9.5}{9.92} \times 100\% = 95.8\%$

需要将挤出倍率调整为 $\frac{1}{0.958} = 1.044$

</details>

**7.4** 喷嘴直径0.4mm，层高0.2mm，打印速度50mm/s。计算达到0.6mm线宽所需的挤出速度（mm/s）。

<details>
<summary>提示</summary>
使用体积守恒原理，进料体积率等于挤出体积率。
</details>

<details>
<summary>答案</summary>

挤出横截面积（椭圆近似）：
$A = \frac{\pi}{4}(0.6 \times 0.2 + \frac{(0.6-0.2)^2}{\pi}) = 0.108\text{mm}^2$

体积流率：$Q = 0.108 \times 50 = 5.4\text{mm}^3/\text{s}$

1.75mm耗材截面积：$A_f = \frac{\pi \times 1.75^2}{4} = 2.405\text{mm}^2$

挤出速度：$v = \frac{5.4}{2.405} = 2.245\text{mm/s}$

</details>

### 挑战题

**7.5** 三点调平测得平台三个角的Z偏移：A(0,0): 0mm, B(200,0): 0.3mm, C(0,200): -0.2mm。推导平面方程并计算中心点(100,100)的Z补偿值。

<details>
<summary>提示</summary>
使用平面方程 $z = ax + by + c$，代入三点求解系数。
</details>

<details>
<summary>答案</summary>

设平面方程：$z = ax + by + c$

代入三点：
- $(0,0,0)$：$c = 0$
- $(200,0,0.3)$：$200a = 0.3$，故 $a = 0.0015$
- $(0,200,-0.2)$：$200b = -0.2$，故 $b = -0.001$

平面方程：$z = 0.0015x - 0.001y$

中心点补偿：$z(100,100) = 0.0015 \times 100 - 0.001 \times 100 = 0.05\text{mm}$

</details>

**7.6** 某打印机在加速段出现欠挤出，稳速段正常。已知加速度2000mm/s²，从0加速到60mm/s。若要用Linear Advance完全补偿，需要额外挤出0.5mm耗材。计算K因子。

<details>
<summary>提示</summary>
Linear Advance补偿量正比于加速度，积分得到总补偿长度。
</details>

<details>
<summary>答案</summary>

加速时间：$t = \frac{v}{a} = \frac{60}{2000} = 0.03\text{s}$

Linear Advance模型：$\Delta e = K \cdot a \cdot t$

代入数据：$0.5 = K \times 2000 \times 0.03$

求解：$K = \frac{0.5}{60} = 0.00833$

</details>

**7.7** 网床探测得到3×3网格高度数据（mm）：
```
[0.1, 0.2, 0.3]
[0.0, 0.1, 0.2]
[-0.1, 0.0, 0.1]
```
网格间距50mm。使用双线性插值计算点(75, 25)的Z补偿值。

<details>
<summary>提示</summary>
确定点所在网格单元，然后应用双线性插值公式。
</details>

<details>
<summary>答案</summary>

点(75, 25)位于网格单元[1,0]到[2,1]之间

归一化坐标：
- $u = (75-50)/50 = 0.5$
- $v = (25-0)/50 = 0.5$

四个角点高度：
- $(50,0)$: 0.0mm
- $(100,0)$: 0.1mm  
- $(50,50)$: 0.1mm
- $(100,50)$: 0.2mm

双线性插值：
$z = (1-0.5)(1-0.5) \times 0.0 + 0.5(1-0.5) \times 0.1 + (1-0.5) \times 0.5 \times 0.1 + 0.5 \times 0.5 \times 0.2$
$z = 0 + 0.025 + 0.025 + 0.05 = 0.1\text{mm}$

</details>

**7.8** 设计一个实验来确定最优回抽参数。给定：Bowden管长400mm，管内径2mm，耗材直径1.75mm。估算管内耗材的弹性压缩量，并提出测试矩阵。

<details>
<summary>提示</summary>
考虑Bowden管的容积、耗材的压缩性，设计正交实验覆盖参数空间。
</details>

<details>
<summary>答案</summary>

Bowden管内耗材体积：
$V = \frac{\pi \times 1.75^2}{4} \times 400 = 962\text{mm}^3$

假设PLA体积模量 $B \approx 2\text{GPa}$，挤出压力 $P \approx 5\text{MPa}$

体积压缩：$\frac{\Delta V}{V} = \frac{P}{B} = \frac{5}{2000} = 0.0025$

压缩量：$\Delta L = 400 \times 0.0025 = 1\text{mm}$

测试矩阵（3×3）：
- 回抽距离：[4, 5, 6] mm（基础值±1mm）
- 回抽速度：[20, 35, 50] mm/s
- 测试模型：包含多个快速移动的塔形结构

评估指标：
1. 拉丝数量（0-10分）
2. 转角质量（0-10分）
3. 打印时间增加百分比

最优参数：使总分最高且时间增加<10%的组合

</details>

## 常见陷阱与错误

### 1. 校准顺序错误
❌ **错误**：先调挤出系数，后调步进值
✅ **正确**：机械校准 → 温度校准 → 挤出校准 → 高级补偿

### 2. 过度依赖软件补偿
❌ **错误**：用网床补偿掩盖严重的机械问题
✅ **正确**：先机械调平到±0.1mm内，再用软件微调

### 3. 忽视温度影响
❌ **错误**：冷机状态下校准
✅ **正确**：预热30分钟达到热平衡后校准

### 4. 单点测量误判
❌ **错误**：测一次就确定参数
✅ **正确**：多次测量取平均，计算标准差

### 5. 混淆不同材料参数
❌ **错误**：PLA的参数直接用于PETG
✅ **正确**：每种材料独立校准并保存配置文件

### 6. Linear Advance过度补偿
❌ **错误**：K值设置过大导致转角凸起
✅ **正确**：从0开始小步递增，观察拐角质量

### 7. 网床探测点不足
❌ **错误**：3×3网格用于300mm床
✅ **正确**：至少5×5，大床推荐7×7或更密

### 8. 忽略耗材直径偏差
❌ **错误**：假设耗材恰好1.75mm
✅ **正确**：多点测量实际直径，输入切片软件

## 最佳实践检查清单

### 初始装机校准
- [ ] 框架垂直度 < 1mm/200mm
- [ ] 导轨平行度 < 0.5mm全程
- [ ] 皮带张力一致（频率法：~60Hz）
- [ ] 热床平面度 < 0.2mm
- [ ] 步进电机电流设置（~80%额定值）

### 基础校准流程
- [ ] XYZ步进值精度 < 0.5%
- [ ] 挤出机步进值精度 < 1%
- [ ] PID自整定完成（床和喷头）
- [ ] 首层高度0.2±0.02mm
- [ ] 正方形对角线差 < 0.5mm

### 材料特定校准
- [ ] 温度塔范围覆盖±15°C
- [ ] 回抽测试至少5个长度
- [ ] 流量校准95-105%范围
- [ ] 线宽测量误差 < 5%
- [ ] 桥接测试通过50mm

### 高级优化
- [ ] Linear Advance K值优化
- [ ] Input Shaping频率测定
- [ ] 加速度上限测试
- [ ] Jerk值优化
- [ ] 多材料切换校准

### 质量监控
- [ ] 尺寸公差记录表
- [ ] 表面质量照片存档
- [ ] 打印失败日志
- [ ] 月度全面重校准
- [ ] 备件耗材追踪

### 文档管理
- [ ] 各材料参数表
- [ ] 校准历史记录
- [ ] 问题-解决方案库
- [ ] 固件配置备份
- [ ] 切片配置版本控制
