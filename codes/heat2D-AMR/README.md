# 二维 P1 有限元 AMR 程序

基于你上传的二维稳态 Poisson/热传导 MATLAB 程序改写。保留原问题
`u = sin(5*x)*cos(y)`、常系数 `kappa`、Gmsh `.m` 网格读取方式和混合边界条件，
加入残差型误差估计、Dörfler 标记与协调的 newest-vertex bisection（NVB）加密。

## 1. 直接运行

解压后，将 MATLAB 当前文件夹切换到 `amr_2d_poisson`，运行：

```matlab
driver_AMR
```

无需 PDE Toolbox，也无需先安装或运行 Gmsh。
默认生成有 33 个节点、48 个三角形的圆盘近似网格：外边界是内接正十六边形，
左半边为 Dirichlet，右半边为 Neumann。此边界划分只是内置示例的设置，
不是对缺失的 `circle_8.m` 中 Physical Groups 的推断。

程序输出每轮节点数、三角形数、自由度数、估计量、L2 误差与 H1 半范数误差，
最后画出网格、数值解、局部指标及收敛曲线。
工作区保留 `mesh, u, history, eta2, info, IEN, ID, LM` 等变量。

`u` 是原程序的 `disp` 向量；改名是为了避免遮蔽 MATLAB 的 `disp()` 函数。

## 2. 使用你的 Gmsh 网格

附件中没有原 driver 引用的 `circle_8.m`。在 `driver_AMR.m` 中修改：

```matlab
mesh_file = '../../gmsh-files/circle_8.m';
```

读取仍为：

```matlab
mesh = read_gmsh_mesh(mesh_file, 1, 2, 3);
```

对应域、Dirichlet 边界和 Neumann 边界的 Physical tag 为 `1, 2, 3`，可按需修改。
输入是 Gmsh 导出的 MATLAB `.m` 脚本，不是 `.msh` 文件。
只支持直边三节点三角形，不支持四边形或高阶单元；不要包含重叠单元。
网格应为有效的协调三角剖分，且每个连通的求解区域都应有 Dirichlet 边界。

所有外边界边都必须标记，且每条边恰有一种边界类型。绝热边也要归入 Neumann，
并令相应的 `data.h` 为零。Dirichlet 和 Neumann 边可以共享端点；该端点采用
Dirichlet 值。`prepare_mesh` 自动清除未使用节点并统一三角形方向。

## 3. 方程及边界数据

```text
-div(kappa*grad(u)) = f      in Omega_h
u = g                      on Gamma_D
kappa*grad(u).n = h         on Gamma_N
```

这里 `n` 是实际离散边界的外法向。注意 `h` 与物理向外热通量
`q.n = -kappa*grad(u).n` 相差负号。如果输入的是向外热流，应先换成这里的符号。

在 driver 顶部修改 `data.kappa, data.f, data.g, data.h` 即可换问题。
`f,g` 接口为 `(x,y)`，`h` 接口为 `(x,y,nx,ny)`。
标量函数句柄即可，程序通过 `arrayfun` 调用。
例如给定与法向无关的通量，可以写 `data.h = @(x,y,nx,ny) h_given(x,y)`。

内置制造解使用：

```matlab
data.h = @(x,y,nx,ny) data.kappa * ...
    (data.exact_x(x,y).*nx + data.exact_y(x,y).*ny);
```

原代码中使用 `(x,y)/sqrt(x^2+y^2)` 作为法向，这对于真实圆边界成立，
但通常不是直边三角形网格上积分点的边界法向。这里使用直边实际外法向，
保证所指定的精确解也满足离散多边形域上的边界数据。

没有精确解时，删掉或置空 `data.exact, data.exact_x, data.exact_y`。
AMR 仍正常运行，只是不输出真实误差（对应 history 值为 NaN）。
如果边界 `h` 原先引用了这些精确解函数，请先改成实际边界数据。

## 4. AMR 循环与参数

```text
SOLVE -> ESTIMATE -> MARK -> REFINE -> SOLVE -> ...
```

| 参数 | 默认值 | 含义 |
|---|---:|---|
| `theta` | 0.5 | 标记单元至少覆盖总平方指标的 50% |
| `max_steps` | 16 | 最多求解 16 层网格，初始网格也计一次 |
| `max_elements` | 30000 | 单元数硬上限；超限候选网格不接受 |
| `tol_est` | 0 | 全局估计量的绝对阈值；0 表示关闭 |
| `relative_tol` | 0.08 | 相对初始估计量的阈值；0 表示关闭 |
| `n_quad` | 19 | 单元积分点数，使用原 `Gauss_tri` |
| `n_edge_quad` | 3 | 边界一维积分点数 |

较大的 `theta` 会标记更多单元。协调性闭包可能额外细分未被直接标记的邻居，
因此实际细分的单元数可以多于 `history.marked`。
`relative_tol=0.08` 表示估计量降至初值的 8%，不表示真实相对误差为 8%。

每次加密后重新构造稀疏矩阵并求解，使用 MATLAB 稀疏直接解法。
这是稳态教学版本，因此没有时间推进、解转移、迭代预处理或 matrix-free。
最后返回的网格、解和指标总是对应同一轮已完成的求解。

## 5. 误差估计的具体定义

代码中 `eta2(K)` 存储下式的平方指标：

\[
\eta_K^2=\frac{h_K^2}{\kappa}\|f\|_{0,K}^2
+\frac12\sum_{E\subset\partial K\cap\mathcal E_{\rm int}}
\frac{h_E}{\kappa}\|[\kappa\nabla u_h\cdot n_E]\|_{0,E}^2
+\sum_{E\subset\partial K\cap\Gamma_N}
\frac{h_E}{\kappa}\|h-\kappa\nabla u_h\cdot n\|_{0,E}^2.
\]

其中 `h_K` 为三角形最长边长，`h_E` 为边长。P1 直边单元内梯度为常数，
且本版本的 `kappa` 为常数，所以单元内部 `div(kappa*grad(uh))=0`。
内边项平均分给相邻两个单元；全局指标为 `sqrt(sum(eta2))`。
采用 `1/kappa` 缩放后，估计量对应能量半范数的尺度。

标记选择排序后最小的前缀集合 M，使得

\[
\sum_{K\in M}\eta_K^2\ge\theta\sum_K\eta_K^2.
\]

标记过程不调用精确解。原程序的 `H1_error` 实际为 H1 **半范数**误差，
此版本用 `history.H1semi` 明确区分；完整 H1 范数误差为
`sqrt(history.L2.^2 + history.H1semi.^2)`。

此指标不包含非齐次 Dirichlet 数据的边界插值误差项，也不估计几何误差，
不能把它直接作为包含所有误差来源的严格上界。高度振荡/尖峰数据还需要
足够的初始网格和积分精度，以免积分采样漏掉局部特征。

## 6. 二维协调加密

`prepare_mesh` 仅在初始网格上把最长边设置为第 1、2 个节点之间的参考边。
`refine_marked` 随后继承 NVB 的参考边，不再按最长边重新排序。

对 `[v1,v2,v3]`，参考边中点为 `m12`，第一次二分生成：

```matlab
[v3, v1, m12]
[v2, v3, m12]
```

子单元仍以前两个节点定义参考边。若一条非参考边也要分裂，
先分裂参考边，再二分相应子单元。全局边表确保共用边只生成一个中点，
闭包确保相邻单元对共用边的分裂一致，因此不需要 hanging-node 约束。
边界分裂为两段时，两段继承父边的 Dirichlet/Neumann 标签。

当前实现只有加密，没有粗化。边界中点留在原直边上，不投影回圆周。
因此始终求解同一个初始多边形域，网格嵌套；圆形几何逼近误差不会随此次
AMR 消失。若需逼近真实圆域，应另外设计曲边几何/边界投影与几何误差控制。

## 7. 文件导航

| 文件 | 作用 |
|---|---|
| `driver_AMR.m` | 问题、网格、参数与绘图入口 |
| `adaptive_poisson.m` | 自适应外循环与停止条件 |
| `solve_poisson_p1.m` | 稀疏组装、混合边界与求解 |
| `estimate_residual.m` | 单元残差、通量跳跃、Neumann 残差 |
| `mark_dorfler.m` | 平方指标的 bulk 标记 |
| `refine_marked.m` | NVB、协调闭包和边界标签传递 |
| `mesh_edges.m` | 全局边表、相邻单元与边界外法向 |
| `prepare_mesh.m` / `check_mesh.m` | 初始网格处理与一致性检查 |
| `p1_geometry.m` | 面积、常梯度与单元尺寸 |
| `compute_errors.m` | 可选的精确解误差检查 |
| `make_demo_mesh.m` / `plot_amr_result.m` | 内置网格与结果绘图 |
| `run_tests.m` | 数值与网格检查 |

原来的 `Gauss_1D.m, Gauss_tri.m, read_gmsh_mesh.m, plot_gmsh_mesh.m,
Tri.m, Tri_grad.m` 保持原内容。`PolyShape(1).m` 在此程序包中命名为
`PolyShape.m`，与函数名一致。新的组装器用解析 P1 梯度批量生成单元几何，
相当于原来的 `Tri_grad` 加雅可比变换；不再在每个积分点重复计算常梯度。

## 8. 验证

```matlab
results = run_tests;
```

检查包括：积分规则、多轮局部细分的面积守恒与协调性、边界标签继承、
不同 `kappa` 下非齐次混合边界线性 patch test、Dörfler 条件、原制造解的
误差下降、无精确解时的执行、单元数上限下返回数据的一致性，以及高斯峰
附近的局部加密。无绘图和外部网格依赖。

支持范围：二维、稳态、常正标量扩散系数、直边 P1 三角形、Dirichlet/Neumann
边界。纯 Neumann 问题目前明确报错；变系数/张量系数、Robin 条件、瞬态问题、
粗化和曲边单元需要进一步扩展，不能仅替换一个系数句柄后直接使用。
