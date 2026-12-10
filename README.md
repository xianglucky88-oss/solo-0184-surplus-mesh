# 自适应稀疏网格求积

在多维域上用下闭稀疏网格组合求积；构建可重用的分段线性代理并解析计算梯度、条件均值与敏感度。

## 运行

需要 Python **3.11.2**，仅使用标准库。在仓库根目录运行。

```sh
python3 -m compileall -q surplusmesh examples
python3 -m examples.workflows all
```

`Box` 定义积分域，`build_grid` 与 `integrate` 执行固定稀疏网格积分，`adaptive` 提供前沿贡献、采样消耗和停止原因。`section`、`transformed` 和 `integrate_pieces` 用于条件截面、显式坐标映射与分片。 `interpolate` 与 `adaptive_interpolate` 构建可重用的分段线性代理。`surrogate_covariance` 和 `surrogate_sensitivity` 计算均匀输入分布下的协方差与轴敏感度。

运行单个场景时将 `all` 替换为下面的名称。

| 场景 | 可核对结果 |
| --- | --- |
| `mixed-moment` | 精确分数核对常数和混合项 |
| `affine-volume` | 真实体积和向量分量顺序保持 |
| `cached-levels` | 粗细网格共用节点并记录增量 |
| `adaptive-replay` | 从已接纳索引重新组合并得到相同积分 |
| `vector-callbacks` | 批回调与单点回调按相同列顺序积分 |
| `conditional-section` | 条件坐标固定后维度与幅值可复核 |
| `density-moments` | 同批复核三角密度归一及中心二阶矩 |
| `domain-map` | 映射经过显式绝对行列式正确积分 |
| `split-domain` | 分片体积因子只应用一次 |
| `exhausted-frontier` | 保留预算内估计并标注未测前沿 |
| `downward-closure` | 网格从完整前驱集合构造 |
| `surrogate-values` | 由下闭稀疏层生成插值器，计算任意合法坐标的值与物理梯度 |
| `adaptive-surplus` | 按节点剩余量细化下闭前沿，报告复用、预算与停止原因 |
| `conditional-surrogate` | 对部分轴固定求值、其余轴解析积分，保留条件均值口径 |
| `surrogate-variance` | 解析计算均匀输入下的代理协方差与 Sobol 指标，保留交互效应 |

见 [计算规格](PROJECT_SPEC.md) 中的输入约定、数值与资源边界。
