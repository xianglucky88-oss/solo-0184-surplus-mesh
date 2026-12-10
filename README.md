# 自适应稀疏网格求积

在低至中维积分域上组合嵌套一维求积差分，用下闭前沿和互异采样预算交付估计、活动指标及函数调用归属。

## 运行

需要 Python **3.11.2**，仅使用标准库。在仓库根目录运行。

```sh
python3 -m compileall -q surplusmesh examples
python3 -m examples.workflows all
```

`Box` 定义积分域，`build_grid` 与 `integrate` 执行固定稀疏网格积分，`adaptive` 提供前沿贡献、采样消耗和停止原因。`section`、`transformed` 和 `integrate_pieces` 用于条件截面、显式坐标映射与分片。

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

见 [计算规格](PROJECT_SPEC.md) 中的输入约定、数值与资源边界。
