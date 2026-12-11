# 自适应稀疏网格求积

在多维域上用下闭稀疏网格组合求积；构建可重用的分段线性代理并解析计算梯度、条件均值与敏感度。

## 输入与输出

`Box` 定义积分域，`build_grid` 与 `integrate` 执行固定稀疏网格积分，`adaptive` 提供前沿贡献、采样消耗和停止原因。`section`、`transformed` 和 `integrate_pieces` 用于条件截面、显式坐标映射与分片。 `interpolate` 与 `adaptive_interpolate` 构建可重用的分段线性代理。`surrogate_covariance` 和 `surrogate_sensitivity` 计算均匀输入分布下的协方差与轴敏感度。

## 计算约定

积分域最多十维，使用嵌套中点和复合 Simpson 规则。各层差分在单位网格有理坐标上组合，消项后再查询固定网格。用户函数可逐点或按有序批返回固定宽度向量，自适应对同一坐标复用样本。 插值基独立于求积，具有确切的二进制节点身份。代理在物理节点处分段：同一物理位置只向回调查询并计费一次，回查已纳入位置复现观测，且在物理节点划出的分段内连续且逐轴线性。内部结点报告左右导数均值，条件均值按未固定坐标的物理区间均匀取值。探查按物理位置计量新位置，可区分允许层级内没有新位置与当前额度用尽。方差按成对基函数的精确有理重叠积分计算，结果描述已拟合的代理。前沿停止以实测块 RMS 为启发指标，外推误差和黑盒函数误差均需另行估计。

## 数值及资源边界

实际函数查询数与符号支撑数分开计量。未被接受的前沿项不进入估计。活动前沿指标用于启发式停止，高阶未测项可能仍有贡献。分片网格在各片分别调用被积函数，共享面会产生各片自己的采样。

## 模块职责

| 模块 | 职责 | 定义 |
| --- | --- | --- |
| `surplusmesh/adaptive.py` | Dimension-adaptive downset growth with auditable measured frontier. | adaptive |
| `surplusmesh/adaptive_interpolation.py` | Refine an interpolant using measured hierarchical block surpluses. | InterpolationStep, AdaptiveSurrogate, adaptive_interpolate |
| `surplusmesh/anisotropy.py` | Build weighted total-degree index sets without exploring a dense cube. | level_set |
| `surplusmesh/audit_grid.py` | Measure coefficient cancellation and exact unit-cube monomial moments. | grid_audit |
| `surplusmesh/budget.py` | Control evaluations separately from symbolic support construction. | EvaluationLimit, Budget |
| `surplusmesh/cache.py` | A cache commits a whole missing-node request or leaves itself unchanged. | Samples, PhysicalSamples |
| `surplusmesh/closure.py` | Validate a complete downward-closed combination before sampling. | validate_set |
| `surplusmesh/comparison.py` | Reevaluate an adaptive estimate from its accepted exact grid. | replay |
| `surplusmesh/convergence.py` | Trace changes between nested grids without re-evaluating shared points. | convergence |
| `surplusmesh/difference.py` | Construct hierarchical quadrature increments with exact dyadic keys. | difference |
| `surplusmesh/domain.py` | Finite affine domains preserve physical Jacobian and axis identity. | Box, physical_coordinate |
| `surplusmesh/evaluator.py` | Honor exact point identities and check batch output cardinality and order. | evaluate, evaluate_points |
| `surplusmesh/frontier.py` | Only propose indices whose direct predecessors are all accepted. | frontier |
| `surplusmesh/grid.py` | An immutable sparse combination, reusable across integrands and boxes. | Grid, build_grid, integrate |
| `surplusmesh/hat_basis.py` | Exact dyadic identities for nested piecewise linear interpolation. | Hat, hats, overlap |
| `surplusmesh/indicator.py` | Scale component increments and separate observed surplus from unknown tail. | scaled_size, active_indicator |
| `surplusmesh/indices.py` | Multi-indices and their one-axis predecessor and successor relations. | shift, predecessors, successors, valid_index |
| `surplusmesh/interpolation.py` | Fit tensor-product hierarchical surpluses on a downward-closed index set. | InterpolationLimit, InterpolationWork, Probe, Builder, interpolate |
| `surplusmesh/level_profile.py` | Expose per-axis usage of accepted and measured hierarchical levels. | level_profile |
| `surplusmesh/marginal.py` | Fix selected coordinates and integrate the remaining physical axes. | section |
| `surplusmesh/measurement.py` | Evaluate admissible candidates while preserving all resource refusals. | measure |
| `surplusmesh/moments.py` | Integrate density mass and raw coordinate moments in one vector. | moment_integrand, normalized_moments |
| `surplusmesh/operator.py` | Run one signed weighted operator and return its physical-domain integral. | integrate_terms |
| `surplusmesh/piecewise.py` | Combine subdomain integrals without applying a second volume factor. | integrate_pieces |
| `surplusmesh/product.py` | Expand one separable hierarchical operator under a support budget. | tensor_terms |
| `surplusmesh/recipes.py` | Bundle a measured candidate with the sample work attributable to it. | Candidate |
| `surplusmesh/rules.py` | Dyadically nested composite Simpson rules on closed unit intervals. | rule |
| `surplusmesh/selection.py` | Select a measured increment by scaled contribution per new point. | choose |
| `surplusmesh/settings.py` | Bind adaptive controls to both the domain and integrand components. | caps_for, scales_for |
| `surplusmesh/splitbox.py` | Partition one physical axis without changing other axis measures. | split_box |
| `surplusmesh/status.py` | Explain whether an adaptive run exhausted a domain or hit a limit. | Stop, Result |
| `surplusmesh/surrogate.py` | Evaluate a sparse interpolant and its physical-coordinate derivatives. | BasisTerm, PhysicalAxis, Surrogate |
| `surplusmesh/surrogate_moments.py` | Integrate centered surrogate products and decompose axis sensitivity. | Sensitivity, surrogate_covariance, surrogate_sensitivity |
| `surplusmesh/transform.py` | Integrand adapters for explicit differentiable coordinate mappings. | transformed |
| `surplusmesh/vector.py` | Consistent finite scalar or multicomponent evaluation outputs. | components, weighted_sum |
| `surplusmesh/weights.py` | Combine signed exact coefficients before making opaque function calls. | combine_weights |
