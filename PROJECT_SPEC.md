# 自适应稀疏网格求积

在低至中维积分域上组合嵌套一维求积差分，用下闭前沿和互异采样预算交付估计、活动指标及函数调用归属。

## 输入与输出

`Box` 定义积分域，`build_grid` 与 `integrate` 执行固定稀疏网格积分，`adaptive` 提供前沿贡献、采样消耗和停止原因。`section`、`transformed` 和 `integrate_pieces` 用于条件截面、显式坐标映射与分片。

## 计算约定

积分域最多十维，使用嵌套中点和复合 Simpson 规则。各层差分在单位网格有理坐标上组合，消项后再查询固定网格。用户函数可逐点或按有序批返回固定宽度向量，自适应对同一坐标复用样本。

## 数值及资源边界

实际函数查询数与符号支撑数分开计量。未被接受的前沿项不进入估计。活动前沿指标用于启发式停止，高阶未测项可能仍有贡献。分片网格在各片分别调用被积函数，共享面会产生各片自己的采样。

## 模块职责

| 模块 | 职责 | 定义 |
| --- | --- | --- |
| `surplusmesh/adaptive.py` | Dimension-adaptive downset growth with auditable measured frontier. | adaptive |
| `surplusmesh/anisotropy.py` | Build weighted total-degree index sets without exploring a dense cube. | level_set |
| `surplusmesh/audit_grid.py` | Measure coefficient cancellation and exact unit-cube monomial moments. | grid_audit |
| `surplusmesh/budget.py` | Control evaluations separately from symbolic support construction. | EvaluationLimit, Budget |
| `surplusmesh/cache.py` | A cache commits a whole missing-node request or leaves itself unchanged. | Samples |
| `surplusmesh/closure.py` | Validate a complete downward-closed combination before sampling. | validate_set |
| `surplusmesh/comparison.py` | Reevaluate an adaptive estimate from its accepted exact grid. | replay |
| `surplusmesh/convergence.py` | Trace changes between nested grids without re-evaluating shared points. | convergence |
| `surplusmesh/difference.py` | Construct hierarchical quadrature increments with exact dyadic keys. | difference |
| `surplusmesh/domain.py` | Finite affine domains preserve physical Jacobian and axis identity. | Box |
| `surplusmesh/evaluator.py` | Honor exact point identities and check batch output cardinality and order. | evaluate |
| `surplusmesh/frontier.py` | Only propose indices whose direct predecessors are all accepted. | frontier |
| `surplusmesh/grid.py` | An immutable sparse combination, reusable across integrands and boxes. | Grid, build_grid, integrate |
| `surplusmesh/indicator.py` | Scale component increments and separate observed surplus from unknown tail. | scaled_size, active_indicator |
| `surplusmesh/indices.py` | Multi-indices and their one-axis predecessor and successor relations. | shift, predecessors, successors, valid_index |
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
| `surplusmesh/transform.py` | Integrand adapters for explicit differentiable coordinate mappings. | transformed |
| `surplusmesh/vector.py` | Consistent finite scalar or multicomponent evaluation outputs. | components, weighted_sum |
| `surplusmesh/weights.py` | Combine signed exact coefficients before making opaque function calls. | combine_weights |
