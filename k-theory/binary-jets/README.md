# 二元 jet：计数、误收分布和搜索

原定理：[最后一个全忠实截断阶](../the-last-fully-faithful-binary-jet.md) · [等变映射的刻画](../all-equivariant-maps-on-a-jet-algebra.md)。

1. **计数 v2**：[中文 PDF](counting/Binary-jets-v2.pdf) · [证明稿](../counting-fully-faithful-binary-jets-v2.md) · [复算脚本](counting/check-binary-jet-counts-v2.js)。
2. **误收的位置**：[两页中文导读](location/Binary-jet-location-zh.pdf) · [复算脚本](location/check-binary-jet-location.js)。描述偏置二进制极限以及累积分布的最大偏差。
3. **真峰 v2**：[证明、中文说明和证书](peak/Binary-Jet-Peak-v2-Source.zip)。只查幂二分点会选错峰；解压后运行 `node run.cjs`。
4. **四位结构与精确搜索**：[源码、两篇证明及依赖](search/Binary-Jet-Four-Digits-and-Exact-Search.zip)。充分大位长时，整体误收样本的真峰恰有四个非零二进位；只取偶数截断阶时是三个。解压后运行 `node run.cjs --full`。

证明经过内部独立审读；未做外部同行评议或 Lean 形式化。
