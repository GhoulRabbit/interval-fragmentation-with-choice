# Fluctuations and extreme spacings in interval fragmentation with choice

Zirun Nie · Qiuzhen College, Tsinghua University · Version 1.0, 26 December 2026

[Paper](paper.pdf) · [Source](paper.tex) · [Checksums](SHA256SUMS)

We answer Maillard and Paquette’s questions on Gaussian fluctuations and the order of the largest interval for max-k and min-k. The empirical spacing law holds for every choice distribution on (0,1].

The longest max-k spacings have a Poisson limit with spatial marks. After rescaling the largest min-k spacing by n^(1/k), for k > 1, we prove tightness in both directions and estimates for both tails. Uniqueness of its limiting distribution remains open. For the general almost sure law we also identify the mass lost to intervals that never split.

## Verification

Compile paper.tex with XeLaTeX until the references stabilize. The fonts are Times New Roman and TeX Gyre Termes Math. The paper gives mathematical proofs. This version does not include a Lean formalization.

The [numerical checks](VERIFICATION.md) cover the normalizations, the covariance at a fixed number of cuts and examples with a cutoff in the choice distribution. See the [recorded output](results.json).

## Problem and version links

[Maillard and Paquette, Choices and intervals, pp. 5–6](https://arxiv.org/pdf/1402.3931v2#page=6) · [Paper page](https://ghoulrabbit.github.io/interval-fragmentation-with-choice/) · [Version 1.0](https://github.com/GhoulRabbit/interval-fragmentation-with-choice/tree/v1.0) · [Citation](CITATION.cff)

How long is the largest interval for max-k and min-k splitting? Is there a central limit theorem for the empirical spacings? We prove a functional central limit theorem and a joint limit with the smallest gaps. The longest max-k spacings have a spatially marked Poisson limit. For min-k with k > 1 the largest gap has order n^(−1/k), with sharp logarithmic upper tails. For a general choice law with upper support endpoint b the limiting mean is b and permanent intervals have total length 1−b.

Maillard 和 Paquette 所问的涨落、收敛速度和最大间隔量级得到解答。最长优先的极端间隔有带位置标记的泊松极限。最短优先时，k 大于 1 的最大间隔量级为 n^(−1/k)，上下尾均有估计。任意选择分布都给出确定的经验极限，其均值等于选择分布支撑集的上端点。

Zirun Nie. Fluctuations and extreme spacings in interval fragmentation with choice. Preprint, version 1.0, 26 December 2026. https://github.com/GhoulRabbit/interval-fragmentation-with-choice/tree/v1.0
