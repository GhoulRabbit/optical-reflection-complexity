# The reflection complexity of symplectic jets

Zirun Nie · Qiuzhen College, Tsinghua University · 10 December 2026 · Version 1.0

[Read the paper (PDF)](paper.pdf) · [Paper page](https://ghoulrabbit.github.io/optical-reflection-complexity/) · [TeX source](paper.tex)

## Finite Taylor jets of mirror reflections

Can finite mirrors realize every finite Taylor jet of a symplectic transformation of oriented lines, and how many reflections are needed?

In Euclidean (d+1)-space, every symplectic k-jet fixing a reference oriented line is realized exactly on line space by O_d(k^d) distinct analytic mirror patches on a simple path with strictly positive unit flights.

One explicit analytic symplectic transformation, tangent to the identity and defined by an entire generating function, requires Ω_d(k^d) reflections to match its kth-order Taylor data. No finite smooth word of reflections realizes the germ. Every finite jet tangent to the identity has both kinds of analytic extension.

The upper construction interpolates all homogeneous Hamiltonian errors on a simplex of impact points with assigned linear transport. For a fixed number of reflections the opposite bound yields proper algebraic loci and follows for the explicit example from Lindemann–Weierstrass.

## 有限次反射对辛变换有限阶泰勒展开的实现

哪些有向直线的辛变换能由有限面镜子实现？任意有限阶泰勒展开需要多少次镜面反射？

Tabachnikov 问有限面镜子能实现哪些有向直线空间的局部辛变换。我们证明，任意有限阶泰勒展开都能精确实现。欧氏平面里，阶数加倍时所需镜面反射次数的最坏量级也加倍；三维空间里相应量级变为四倍。文中给出一个明确的解析变换，各个有限阶都有镜面解，但任意一组有限镜面都无法实现其完整局部变换。一般局部变换的完整刻画仍开放。

## Earlier results and problem sources

Plakhov, Tabachnikov and Treschev asked the finite-mirror realization question and compared the dimensions of the underlying functions. The Heidelberg workshop lists it under optical transformations. Glutsyuk proves smooth density, and Bessa and coauthors give a highest-order jet submersion for general-position billiard segments. Here all coefficients are realized together, on a positive-flight path of order-optimal reflection length. The explicit obstruction holds simultaneously at arbitrarily large orders. [Heidelberg optical problem](https://arxiv.org/abs/2602.12896) · [Periscope theorem and earlier question](https://arxiv.org/abs/1602.07961) · [Glutsyuk on smooth density](https://arxiv.org/abs/2005.02657) · [Bessa et al., Theorem 4.8](https://doi.org/10.1016/j.aim.2024.109592) · [Five-factor symplectic decomposition](https://doi.org/10.1016/j.laa.2022.06.009).

## Verification

The standalone Python companion tests the reflection law using rational jet arithmetic, checks exact interpolation on the simplex of directions, and verifies the positive-flight transfer identities. Independent peer review and Lean formalization are pending. [Verification code](verify.py) · [Recorded output](verification.txt).

PDF SHA-256 `564e0a2db61f74154390963278b32ce1f70abe13ae65e9e2c5c30daca529631b`.

## Acknowledgment

I requested results on independently posed problems, with a complete derivation and a comparison to the closest earlier theorem. Astra, an AI assistant from OpenAI, found the optical question, developed the positive-flight construction and transcendence obstruction, checked the derivations, and prepared the manuscript and companion computations. The model belonged to the GPT-6 family.

## Citation

Zirun Nie. The reflection complexity of symplectic jets. Preprint, version 1.0, 10 December 2026. https://ghoulrabbit.github.io/optical-reflection-complexity/
