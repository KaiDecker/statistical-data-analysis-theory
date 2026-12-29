# 第2章 均值向量和协方差阵的检验

> 教材第21—35页。采用上传的第二章转录底稿；原表和公式仍有需逐项核对之处。

**原书第21页**

## 学习目标

1. 掌握均值向量及协方差阵的检验方法；
2. 能够用 SPSS 软件或 R 软件实现均值向量及协方差阵的检验，并正确理解输出结果。

在一元统计中，关于正态总体 $N(\mu,\sigma^2)$ 的均值 $\mu$ 和方差 $\sigma^2$ 的各种检验，已给出了常用的 $z$ 检验、$t$ 检验、$F$ 检验和 $\chi^2$ 检验等。对于包含多个指标的正态总体 $N_p(\boldsymbol\mu,\boldsymbol\Sigma)$，各种实际问题同样要求对 $\boldsymbol\mu$ 和 $\boldsymbol\Sigma$ 进行统计推断。例如，要考察某工业行业的生产经营状况、今年与去年相比指标的平均水平有无显著差异，以及各生产经营指标间的波动是否有显著差异，需做检验 $H_0:\boldsymbol\mu=\boldsymbol\mu_0$，$H_1:\boldsymbol\mu\ne\boldsymbol\mu_0$，或 $H_0:\boldsymbol\Sigma=\boldsymbol\Sigma_0$，$H_1:\boldsymbol\Sigma\ne\boldsymbol\Sigma_0$ 等。关于 $\boldsymbol\mu$ 和 $\boldsymbol\Sigma$ 的各种形式的假设检验构成了本章的内容。本章的很多内容是一元的直接推广，但由于多指标问题的复杂性，本章将只列出检验用的统计量，主要详细介绍如何使用这些统计量做检验，对有关检验问题的理论推证则全部略去。本章最后还将介绍有关检验的上机实现。

## 2.1 均值向量的检验

### 2.1.1 一个指标检验的回顾

设从总体 $N(\mu,\sigma^2)$ 中抽取一个样本 $x_1,x_2,\cdots,x_n$，我们要检验假设

$$
H_0:\mu=\mu_0,\quad H_1:\mu\ne\mu_0
$$

**原书第22页**

当 $\sigma^2$ 已知时，用统计量

$$
z=\frac{\bar x-\mu_0}{\sigma}\sqrt n\tag{2.1}
$$

式中，$\bar x=\frac1n\sum_{i=1}^n x_i$ 为样本均值。当假设成立时，统计量 $z$ 遵从正态分布，$z\sim N(0,1)$，从而拒绝域为 $|z|>z_{\alpha/2}$，$z_{\alpha/2}$ 为 $N(0,1)$ 的上 $\alpha/2$ 分位点。

当 $\sigma^2$ 未知时，将

$$
S^2=\sum_{i=1}^n\frac{(x_i-\bar x)^2}{n-1}
$$

作为 $\sigma^2$ 的估计，用统计量

$$
t=\frac{\bar x-\mu_0}{S}\sqrt n\tag{2.2}
$$

来做检验。当假设成立时，$t$ 统计量遵从自由度为 $n-1$ 的 $t$ 分布，$t\sim t_{n-1}$，拒绝域为 $|t|>t_{n-1}(\alpha/2)$，$t_{n-1}(\alpha/2)$ 为 $t_{n-1}$ 的上 $\alpha/2$ 分位点。式（2.2）中的统计量也可改写成如下形式：

$$
t^2=n(\bar x-\mu_0)'(S^2)^{-1}(\bar x-\mu_0)\tag{2.3}
$$

当假设为真时，统计量 $t^2$ 遵从第一自由度为1、第二自由度为 $n-1$ 的 $F$ 分布，简写成 $t^2\sim F_{1,n-1}$，其拒绝域为：

$$
t^2>F_{1,n-1}(\alpha)
$$

$F_{1,n-1}(\alpha)$ 为 $F_{1,n-1}$ 的上 $\alpha$ 分位点。

### 2.1.2 多元均值检验

某工业行业的管理机构想要掌握所属企业的生产经营活动情况，选取了 $p$ 个指标进行考察。根据历史资料的记载，将 $p$ 个指标的历史平均水平记作 $\boldsymbol\mu_0$。今年的 $p$ 个指标平均值与历史资料记载的平均值有无显著差异？若有差异，进一步分析差异主要在哪些指标上。类似这样的问题，就是要对下面的假设

$$
H_0:\boldsymbol\mu=\boldsymbol\mu_0,\quad H_1:\boldsymbol\mu\ne\boldsymbol\mu_0
$$

做检验。检验的思想和步骤与一元相似，可归纳如下：

（1）根据问题的要求提出统计假设 $H_0$ 及 $H_1$；

（2）选取一个合适的统计量，并求出它的抽样分布；

（3）指定 $\alpha$ 风险值（即显著性水平 $\alpha$ 值），并在零假设 $H_0$ 为真的条件下求出能使风险值控制在 $\alpha$ 的临界值 $W$；

（4）建立判别准则；

（5）由样本观测值计算统计量值，再由准则做统计判断，最后对统计判断做出具体的解释。

**原书第23页**

设 $\boldsymbol X_{(\alpha)}=(X_{\alpha1},X_{\alpha2},\cdots,X_{\alpha p})'$（$\alpha=1,2,\cdots,n$）是容量为 $n$ 的一个样本，它们来自均值向量为 $\boldsymbol\mu$，协方差阵为 $\boldsymbol\Sigma$（$\boldsymbol\Sigma>0$ 是正定阵）的 $p$ 元正态总体，对于指定向量 $\boldsymbol\mu_0$，要对下面的假设

$$
H_0:\boldsymbol\mu=\boldsymbol\mu_0,\quad H_1:\boldsymbol\mu\ne\boldsymbol\mu_0\tag{2.4}
$$

做检验。检验的方法与一元相似，将分两种情况讨论。

（1）协方差阵 $\boldsymbol\Sigma$ 已知。

类似于式（2.3）的统计量（注意式（2.3）的形式）是

$$
\chi_0^2=n(\overline{\boldsymbol X}-\boldsymbol\mu_0)'\boldsymbol\Sigma^{-1}(\overline{\boldsymbol X}-\boldsymbol\mu_0)\tag{2.5}
$$

可以证明，在假设 $H_0$ 为真时，统计量 $\chi_0^2$ 遵从自由度为 $p$ 的 $\chi^2$ 分布；事实上由1.5节 $\overline{\boldsymbol X}-\boldsymbol\mu\sim N_p(\boldsymbol 0,\frac1n\boldsymbol\Sigma)$ 知，当 $H_0:\boldsymbol\mu=\boldsymbol\mu_0$ 成立时，由多元正态分布的性质（4），有

$$
(\overline{\boldsymbol X}-\boldsymbol\mu_0)'(\tfrac1n\boldsymbol\Sigma)^{-1}(\overline{\boldsymbol X}-\boldsymbol\mu_0)=n(\overline{\boldsymbol X}-\boldsymbol\mu_0)'\boldsymbol\Sigma^{-1}(\overline{\boldsymbol X}-\boldsymbol\mu_0)\sim\chi^2(p)
$$

统计量 $\chi_0^2$ 实质上是样本均值 $\overline{\boldsymbol X}$ 与已知平均水平 $\boldsymbol\mu_0$ 之间的马氏距离的 $n$ 倍，这个值越大，$\boldsymbol\mu$ 与 $\boldsymbol\mu_0$ 相等的可能性就越小，因而在备择假设 $H_1$ 成立时，$\chi_0^2$ 有变大的趋势，所以拒绝域应取 $\chi_0^2$ 值较大的右侧部分。式中，$\overline{\boldsymbol X}$ 是样本均值；$n$ 是样本容量。

> 【疑似原文表述不严谨】按第一章马氏距离定义，这里严格说是马氏距离**平方**的 $n$ 倍。保留原文。

当给定显著性水平 $\alpha$ 后，由样本值可以计算出 $\chi_0^2$ 的值。当

$$
\chi_0^2=n(\overline{\boldsymbol X}-\boldsymbol\mu_0)'\boldsymbol\Sigma^{-1}(\overline{\boldsymbol X}-\boldsymbol\mu_0)\geq\chi_p^2(\alpha)
$$

时，便拒绝零假设 $H_0$，说明均值 $\boldsymbol\mu$ 不等于 $\boldsymbol\mu_0$，其中 $\chi_p^2(\alpha)$ 是自由度为 $p$ 的 $\chi^2$ 分布的上 $\alpha$ 分位点。即

$$
P\{\chi_0^2>\chi_p^2(\alpha)\}=\alpha
$$

（2）协方差阵 $\boldsymbol\Sigma$ 未知。

此时 $\boldsymbol\Sigma$ 的无偏估计是 $\widehat{\boldsymbol\Sigma}=\frac{\boldsymbol L}{(n-1)}$，类似于式（2.3）的统计量是

$$
\begin{aligned}T^2&=n(\overline{\boldsymbol X}-\boldsymbol\mu_0)'\widehat{\boldsymbol\Sigma}^{-1}(\overline{\boldsymbol X}-\boldsymbol\mu_0)\\&=n(n-1)(\overline{\boldsymbol X}-\boldsymbol\mu_0)'\boldsymbol L^{-1}(\overline{\boldsymbol X}-\boldsymbol\mu_0)\end{aligned}\tag{2.6}
$$

可以证明，统计量 $T^2$ 遵从参数为 $p,n-1$ 的 $T^2$ 分布，即 $T^2\sim T_{p,n-1}^2$。统计量 $T^2$ 实际上也是样本均值 $\overline{\boldsymbol X}$ 与已知均值向量 $\boldsymbol\mu_0$ 之间的马氏距离，这个值越大，$\boldsymbol\mu$ 与 $\boldsymbol\mu_0$ 相等的可能性就越小。因而在备择假设成立时，$T^2$ 的值有变大的趋势，所以拒绝域可取 $T^2$ 值较大的右侧部分。因此，在给定显著性水平 $\alpha$ 后，由样本的数值可以计算出 $T^2$ 值。当

$$
T^2>T_{p,n-1}^2(\alpha)\tag{2.7}
$$

时，便拒绝零假设 $H_0$。$T_{p,n-1}^2(\alpha)$ 为 $T_{p,n-1}^2$ 的上 $\alpha$ 分位点。

$T^2$ 分布的5%及1%的分位点已列成专表，可从网上下载。

由1.5节内容可知，将 $T^2$ 统计量乘上一个适当的常数后，便成为 $F$ 统计量，也可用

**原书第24页**

$F$ 分布表获得零假设的拒绝域，即

$$
\left\{\frac{n-p}{(n-1)p}T^2>F_{p,n-p}(\alpha)\right\}\tag{2.8}
$$

关于 $\chi_0^2$，$T^2$ 的合理性及推证见参考文献［3］。

在实际工作中，一元检验与多元检验可以联合使用，多元检验具有概括和全面考察的特点，而一元检验容易发现各指标之间的关系和差异，能帮助我们找出存在差异的侧重面，提供了更多的统计分析信息。

### 2.1.3 两总体均值的比较

在许多实际问题中，往往要比较两个总体的平均水平之间有无差异。例如，两所大学新生录取成绩是否有明显差异。研究职工工资总额的构成情况，若按国民经济行业分组，就是要研究工业与建筑业这两个行业之间是否有明显的不同；同理，可按工业领导关系（中央、省、市、县属工业）分组，也可按工业行业分组。组与组之间的工资总额构成有无显著差异，本质上就是两个总体的均值向量是否相等，这类问题通常也称为两样本问题。两总体均值的比较问题又可分为两总体协方差阵相等与两总体协方差阵不相等两种情形。

#### 1. 协方差阵相等的情形

设 $\boldsymbol X_{(\alpha)}=(X_{\alpha1},X_{\alpha2},\cdots,X_{\alpha p})'$（$\alpha=1,2,\cdots,n_1$）为来自 $p$ 元正态总体 $N_p(\boldsymbol\mu_1,\boldsymbol\Sigma)$ 的容量为 $n_1$ 的样本，$\boldsymbol Y_{(\alpha)}=(Y_{\alpha1},Y_{\alpha2},\cdots,Y_{\alpha p})'$（$\alpha=1,2,\cdots,n_2$）为来自 $p$ 元正态总体 $N_p(\boldsymbol\mu_2,\boldsymbol\Sigma)$ 的容量为 $n_2$ 的样本，且两样本相互独立，$n_1>p$，$n_2>p$，假定两总体协方差阵相等但未知，现对假设

$$
H_0:\boldsymbol\mu_1=\boldsymbol\mu_2,\quad H_1:\boldsymbol\mu_1\ne\boldsymbol\mu_2\tag{2.9}
$$

进行检验。与前面类似的统计量的形式为：

$$
T^2=\frac{n_1n_2}{n_1+n_2}(\overline{\boldsymbol X}-\overline{\boldsymbol Y})'\widehat{\boldsymbol\Sigma}^{-1}(\overline{\boldsymbol X}-\overline{\boldsymbol Y})\tag{2.10}
$$

式中，$\overline{\boldsymbol X}=\frac1{n_1}\sum_{\alpha=1}^{n_1}\boldsymbol X_{(\alpha)}$，$\overline{\boldsymbol Y}=\frac1{n_2}\sum_{\alpha=1}^{n_2}\boldsymbol Y_{(\alpha)}$；$n_1,n_2$ 是样本容量；$\widehat{\boldsymbol\Sigma}=\frac{\boldsymbol L_x+\boldsymbol L_y}{n_1+n_2-2}$，是协方差阵 $\boldsymbol\Sigma$ 的估计量；$\boldsymbol L_x=\sum_{\alpha=1}^{n_1}(\boldsymbol X_{(\alpha)}-\overline{\boldsymbol X})(\boldsymbol X_{(\alpha)}-\overline{\boldsymbol X})'$，$\boldsymbol L_y=\sum_{\alpha=1}^{n_2}(\boldsymbol Y_{(\alpha)}-\overline{\boldsymbol Y})(\boldsymbol Y_{(\alpha)}-\overline{\boldsymbol Y})'$。

当假设 $H_0:\boldsymbol\mu_1=\boldsymbol\mu_2$ 成立时，$T^2\sim T^2_{p,n_1+n_2-2}$，从而

$$
\frac{n_1+n_2-p-1}{(n_1+n_2-2)p}T^2\sim F_{p,n_1+n_2-p-1}\tag{2.11}
$$

当备择假设 $H_1:\boldsymbol\mu_1\ne\boldsymbol\mu_2$ 成立时，$\frac{n_1+n_2-p-1}{(n_1+n_2-2)p}T^2=F^*$ 有变大的趋势，因为 $T^2$ 的值与总体均值的马氏距离 $(\overline{\boldsymbol X}-\overline{\boldsymbol Y})'\widehat{\boldsymbol\Sigma}^{-1}(\overline{\boldsymbol X}-\overline{\boldsymbol Y})$ 成正比，$T^2$ 的值越大，说明两总体的均值很接近的可能性越小，因而拒绝域可以取 $F^*$ 值较大的右侧区域，即当给定显著性水平 $\alpha$ 的值时，若

**原书第25页**

$$
F^*>F_{p,n_1+n_2-p-1}(\alpha)\tag{2.12}
$$

拒绝 $H_0$，否则没有足够理由拒绝 $H_0$。

#### 2. 协方差阵不相等的情形

设从两个总体 $N_p(\boldsymbol\mu_1,\boldsymbol\Sigma_1)$ 和 $N_p(\boldsymbol\mu_2,\boldsymbol\Sigma_2)$ 中分别抽取容量为 $n_1$ 和 $n_2$ 的两个样本，$\boldsymbol X_{(\alpha)}=(X_{\alpha1},X_{\alpha2},\cdots,X_{\alpha p})'$（$\alpha=1,2,\cdots,n_1$），$\boldsymbol Y_{(\alpha)}=(Y_{\alpha1},Y_{\alpha2},\cdots,Y_{\alpha p})'$（$\alpha=1,2,\cdots,n_2$），$n_1>p,n_2>p$，假定两总体协方差阵不相等，我们考虑对假设式（2.9）做检验。这是著名的 Behrens-Fisher 问题。长期以来，统计学家用许多方法试图解决这个问题。当 $\boldsymbol\Sigma_1$ 与 $\boldsymbol\Sigma_2$ 相差很大时，$T^2$ 统计量的形式为：

$$
\begin{aligned}T^2&=(\overline{\boldsymbol X}-\overline{\boldsymbol Y})'\left[\frac{\boldsymbol L_x}{n_1(n_1-1)}+\frac{\boldsymbol L_y}{n_2(n_2-1)}\right]^{-1}(\overline{\boldsymbol X}-\overline{\boldsymbol Y})\\&=(\overline{\boldsymbol X}-\overline{\boldsymbol Y})'\boldsymbol S_*^{-1}(\overline{\boldsymbol X}-\overline{\boldsymbol Y})\end{aligned}\tag{2.13}
$$

式中，$\overline{\boldsymbol X}$，$\overline{\boldsymbol Y}$，$\boldsymbol L_x$ 和 $\boldsymbol L_y$ 的统计含义与前相同，$\boldsymbol S_*=\frac{\boldsymbol L_x}{n_1(n_1-1)}+\frac{\boldsymbol L_y}{n_2(n_2-1)}$。再令

$$
\begin{aligned}f^{-1}={}&(n_1^3-n_1^2)^{-1}\left[(\overline{\boldsymbol X}-\overline{\boldsymbol Y})'\boldsymbol S_*^{-1}\left(\frac{\boldsymbol L_x}{n_1-1}\right)\boldsymbol S_*^{-1}(\overline{\boldsymbol X}-\overline{\boldsymbol Y})\right]^2T^{-4}\\&+(n_2^3-n_2^2)^{-1}\left[(\overline{\boldsymbol X}-\overline{\boldsymbol Y})'\boldsymbol S_*^{-1}\frac{\boldsymbol L_y}{n_2-1}\boldsymbol S_*^{-1}(\overline{\boldsymbol X}-\overline{\boldsymbol Y})\right]^2T^{-4}\end{aligned}
$$

当假设式（2.9）的 $H_0$ 成立时，可以证明（见参考文献［3］）$\left(\frac{f-p+1}{fp}\right)T^2$ 近似遵从第一自由度为 $p$、第二自由度为 $f-p+1$ 的 $F$ 分布，即

$$
\left(\frac{f-p+1}{fp}\right)T^2\sim F_{p,f-p+1}\tag{2.14}
$$

当 $\min(n_1,n_2)\to\infty$ 时，$T^2$ 近似于 $\chi_p^2$。

### 2.1.4 多总体均值的检验

在许多实际问题中，我们要研究的总体往往不止两个。例如，要对全国工业行业的生产经营状况做比较时，一个行业可以看成一个总体，此时要研究的总体多达几十甚至几百个，就需要运用多元方差分析的知识。多元方差分析是一元方差分析的直接推广。为了便于理解多元方差分析的方法，我们先回顾一元方差分析。

设有 $r$ 个总体 $G_1,G_2,\cdots,G_r$，它们的分布分别是一元正态 $N(\mu_1,\sigma^2)$，$N(\mu_2,\sigma^2)$，$\cdots$，$N(\mu_r,\sigma^2)$，从各个总体中抽取的样本如下：

$$
\begin{aligned}X_1^{(1)},X_2^{(1)},\cdots,X_{n_1}^{(1)}&\sim N(\mu_1,\sigma^2)\\X_1^{(2)},X_2^{(2)},\cdots,X_{n_2}^{(2)}&\sim N(\mu_2,\sigma^2)\\&\vdots\\X_1^{(r)},X_2^{(r)},\cdots,X_{n_r}^{(r)}&\sim N(\mu_r,\sigma^2)\end{aligned}
$$

假设 $r$ 个总体的方差相等，要检验的假设就是

**原书第26页**

$$
H_0:\mu_1=\cdots=\mu_r,\quad H_1:\text{至少存在 }i\ne j,\text{使得 }\mu_i\ne\mu_j
$$

这个检验的统计量与下列平方和密切相关：

$$
\begin{aligned}\text{组间平方和 }SS(TR)&=\sum_{k=1}^r n_k(\bar X_k-\bar X)^2\\\text{组内平方和 }SSE&=\sum_{k=1}^r\sum_{j=1}^{n_k}(X_j^{(k)}-\bar X_k)^2\\\text{总平方和 }SST&=\sum_{k=1}^r\sum_{j=1}^{n_k}(X_j^{(k)}-\bar X)^2\end{aligned}
$$

式中，$\bar X_k=\frac1{n_k}\sum_{j=1}^{n_k}X_j^{(k)}$ 是第 $k$ 组的均值；$\bar X=\frac1n\sum_{k=1}^r\sum_{j=1}^{n_k}X_j^{(k)}$ 是总均值；$n=n_1+n_2+\cdots+n_r$。

一元统计中，构造 $F$ 统计量的方法是

$$
\frac{\text{组间平方和/自由度}}{\text{组内平方和/自由度}}
$$

即

$$
F=\frac{SS(TR)/(r-1)}{SSE/(n-r)}
$$

当假设为真时，$F$ 统计量遵从自由度为 $(r-1,n-r)$ 的 $F$ 分布，记为 $F\sim F_{r-1,n-r}$，零假设的拒绝域为：

$$
F>F_{r-1,n-r}(\alpha)
$$

将上述方法推广到多元，就是设有 $r$ 个总体 $G_1,G_2,\cdots,G_r$，从这 $r$ 个总体中抽取独立样本如下：

$$
\begin{aligned}\boldsymbol X_1^{(1)},\boldsymbol X_2^{(1)},\cdots,\boldsymbol X_{n_1}^{(1)}&\sim N_p(\boldsymbol\mu_1,\boldsymbol\Sigma)\\\boldsymbol X_1^{(2)},\boldsymbol X_2^{(2)},\cdots,\boldsymbol X_{n_2}^{(2)}&\sim N_p(\boldsymbol\mu_2,\boldsymbol\Sigma)\\&\vdots\\\boldsymbol X_1^{(r)},\boldsymbol X_2^{(r)},\cdots,\boldsymbol X_{n_r}^{(r)}&\sim N_p(\boldsymbol\mu_r,\boldsymbol\Sigma)\end{aligned}
$$

样本 $\{\boldsymbol X_j^{(k)}\}$（$k=1,2,\cdots,r$；$j=1,2,\cdots,n_k$）相互独立，要检验的假设就是

$$
H_0:\boldsymbol\mu_1=\boldsymbol\mu_2=\cdots=\boldsymbol\mu_r,\quad H_1:\text{至少存在 }i\ne j,\text{使得 }\boldsymbol\mu_i\ne\boldsymbol\mu_j\tag{2.15}
$$

用类似于一元方差分析的办法，前面所述的三个平方和就变成了矩阵，形式如下：

$$
\begin{aligned}\boldsymbol B&=SS(TR)=\sum_{k=1}^r n_k(\overline{\boldsymbol X}_k-\overline{\boldsymbol X})(\overline{\boldsymbol X}_k-\overline{\boldsymbol X})'\\\boldsymbol E&=SSE=\sum_{k=1}^r\sum_{j=1}^{n_k}(\boldsymbol X_j^{(k)}-\overline{\boldsymbol X}_k)(\boldsymbol X_j^{(k)}-\overline{\boldsymbol X}_k)'\\\boldsymbol W&=SST=\sum_{k=1}^r\sum_{j=1}^{n_k}(\boldsymbol X_j^{(k)}-\overline{\boldsymbol X})(\boldsymbol X_j^{(k)}-\overline{\boldsymbol X})'\end{aligned}\tag{2.16}
$$

很显然，$\boldsymbol W=\boldsymbol B+\boldsymbol E$。

关于 $\boldsymbol B$ 的检验可用 Wilks $\Lambda$ 分布，再转化为 $F$ 分布，具体可参考1.5节。

**原书第27页**

## 2.2 协方差阵的检验

上面讨论了多元正态分布均值的检验，但这仅研究了问题的一个方面，倘若要探究不同总体的平均水平（均值）的波动幅度，前面介绍的方法就无能为力了。本节所介绍的协方差阵的检验可以解决该类问题。

### 2.2.1 检验 $\boldsymbol\Sigma=\boldsymbol\Sigma_0$

设 $\boldsymbol X_1,\boldsymbol X_2,\cdots,\boldsymbol X_n$ 是来自正态总体 $N_p(\boldsymbol\mu,\boldsymbol\Sigma)$ 的一个样本，$\boldsymbol\Sigma_0$ 是已知的正定矩阵，要检验

$$
H_0:\boldsymbol\Sigma=\boldsymbol\Sigma_0,\quad H_1:\boldsymbol\Sigma\ne\boldsymbol\Sigma_0\tag{2.17}
$$

检验假设式（2.17）所用的统计量是

$$
M=(n-1)[\ln|\boldsymbol\Sigma_0|-p-\ln|\widehat{\boldsymbol\Sigma}|+\operatorname{tr}(\widehat{\boldsymbol\Sigma}\boldsymbol\Sigma_0^{-1})]\tag{2.18}
$$

式中，$\widehat{\boldsymbol\Sigma}=\frac{\boldsymbol L}{n-1}$，是样本协方差阵。关于统计量 $M$ 的推证过程见参考文献［1］。柯林（Korin，1968）已导出 $M$ 的极限分布和近似分布，并对小的 $n$ 给出了表，即当 $p\leq10$，$n\leq75$，$\alpha=0.05$ 及 $\alpha=0.01$ 时 $M$ 的 $\alpha$ 分位点表。当 $p>10$ 或 $n>75$ 时，$M$ 近似于 $bF(f_1,f_2)$，记作

$$
M\approx bF(f_1,f_2)\tag{2.19}
$$

其中，

$$
D_1=\frac{2p+1-\frac2{p+1}}{6(n-1)};\quad D_2=\frac{(p-1)(p+2)}{6(n-1)^2};\quad f_1=\frac{p(p+1)}2;\quad f_2=\frac{f_1+2}{D_2-D_1^2};\quad b=\frac{f_1}{1-D_1-\frac{f_1}{f_2}}.
$$

### 2.2.2 检验 $\boldsymbol\Sigma_1=\boldsymbol\Sigma_2=\cdots=\boldsymbol\Sigma_r$

上面讨论的检验 $\boldsymbol\Sigma=\boldsymbol\Sigma_0$ 是帮助我们分析当前的波动幅度与过去的波动情形有无显著差异。但在实际问题中我们往往面临多个总体，需要了解这多个总体之间的波动幅度有无明显的差异。例如在研究职工工资构成时，若按工业行业分组，就有采掘业、制造业、文化教育、金融保险等，不同行业间工资总额的构成存在波动，研究波动是否存在显著的差异，就是做行业间协方差阵相等性的检验。用统计理论来描述就是：

设有 $r$ 个总体，从各个总体中抽取样品如下：

$$
\begin{aligned}\boldsymbol X_1^{(1)},\boldsymbol X_2^{(1)},\cdots,\boldsymbol X_{n_1}^{(1)}&\sim N_p(\boldsymbol\mu_1,\boldsymbol\Sigma_1)\\\boldsymbol X_1^{(2)},\boldsymbol X_2^{(2)},\cdots,\boldsymbol X_{n_2}^{(2)}&\sim N_p(\boldsymbol\mu_2,\boldsymbol\Sigma_2)\\&\vdots\\\boldsymbol X_1^{(r)},\boldsymbol X_2^{(r)},\cdots,\boldsymbol X_{n_r}^{(r)}&\sim N_p(\boldsymbol\mu_r,\boldsymbol\Sigma_r)\end{aligned}
$$

**原书第28页**

$$
n=n_1+n_2+\cdots+n_r
$$

此时要检验的假设是

$$
H_0:\boldsymbol\Sigma_1=\boldsymbol\Sigma_2=\cdots=\boldsymbol\Sigma_r,\quad H_1:\{\boldsymbol\Sigma_i\}\text{ 不全相等}\tag{2.20}
$$

检验所用的统计量为：

$$
M=(n-r)\ln\left|\frac{\boldsymbol L}{(n-r)}\right|-\sum_{i=1}^r(n_i-1)\ln\left|\frac{\boldsymbol L_i}{(n_i-1)}\right|\tag{2.21}
$$

其中

$$
\begin{aligned}\boldsymbol L_k&=\sum_{i=1}^{n_k}(\boldsymbol X_i^{(k)}-\overline{\boldsymbol X}_k)(\boldsymbol X_i^{(k)}-\overline{\boldsymbol X}_k)'\\\overline{\boldsymbol X}_k&=\frac1{n_k}\sum_{i=1}^{n_k}\boldsymbol X_i^{(k)},\quad k=1,2,\cdots,r\\\boldsymbol L&=\sum_{k=1}^r\boldsymbol L_i\end{aligned}
$$

> 【疑似原文错误】最后一式求和指标为 $k$，被求和项下标印为 $i$；应核对是否为 $\boldsymbol L=\sum_{k=1}^r\boldsymbol L_k$。原式照录。

当 $r,p,n$ 不大且 $n_1=n_2=\cdots=n_r=n_0$ 时，本书电子附表4中列出了 $M$ 的上 $\alpha$ 分位点；当 $r,p,n$ 较大且 $\{n_i\}$ 互不相等时，该表中未列出对应的临界值，此时可用 $F$ 分布去近似，$M$ 近似于 $bF(f_1,f_2)$，记作

$$
M\approx bF(f_1,f_2)\tag{2.22}
$$

其中

$$
f_1=\frac{p(p+1)(r-1)}2,\quad f_2=\frac{f_1+2}{d_2-d_1^2},\quad b=\frac{f_1}{1-d_1-\frac{f_1}{f_2}}
$$

$$
d_1=\begin{cases}\dfrac{2p^2+3p-1}{6(p+1)(r-1)}\left(\displaystyle\sum_{i=1}^r\dfrac1{n_i-1}-\dfrac1{n-r}\right),&\text{至少有一对 }n_i\ne n_j\\[6pt]\dfrac{(2p^2+3p-1)(r+1)}{6(p+1)(n-r)},&n_1=n_2=\cdots=n_r\end{cases}
$$

$$
d_2=\begin{cases}\dfrac{(p-1)(p+2)}{6(r-1)}\left[\displaystyle\sum_{i=1}^r\dfrac1{(n_i-1)^2}-\dfrac1{(n-r)^2}\right],&\text{至少有一对 }n_i\ne n_j\\[6pt]\dfrac{(p-1)(p+2)(r^2+r+1)}{6(n-r)^2},&n_1=n_2=\cdots=n_r\end{cases}
$$

关于协方差阵检验的具体例子可参见参考文献［4］。

## 2.3 有关检验的上机实现

### 例2-1

为了对比分析我国河北省、江苏省、浙江省的经济发展水平，分别选取2016年这三个省份经济发展较好的前五大城市，并以人均地区生产总值、地区生产总值增长率、公共财政收入、公共财政支出、年末金融机构存款（年末金融机构人民币存款余额）、年末金融机构贷款（年末金融机构人民币贷款余额）这6个评价指标来衡量这些城市的经济发展水平。具体6项指标的数据如表2-1所示（数据来源于2017年《中国城市统计年鉴》）。

**原书第29页**

**表2-1**

| 省份 | 城市 | 人均地区生产总值（元） | 地区生产总值增长率（%） | 公共财政收入（万元） | 公共财政支出（万元） | 年末金融机构存款（万元） | 年末金融机构贷款（万元） |
|---|---|---:|---:|---:|---:|---:|---:|
| 河北省 | 石家庄市 | 55 177 | 6.80 | 4 107 238 | 7 461 188 | 110 779 000 | 51 758 900 |
| 河北省 | 唐山市 | 81 239 | 6.80 | 3 550 699 | 6 425 412 | 82 798 680 | 49 749 952 |
| 河北省 | 秦皇岛市 | 73 755 | 7.00 | 1 160 083 | 2 455 712 | 25 848 868 | 15 264 501 |
| 河北省 | 沧州市 | 47 425 | 7.90 | 2 203 968 | 5 048 978 | 42 987 063 | 24 747 228 |
| 河北省 | 廊坊市 | 58 972 | 8.00 | 3 387 244 | 5 089 037 | 61 798 824 | 4 9052 475 |
| 江苏省 | 南京市 | 127 264 | 8.00 | 1 426 000 | 11 738 400 | 276 335 510 | 216 812 775 |
| 江苏省 | 无锡市 | 141 258 | 7.50 | 8 750 000 | 8 673 600 | 141 013 973 | 103 829 309 |
| 江苏省 | 常州市 | 122 721 | 8.50 | 4 802 900 | 5 081 100 | 85 408 245 | 60 431 550 |
| 江苏省 | 苏州市 | 145 556 | 7.50 | 17 300 400 | 16 171 100 | 258 642 564 | 219 244 382 |
| 江苏省 | 镇江市 | 120 603 | 9.30 | 2 930 100 | 3 629 400 | 47 059 945 | 34 443 576 |
| 浙江省 | 杭州市 | 124 286 | 9.60 | 14 023 826 | 14 043 065 | 325 146 405 | 254 648 309 |
| 浙江省 | 宁波市 | 110 656 | 7.10 | 11 145 409 | 12 892 601 | 161 960 114 | 158 067 586 |
| 浙江省 | 嘉兴市 | 83 968 | 7.05 | 3 879 341 | 4 421 926 | 66 302 180 | 51 852 269 |
| 浙江省 | 绍兴市 | 96 204 | 5.52 | 3 903 010 | 4 560 959 | 72 633 137 | 61 111 742 |
| 浙江省 | 舟山市 | 107 463 | 11.35 | 1 203 248 | 2 505 417 | 18 078 318 | 14 840 103 |

> 【原文排版待核】廊坊市贷款数字的千位分组在原表中印为“4 9052 475”，照录，数字连写为49052475。

在 SPSS 软件的数据窗口依次定义变量，并输入以上数据。表2-1的数据中，不同的省份可以看作不同的总体，因此数据分别来自3个总体。下面尝试对3个不同省份的经济发展水平进行比较。

在进行比较分析之前，首先要对各数据是否遵从多元正态分布进行检验。然而，遗憾的是，多元正态性检验在常见的统计软件中并不容易实现。在实际工作中，往往借助于考察每一个变量的结果来对向量的分布做出判断，并且当数据量较大且没有明显的证据表明所得数据不遵从多元正态分布时，通常认为数据来自多元正态总体。SPSS 软件提供了对单变量进行正态性检验的功能。

对上述数据，在 SPSS 数据窗口依次点选 Analyze→Descriptive Statistics→Explore 进入 Explore 对话框，可以看到所有变量名及变量标签均出现在左边的列表框中，将人均地区生产总值、地区生产总值增长率、公共财政收入、公共财政支出、年末金融机构存款和年末金融机构贷款6个变量选入 Dependent List 框中，点击右侧的 Plots 按钮进入 Plots 对话框，选中 Normality plots with tests 复选项以输出有关正态性检验的图表，点击 Continue 继续，点击 OK 运行，则可得到如下结果（见输出结果2-1，其他输出结果略）。

![表2-1 原始经济指标数据（原书第29页）][c02-p029-01]

**原书第30页**

**输出结果2-1　Tests of Normality**

| 变量 | Kolmogorov-Smirnovᵃ Statistic | df | Sig. | Shapiro-Wilk Statistic | df | Sig. |
|---|---:|---:|---:|---:|---:|---:|
| 人均地区生产总值 | .145 | 15 | .200\* | .945 | 15 | .454 |
| 地区生产总值增长率 | .277 | 15 | .003 | .822 | 15 | .007 |
| 公共财政收入 | .296 | 15 | .001 | .801 | 15 | .004 |
| 公共财政支出 | .230 | 15 | .031 | .883 | 15 | .052 |
| 年末金融机构存款 | .234 | 15 | .026 | .848 | 15 | .016 |
| 年末金融机构贷款 | .311 | 15 | .000 | .804 | 15 | .004 |

\*. This is a lower bound of the true significance.

a. Lilliefors Significance Correction

此表给出了对每个变量进行正态性检验的结果，因为该例中样本量较小，而 Kolmogorov-Smirnov 检验适用于样本量较大的情形，所以此处选用 Shapiro-Wilk 统计量。由 Sig. 值可以看出，在0.05的显著性水平下，只有人均地区生产总值和公共财政支出两个变量遵从正态分布。因此，下面分析中我们仅对这两个变量进行比较，并认为两个变量组成的随机向量服从二元正态分布（尽管事实上也许并非如此）。人均地区生产总值和公共财政支出这两个指标基本能衡量地区的经济发展水平，尤其是人均地区生产总值可以对地区经济水平做出近似的度量。

> 【原文表述提示】未拒绝单变量正态性的零假设不等于证明正态性；各边缘变量正态也不必然推出联合正态。原书已用括号提示这一限制。

SPSS 的 General Linear Model 模块可以完成多元正态分布有关均值与方差的检验。首先，依次点选 Analyze→General Linear Model→Multivariate 进入 Multivariate 对话框，将人均地区生产总值和公共财政支出两个变量选入 Dependent Variables 框，将省份选入 Fixed Factor(s) 框，点击 OK 运行，则可得到如下结果（见输出结果2-2）。

**输出结果2-2　Between-Subjects Factors**

| 因素 | 类别 | N |
|---|---|---:|
| 省份 | 河北省 | 5 |
| 省份 | 江苏省 | 5 |
| 省份 | 浙江省 | 5 |

**Multivariate Testsᵃ**（跨原书第30—31页）

| Effect | 统计量 | Value | F | Hypothesis df | Error df | Sig. |
|---|---|---:|---:|---:|---:|---:|
| Intercept | Pillai's Trace | .987 | 427.905ᵇ | 2.000 | 11.000 | .000 |
| Intercept | Wilks' Lambda | .013 | 427.905ᵇ | 2.000 | 11.000 | .000 |
| Intercept | Hotelling's Trace | 77.801 | 427.905ᵇ | 2.000 | 11.000 | .000 |
| Intercept | Roy's Largest Root | 77.801 | 427.905ᵇ | 2.000 | 11.000 | .000 |
| 省份 | Pillai's Trace | .866 | 4.580 | 4.000 | 24.000 | .007 |
| 省份 | Wilks' Lambda | .134 | 9.505ᵇ | 4.000 | 22.000 | .000 |
| 省份 | Hotelling's Trace | 6.441 | 16.104 | 4.000 | 20.000 | .000 |
| 省份 | Roy's Largest Root | 6.441 | 38.648ᶜ | 2.000 | 12.000 | .000 |

![输出结果2-1 正态性检验（原书第30页）][c02-p030-01]

![输出结果2-2 组别与多变量检验（原书第30页）][c02-p030-02]

**原书第31页**

a. Design: Intercept + 省份

b. Exact statistic

c. The statistic is an upper bound on F that yields a lower bound on the significance level.

上面第一张表是分别来自三个省份的样本数据个数。第二张表是多变量检验表，该表给出了几个统计量，由 Sig. 值可以看到，三个省份的综合经济水平有显著差异。实际上，General Linear Model 拟合了下面的模型：

$$
\boldsymbol Y=\boldsymbol\beta_0+\boldsymbol\beta_1\boldsymbol X+\boldsymbol\varepsilon
$$

式中，$\boldsymbol Y=(\text{人均地区生产总值，公共财政支出})'$；$\boldsymbol X$ 为省份。

输出结果2-2中的第二张表是多变量检验表，它实际上是对该线性模型显著性的检验结果，此处有常数项 $\boldsymbol\beta_0$ 是因为不能肯定模型过原点。模型通过了显著性检验，意味着省份对 $\boldsymbol Y$ 有显著影响，即不同省份的经济发展水平是不同的。

输出结果2-3给出了每个指标的分析结果，同时给出了每个指标的方差来源，包括校正模型、截距、主效应（省份）、误差及总的方差来源，还给出了自由度、均方、$F$ 统计量及 Sig. 值。其中，第三列给出了用 Type Ⅲ 方法计算的偏差平方和。SPSS 软件给出了4种计算偏差平方和的方法，可以根据方差分析中是否存在交互效应及设计是否平衡等不同情况选择不同的计算方法。此处只有一个因素即省份，使用默认方法即可。由结果中的 Sig. 值可以看出，三个省份只有在人均地区生产总值上存在显著差异，而在公共财政支出上不存在显著差异。

![输出结果2-2 续表（原书第31页）][c02-p031-01]

![输出结果2-3 主体间效应检验（原书第31页）][c02-p031-02]

**原书第32页**

**输出结果2-3　Tests of Between-Subjects Effects**

| Source | Dependent Variable | Type Ⅲ Sum of Squares | df | Mean Square | F | Sig. |
|---|---|---:|---:|---:|---:|---:|
| Corrected Model | 人均地区生产总值 | 11785686950.800ᵃ | 2 | 5892843475.400 | 32.100 | .000 |
| Corrected Model | 公共财政支出 | 36252109674988.940ᵇ | 2 | 18126054837494.470 | .937 | .419 |
| Intercept | 人均地区生产总值 | 149310194880.600 | 1 | 149310194880.600 | 813.333 | .000 |
| Intercept | 公共财政支出 | 809571737495401.400 | 1 | 809571737495401.400 | 41.851 | .000 |
| 省份 | 人均地区生产总值 | 11785686950.800 | 2 | 5892843475.400 | 32.100 | .000 |
| 省份 | 公共财政支出 | 36252109674988.940 | 2 | 18126054837494.470 | .937 | .419 |
| Error | 人均地区生产总值 | 2202938039.600 | 12 | 183578169.967 | | |
| Error | 公共财政支出 | 232128090761966.400 | 12 | 19344007563497.200 | | |
| Total | 人均地区生产总值 | 163298819871.000 | 15 | | | |
| Total | 公共财政支出 | 1077951937932357.000 | 15 | | | |
| Corrected Total | 人均地区生产总值 | 13988624990.400 | 14 | | | |
| Corrected Total | 公共财政支出 | 268380200436955.340 | 14 | | | |

a. R Squared = .843 (Adjusted R Squared = .816)

b. R Squared = .135 (Adjusted R Squared = -.009)

在实际工作中，我们往往更希望知道差别的来源，即哪些省份的经济发展水平存在显著差异。对此，可以在 General Linear Model 主对话框中选择 Contrasts，点击进入 Contrasts 对话框，在下方 Change Contrast 框中，打开 Contrast 右侧的下拉框并选择 Simple，此时下侧的 Reference Category 被激活，默认是 Last 被选中，表明第一个和第二个省份均与第三个省份做比较，若选中 First，则分别将第二、三个省份与第一个省份做比较。点击 Change 按钮，Continue 继续，OK 运行即可。另外，也可在 Multivariate 主对话框中点击 Options 按钮，进入 Options 对话框，在上方 Estimated Marginal Means 框架中，把省份选入右边 Display Means for 框中，则可输出不同省份各指标的均值，选中中下方的 Compare main effects 复选框，则输出不同年份各指标比较的结果。在下方的 Display 框架中，提供了很多可选的统计量或中间结果，选中 Homogeneity tests 复选项进行各省份数据协方差阵相等的检验，点击 Continue 继续，OK 运行即可。由于第一种操作得到的分析结果没有第二种操作得到的结果全面，因此我们选择第二种操作，得到的输出结果如下（见输出结果2-4）。

> 【疑似原文错误】“不同年份各指标比较”在本例中实际分组因素为省份，疑应为“不同省份各指标比较”。原文保留。

**输出结果2-4　Box's Test of Equality of Covariance Matricesᵃ**

| 统计量 | 数值 |
|---|---:|
| Box's M | 7.059 |
| F | .891 |
| df1 | 6 |
| df2 | 3588.923 |
| Sig. | .500 |

Tests the null hypothesis that the observed covariance matrices of the dependent variables are equal across groups.

a. Design: Intercept + 省份

**Levene's Test of Equality of Error Variancesᵃ**

| 变量 | F | df1 | df2 | Sig. |
|---|---:|---:|---:|---:|
| 人均地区生产总值 | .167 | 2 | 12 | .848 |
| 公共财政支出 | 4.584 | 2 | 12 | .033 |

Tests the null hypothesis that the error variance of the dependent variable is equal across groups.

a. Design: Intercept + 省份

上面第一张表是协方差阵相等的检验结果，检验统计量是 Box's M，由 Sig. 值可以认为三个省份（总体）的协方差阵是相等的。第二张表给出了每个变量对应各省份的误差方差是否相等的检验结果，在0.05的显著性水平下，人均地区生产总值的误差方差在三个省份间没有显著性差异，而公共财政支出的误差方差有显著差异。这似乎说明，除了地区因素外，对公共财政支出有显著影响的还有其他因素，此处与均值的比较没有太大的关系。

输出结果2-5给出了各省份两个指标的描述统计量的估计，此处不再具体说明。输出结果2-6给出了不同省份各指标的多重比较与检验及检验的可信性统计量。由第一张表可知，在0.05的显著性水平下，河北省、江苏省和浙江省在人均地区生产总值指标上两两之间存在显著差异，而且江苏省的人均地区生产总值显著高于浙江省和河北省，而浙江省又高于河北省，在公共财政支出上三者之间无显著差异。第二张表是对上面多重比较可信性的度量，由 Sig. 值可以看出，比较检验是可信的。

![输出结果2-4 Box 检验（原书第32页）][c02-p032-01]

![Levene 误差方差齐性检验（原书第32页）][c02-p032-02]

**原书第33页**

**输出结果2-5　Estimates**

| Dependent Variable | 省份 | Mean | Std. Error | 95% Confidence Interval Lower Bound | 95% Confidence Interval Upper Bound |
|---|---|---:|---:|---:|---:|
| 人均地区生产总值 | 河北省 | 63313.600 | 6059.343 | 50111.426 | 76515.774 |
| 人均地区生产总值 | 江苏省 | 131480.400 | 6059.343 | 118278.226 | 144682.574 |
| 人均地区生产总值 | 浙江省 | 104515.400 | 6059.343 | 91313.226 | 117717.574 |
| 公共财政支出 | 河北省 | 5296065.400 | 1966926.921 | 1010499.789 | 9581631.011 |
| 公共财政支出 | 江苏省 | 9058720.000 | 1966926.921 | 4773154.389 | 13344285.611 |
| 公共财政支出 | 浙江省 | 7684793.600 | 1966926.921 | 3399227.989 | 11970359.211 |

**输出结果2-6　Pairwise Comparisons**

| Dependent Variable | (I) 省份 | (J) 省份 | Mean Difference (I-J) | Std. Error | Sig.ᵇ | 95% Confidence Interval for Differenceᵇ Lower Bound | Upper Bound |
|---|---|---|---:|---:|---:|---:|---:|
| 人均地区生产总值 | 河北省 | 江苏省 | -68166.800\* | 8569.205 | .000 | -86837.493 | -49496.107 |
| 人均地区生产总值 | 河北省 | 浙江省 | -41201.800\* | 8569.205 | .000 | -59872.493 | -22531.107 |
| 人均地区生产总值 | 江苏省 | 河北省 | 68166.800\* | 8569.205 | .000 | 49496.107 | 86837.493 |
| 人均地区生产总值 | 江苏省 | 浙江省 | 26965.000\* | 8569.205 | .008 | 8294.307 | 45635.693 |
| 人均地区生产总值 | 浙江省 | 河北省 | 41201.800\* | 8569.205 | .000 | 22531.107 | 59872.493 |
| 人均地区生产总值 | 浙江省 | 江苏省 | -26965.000\* | 8569.205 | .008 | -45635.693 | -8294.307 |
| 公共财政支出 | 河北省 | 江苏省 | -3762654.600 | 2781654.728 | .201 | -9823359.609 | 2298050.409 |
| 公共财政支出 | 河北省 | 浙江省 | -2388728.200 | 2781654.728 | .407 | -8449433.209 | 3671976.809 |
| 公共财政支出 | 江苏省 | 河北省 | 3762654.600 | 2781654.728 | .201 | -2298050.409 | 9823359.609 |
| 公共财政支出 | 江苏省 | 浙江省 | 1373926.400 | 2781654.728 | .630 | -4686778.609 | 7434631.409 |
| 公共财政支出 | 浙江省 | 河北省 | 2388728.200 | 2781654.728 | .407 | -3671976.809 | 8449433.209 |
| 公共财政支出 | 浙江省 | 江苏省 | -1373926.400 | 2781654.728 | .630 | -7434631.409 | 4686778.609 |

Based on estimated marginal means

\*. The mean difference is significant at the .05 level.

b. Adjustment for multiple comparisons: Least Significant Difference (equivalent to no adjustments).

**Multivariate Tests**

| 统计量 | Value | F | Hypothesis df | Error df | Sig. |
|---|---:|---:|---:|---:|---:|
| Pillai's trace | .866 | 4.580 | 4.000 | 24.000 | .007 |
| Wilks' lambda | .134 | 9.505ᵃ | 4.000 | 22.000 | .000 |
| Hotelling's trace | 6.441 | 16.104 | 4.000 | 20.000 | .000 |
| Roy's largest root | 6.441 | 38.648ᵇ | 2.000 | 12.000 | .000 |

Each F tests the multivariate effect of 省份. These tests are based on the linearly independent pairwise comparisons among the estimated marginal means.

a. Exact statistic

b. The statistic is an upper bound on F that yields a lower bound on the significance level.

综上所述，基于样本数据我们对三个省份的经济发展水平进行了具体的比较分析，发现三个省份在公共财政支出上没有显著差异，而在人均地区生产总值指标上存在显著差异，且江苏省人均地区生产总值高于浙江省，浙江省高于河北省，可知江苏省的经济发展水平较高，浙江省次之，河北省的经济发展水平与江苏、浙江相比较低。

![输出结果2-5 Estimates（原书第33页）][c02-p033-01]

![输出结果2-6 Pairwise Comparisons（原书第33页）][c02-p033-02]

![Multivariate Tests（原书第33页）][c02-p033-03]

**原书第34页**

最后，读者在分析具体问题时，一定要结合当时的实际背景，只有定性分析与定量分析相结合，才能得出更加令人信服的结果。

## 参考文献

［1］方开泰，张尧庭．多元统计分析引论．北京：科学出版社，1982．

［2］王国梁，何晓群．多变量经济数据统计分析．西安：陕西科学出版社，1993．

［3］方开泰．实用多元统计分析．上海：华东师范大学出版社，1989．

［4］袁志发，宋世德．多元统计分析．北京：科学出版社，2009．

［5］M. S. Srivastava，E. M. Carter．应用之多变量统计学．北京：世界图书出版公司，1989．

［6］James H. Bray，Scott E. Maxwell．Multivariate Analysis of Variance．Beverly Hills: Sage Publications，1985．

## 思考与练习

1. 试举出两个可以运用多元均值检验的实际问题。
2. 试谈 Wilks 统计量在多元方差分析中的重要意义。
3. 现选取内蒙古、广西、贵州、云南、西藏、宁夏、新疆、甘肃和青海等9个内陆边远省区。选取人均 GDP、第三产业比重、人均消费支出、人口自然增长率及文盲半文盲人口占15岁以上人口的比例等5项能够较好地说明各地区社会经济发展水平的指标，验证边远及少数民族聚居区的社会经济发展水平与全国平均水平有无显著差异。

**边远及少数民族聚居区社会经济发展水平的指标数据**

| 地区 | 人均 GDP（元） | 第三产业比重（%） | 人均消费支出（元） | 人口自然增长率（%） | 文盲半文盲人口占比（%） |
|---|---:|---:|---:|---:|---:|
| 内蒙古 | 5 068 | 31.1 | 2 141 | 8.23 | 15.83 |
| 广西 | 4 076 | 34.2 | 2 040 | 9.01 | 13.32 |
| 贵州 | 2 342 | 29.8 | 1 551 | 14.26 | 28.98 |
| 云南 | 4 355 | 31.1 | 2 059 | 12.10 | 25.48 |
| 西藏 | 3 716 | 43.5 | 1 551 | 15.90 | 57.97 |
| 宁夏 | 4 270 | 37.3 | 1 947 | 13.08 | 25.56 |
| 新疆 | 6 229 | 35.4 | 2 745 | 12.81 | 11.44 |
| 甘肃 | 3 456 | 32.8 | 1 612 | 10.04 | 28.65 |
| 青海 | 4 367 | 40.9 | 2 047 | 14.48 | 42.92 |

资料来源：中华人民共和国国家统计局．中国统计年鉴：1998．北京，中国统计出版社，1998．

![章末习题数据表（原书第34页）][c02-p034-01]

**原书第35页**

5项指标的全国平均水平为：

$$
\boldsymbol\mu_0=(6\,212.01,32.87,2\,972,9.5,15.78)'
$$

4. 试针对某一实际问题具体运用多元方差分析方法。

---

## 红笔批注记录（非教材正文）

以下为此前转录中已辨认的红笔批注、划线记录。部分手写字迹与正文重叠，以下仅记录清晰可辨的部分，不补写无法确认的字迹。

| 原书页码 | 可辨认批注与标记 |
|---|---|
| 21 | 小概率事件、反证法；原假设与备择假设、统计量、计算、对比、判断；两类错误；其余手写字迹未转录。 |
| 22 | 临界值法、概率 P 值法；检验思想和步骤划线。 |
| 23 | 协方差阵已知与未知两种情形划线；式（2.5）—（2.7）及马氏距离标记。 |
| 24 | $n-1-p+1$；两总体均值比较；协方差阵相等情形及估计量、统计量划线。 |
| 25 | 协方差阵不相等的情形；式（2.13）划线；对多个总体的均值。 |
| 26 | 组间平方和、组内平方和、总平方和划线；MSR/MSE；Wilks $\Lambda$ 分布划线。 |
| 27 | 一元时用的 $\chi^2$ 检验，$\chi^2(n-1)$；手写 $F=S_1^2/S_2^2$；其他字迹见原图。 |
| 28 | 式（2.21）划线。 |

<!-- 本章局部图表引用 -->
[c02-p029-01]: images/c02-p029-01.jpg
[c02-p030-01]: images/c02-p030-01.jpg
[c02-p030-02]: images/c02-p030-02.jpg
[c02-p031-01]: images/c02-p031-01.jpg
[c02-p031-02]: images/c02-p031-02.jpg
[c02-p032-01]: images/c02-p032-01.jpg
[c02-p032-02]: images/c02-p032-02.jpg
[c02-p033-01]: images/c02-p033-01.jpg
[c02-p033-02]: images/c02-p033-02.jpg
[c02-p033-03]: images/c02-p033-03.jpg
[c02-p034-01]: images/c02-p034-01.jpg
