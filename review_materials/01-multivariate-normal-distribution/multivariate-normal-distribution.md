# 第1章 多元正态分布

> 教材第1—20页。采用扩充原文版底稿；未逐字校勘的内容仍需核对。

## 学习目标（第1页）

1. 掌握多元分布的有关概念；
2. 掌握统计距离的概念；
3. 理解多元正态分布的定义及其有关性质；
4. 了解常用多元分布及其抽样分布的定义和基本性质。

在基础统计学中，随机变量的正态分布在理论和实际应用中都有着重要的地位。同样，在多元统计学中，多元正态分布也占有相当重要的位置。原因是许多实际问题研究中的随机向量确实遵从或近似遵从多元正态分布；对于多元正态分布，已有一整套统计推断方法，并且可以得到许多完整的结果。

多元正态分布是最常用的一种多元概率分布。此外，还有多元对数正态分布、多项式分布、多元超几何分布、多元 $\beta$ 分布、多元 $\chi^2$ 分布、多元指数分布等。本章从多维变量及多元分布的基本概念开始，着重介绍多元正态分布的定义及一些重要性质，以及常用多元分布及其抽样分布的定义和基本性质。

## 1.1 多元分布的基本概念（第1—5页）

在研究社会、经济现象和许多实际问题时，经常遇到的是多指标的问题。例如研究职工薪酬构成情况时，计时工资、基础工资与职务工资、各种奖金、各种津贴等都是同时需要考察的指标；又如研究公司的运营情况时，要涉及公司的资金周转能力、偿债能力、获利能力及竞争能力等财务指标，这些都是多指标研究的问题。显然，由于这些指标之间往往不独立，仅研究某个指标或者将这些指标割裂开来分别研究，都不能从整体上把握所研究问题的实质。一般，假设所研究的问题涉及 $p$ 个指标，进行了 $n$ 次独立观测，将得到 $np$ 个数据，我们的目的就是对观测对象进行分组、分类，或分析这 $p$ 个变量之间的相互关联程度，或找出内在规律等。下面简要介绍多元分析中涉及的一些基本概念。

### 1.1.1 随机向量（第2页）

假定所讨论的是多个变量的总体，所研究的数据是同时观测 $p$ 个指标（即变量），进行了 $n$ 次观测得到的，我们把这 $p$ 个指标表示为 $X_1,X_2,\cdots,X_p$，常用向量

$$\boldsymbol X=(X_1,X_2,\cdots,X_p)'$$

表示对同一个体观测的 $p$ 个变量。若观测了 $n$ 个个体，则可得到如表1-1所示的数据，称每一个体的 $p$ 个变量为一个样品，而全体 $n$ 个样品形成一个样本。

**表1-1**

| 序号 | $X_1$ | $X_2$ | $\cdots$ | $X_p$ |
|---|---|---|---|---|
| 1 | $x_{11}$ | $x_{12}$ | $\cdots$ | $x_{1p}$ |
| 2 | $x_{21}$ | $x_{22}$ | $\cdots$ | $x_{2p}$ |
| $\vdots$ | $\vdots$ | $\vdots$ | | $\vdots$ |
| $n$ | $x_{n1}$ | $x_{n2}$ | $\cdots$ | $x_{np}$ |

横看表1-1，记

$$\boldsymbol X_{(\alpha)}=(x_{\alpha1},x_{\alpha2},\ldots,x_{\alpha p})',\quad \alpha=1,2,\ldots,n.$$

它表示第 $\alpha$ 个样品的观测值。竖看表1-1，第 $j$ 列的元素：

$$\boldsymbol X_j=(x_{1j},x_{2j},\ldots,x_{nj})',\quad j=1,2,\ldots,p.$$

表示对第 $j$ 个变量 $X_j$ 的 $n$ 次观测数值。

因此，样本资料矩阵可用矩阵语言表示为：

$$\boldsymbol X=\begin{bmatrix}x_{11}&x_{12}&\cdots&x_{1p}\\x_{21}&x_{22}&\cdots&x_{2p}\\\vdots&\vdots&&\vdots\\x_{n1}&x_{n2}&\cdots&x_{np}\end{bmatrix}=(\boldsymbol X_1,\boldsymbol X_2,\ldots,\boldsymbol X_p)=\begin{bmatrix}\boldsymbol X_{(1)}'\\\boldsymbol X_{(2)}'\\\vdots\\\boldsymbol X_{(n)}'\end{bmatrix}.$$

若无特别说明，本书所称向量均指列向量。

**定义1.1** 设 $X_1,X_2,\ldots,X_p$ 为 $p$ 个随机变量，由它们组成的向量 $\boldsymbol X=(X_1,X_2,\ldots,X_p)'$ 称为随机向量。

### 1.1.2 分布函数与密度函数（第2—3页）

描述随机变量的最基本工具是分布函数。类似地，描述随机向量的最基本工具还是分布函数。

**定义1.2** 设 $\boldsymbol X=(X_1,X_2,\ldots,X_p)'$ 是一随机向量，它的多元分布函数是

$$F(\boldsymbol x)=F(x_1,x_2,\ldots,x_p)=P(X_1\le x_1,X_2\le x_2,\ldots,X_p\le x_p).\tag{1.1}$$

式中 $\boldsymbol x=(x_1,x_2,\ldots,x_p)\in\mathbb R^p$，并记成 $\boldsymbol X\sim F$。

多元分布函数的有关性质此处从略。

**定义1.3** 设 $\boldsymbol X\sim F(\boldsymbol x)=F(x_1,x_2,\ldots,x_p)$，若存在一个非负函数 $f(\cdot)$，使得

$$F(\boldsymbol x)=\int_{-\infty}^{x_1}\int_{-\infty}^{x_2}\cdots\int_{-\infty}^{x_p}f(t_1,t_2,\ldots,t_p)\,dt_1dt_2\cdots dt_p\tag{1.2}$$

对一切 $\boldsymbol x\in\mathbb R^p$ 成立，则称 $\boldsymbol X$（或 $F(\boldsymbol x)$）有分布密度 $f(\cdot)$，并称 $\boldsymbol X$ 为连续型随机向量。

一个 $p$ 维变量的函数 $f(\cdot)$ 能作为 $R^p$ 中某个随机向量的分布密度，当且仅当

1. $f(\boldsymbol x)\ge0,\quad\forall\boldsymbol x\in\mathbb R^p$；
2. $\int_{\mathbb R^p} f(\boldsymbol x)\,d\boldsymbol x=1$。

**例1-1** 若随机向量 $(X_1,X_2,X_3)$ 有密度函数

$$f(x_1,x_2,x_3)=x_1^2+6x_3^2+\frac13x_1x_2,$$

$$0<x_1<1,\quad 0<x_2<2,\quad 0<x_3<\frac12$$

容易验证它符合分布密度函数的两个条件（i）和（ii）。

最重要的连续型多元分布——多元正态分布将留在1.3节讨论。

### 1.1.3 多元变量的独立性（第3—4页）

**定义1.4** 两个随机向量 $\boldsymbol X$ 和 $\boldsymbol Y$ 称为相互独立的，若

$$P(\boldsymbol X\le\boldsymbol x,\boldsymbol Y\le\boldsymbol y)=P(\boldsymbol X\le\boldsymbol x)P(\boldsymbol Y\le\boldsymbol y)\tag{1.3}$$

对一切 $\boldsymbol x,\boldsymbol y$ 成立。若 $F(\boldsymbol x,\boldsymbol y)$ 为联合分布函数，$G(\boldsymbol x),H(\boldsymbol y)$ 分别为两者分布函数，则独立当且仅当

$$F(\boldsymbol x,\boldsymbol y)=G(\boldsymbol x)H(\boldsymbol y).\tag{1.4}$$

若有联合密度 $f$ 和边缘密度 $g,h$，则独立当且仅当

$$f(\boldsymbol x,\boldsymbol y)=g(\boldsymbol x)h(\boldsymbol y).\tag{1.5}$$

注意在上述定义中，$\boldsymbol X$ 和 $\boldsymbol Y$ 的维数一般是不同的。

类似地，若它们的联合分布等于各自分布的乘积，则称 $p$ 个随机向量 $\boldsymbol X_1,\boldsymbol X_2,\cdots,\boldsymbol X_p$ 相互独立。由 $\boldsymbol X_1,\boldsymbol X_2,\cdots,\boldsymbol X_p$ 相互独立可以推知任何 $\boldsymbol X_i$ 与 $\boldsymbol X_j(i\ne j)$ 独立，但是，若已知任何 $\boldsymbol X_i$ 与 $\boldsymbol X_j(i\ne j)$ 独立，并不能推出 $\boldsymbol X_1,\boldsymbol X_2,\cdots,\boldsymbol X_p$ 相互独立。

### 1.1.4 随机向量的数字特征（第4—5页）

#### 1. 随机向量 X 的均值

设 $\boldsymbol X=(X_1,X_2,\cdots,X_p)\prime$ 有 $p$ 个分量。若 $E(X_i)=\mu_i$（$i=1,2,\cdots,p$）存在，定义随机向量 $\boldsymbol X$ 的均值为：

$$E(\boldsymbol X)=\begin{bmatrix}E(X_1)\\E(X_2)\\\vdots\\E(X_p)\end{bmatrix}=\begin{bmatrix}\mu_1\\\mu_2\\\vdots\\\mu_p\end{bmatrix}=\boldsymbol\mu.\tag{1.6}$$

$\boldsymbol\mu$ 是一个 $p$ 维向量，称为均值向量。

当 $A,B$ 为常数矩阵时，由定义可立即推出如下性质：

$$E(A\boldsymbol X)=AE(\boldsymbol X).\tag{1.7}$$

$$E(A\boldsymbol X B)=AE(\boldsymbol X)B.\tag{1.8}$$

#### 2. 随机向量 X 的协方差阵

$$\begin{aligned}\Sigma&=\operatorname{cov}(\boldsymbol X,\boldsymbol X)=E[(\boldsymbol X-E\boldsymbol X)(\boldsymbol X-E\boldsymbol X)']=D(\boldsymbol X)\\&=\begin{bmatrix}D(X_1)&\operatorname{cov}(X_1,X_2)&\cdots&\operatorname{cov}(X_1,X_p)\\\operatorname{cov}(X_2,X_1)&D(X_2)&\cdots&\operatorname{cov}(X_2,X_p)\\\vdots&\vdots&&\vdots\\\operatorname{cov}(X_p,X_1)&\operatorname{cov}(X_p,X_2)&\cdots&D(X_p)\end{bmatrix}=(\sigma_{ij})_{p\times p}.\end{aligned}\tag{1.9}$$

称它为 $p$ 维随机向量 $\boldsymbol X$ 的协方差阵，简称为 $\boldsymbol X$ 的协方差阵。

称 $|\operatorname{cov}(\boldsymbol X,\boldsymbol X)|$ 为 $\boldsymbol X$ 的广义方差，即协方差阵的行列式之值。

#### 3. 随机向量 X 和 Y 的协方差阵

设 $\boldsymbol X=(X_1,\ldots,X_p)'$，$\boldsymbol Y=(Y_1,\ldots,Y_q)'$ 分别为 $p$ 维和 $q$ 维随机向量，它们之间的协方差阵定义为一个 $p\times q$ 矩阵，其元素是 $\operatorname{cov}(X_i,Y_j)$，即

$$\operatorname{cov}(\boldsymbol X,\boldsymbol Y)=(\operatorname{cov}(X_i,Y_j))_{p\times q},\quad i=1,\ldots,p;\ j=1,\ldots,q.\tag{1.10}$$

若 $\operatorname{cov}(\boldsymbol X,\boldsymbol Y)=0$，称 $\boldsymbol X$ 和 $\boldsymbol Y$ 不相关。

当 $A,B$ 为常数矩阵时，由定义可推出协方差阵有如下性质：

- $D(A\boldsymbol X)=AD(\boldsymbol X)A'=A\Sigma A'$。
- $\operatorname{cov}(A\boldsymbol X,B\boldsymbol Y)=A\operatorname{cov}(\boldsymbol X,\boldsymbol Y)B'$。
- 设 $\boldsymbol\mu=E(\boldsymbol X),\Sigma=D(\boldsymbol X)$，$A$ 为 $p\times p$ 常数阵，则 $E(\boldsymbol X'A\boldsymbol X)=\operatorname{tr}(A\Sigma)+\boldsymbol\mu'A\boldsymbol\mu$。

对于任何随机向量 $\boldsymbol X=(X_1,X_2,\cdots,X_p)\prime$ 来说，其协方差阵 $\Sigma$ 都是对称阵，同时总是非负定（也称半正定）的。大多数情形下是正定的。

#### 4. 随机向量 X 的相关阵

若随机向量 $\boldsymbol X=(X_1,X_2,\cdots,X_p)\prime$ 的协方差阵存在，且每个分量的方差大于零，则 $\boldsymbol X$ 的相关阵定义为：

$$R=(\operatorname{corr}(X_i,X_j))=(r_{ij})_{p\times p},\qquad r_{ij}=\frac{\operatorname{cov}(X_i,X_j)}{\sqrt{D(X_i)}\sqrt{D(X_j)}},\quad i,j=1,\ldots,p.\tag{1.11}$$

$r_{ij}$ 称为分量 $X_i$ 与 $X_j$ 之间的（线性）相关系数。

对于两组不同的随机向量 $\boldsymbol X$ 及 $\boldsymbol Y$，它们之间的相关问题将在典型相关分析的章节中详细讨论。

在数据处理时，为了克服由于指标的量纲不同对统计分析结果的影响，往往在使用某种统计分析方法之前，将每个指标“标准化”，即做如下变换：

$$X_j^*=\frac{X_j-E(X_j)}{[D(X_j)]^{1/2}},\quad j=1,\ldots,p;\quad \boldsymbol X^*=(X_1^*,\ldots,X_p^*)'.\tag{1.12}$$

于是 $E(\boldsymbol X^*)=0,\ D(\boldsymbol X^*)=\operatorname{corr}(\boldsymbol X)=R$。标准化数据的协方差阵正好是原指标的相关阵：

$$R=D(\boldsymbol X^*)=E(\boldsymbol X^*\boldsymbol X^{*'}).\tag{1.13}$$

> 原页红笔：均值向量、协方差阵、相关阵；相关系数无单位；Z-score 标准化；协方差阵与相关阵的联系。

## 1.2 统计距离（第5—8页）

在多指标统计分析中，距离的概念十分重要，样品间的不少特征都可用距离来描述。大部分多元方法是建立在简单的距离概念基础上的，即平时人们熟悉的欧氏距离，或称直线距离。如几何平面上的点 $P=(x_1,x_2)$ 到原点 $O=(0,0)$ 的欧氏距离，依勾股定理有

$$d(O,P)=(x_1^2+x_2^2)^{1/2}.\tag{1.14}$$

一般，若点 $P$ 的坐标 $P=(x_1,x_2,\cdots,x_p)$，则它到原点 $O=(0,0,\cdots,0)$ 的欧氏距离，依勾股定理有

$$d(O,P)=\sqrt{x_1^2+x_2^2+\cdots+x_p^2}.\tag{1.15}$$

所有与原点距离为 $C$ 的点满足方程

$$d^2(O,P)=x_1^2+x_2^2+\cdots+x_p^2=C^2.\tag{1.16}$$

因为这是一个球面方程（$p=2$ 时是圆），所以，与原点等距离的点构成一个球面，任意两个点 $P=(x_1,\ldots,x_p),Q=(y_1,\ldots,y_p)$ 之间的欧氏距离为：

$$d(P,Q)=\sqrt{(x_1-y_1)^2+(x_2-y_2)^2+\cdots+(x_p-y_p)^2}.\tag{1.17}$$

但就大部分统计问题而言，欧氏距离是不能令人满意的。这是因为每个坐标对欧氏距离的贡献是同等的。当坐标轴表示测量值时，它们往往带有大小不等的随机波动，在这种情况下，合理的办法是对坐标加权，使变化大的坐标比变化小的坐标有较小的权系数，这就产生了各种距离。

欧氏距离还有一个缺点，那就是当各个分量为不同性质的量时，“距离”的大小竟然与指标的单位有关。例如，横轴 $x_1$ 代表重量（以 kg 为单位），纵轴 $x_2$ 代表长度（以 cm 为单位）。有四个点 $A,B,C,D$，它们的坐标如图1-1所示。

![图1-1（原书第6页）][c01-p006-01]

这时

$$AB=\sqrt{5^2+10^2}=\sqrt{125},\qquad CD=\sqrt{10^2+1^2}=\sqrt{101}.$$

显然，$AB$ 要比 $CD$ 长。

现在，如果 $x_2$ 用 mm 作单位，$x_1$ 单位保持不变，此时点 $A$ 坐标为 $(0,50)$，点 $C$ 坐标为 $(0,100)$，则

$$AB=\sqrt{50^2+10^2}=\sqrt{2600},\qquad CD=\sqrt{100^2+1^2}=\sqrt{10001}.$$

结果 $CD$ 反而比 $AB$ 长！这显然是不够合理的。因此，有必要建立一种距离，这种距离应能够体现各个变量在变差大小上的不同，以及有时存在的相关性，还要求距离与各变量所用的单位无关。看来，我们选择的距离要依赖于样本方差和协方差。因此，采用“统计距离”这个术语，以区别通常习惯用的欧氏距离。

下面先介绍统计距离。

设 $P=(x_1,x_2,\cdots,x_p)$，$Q=(y_1,y_2,\cdots,y_p)$，且 $Q$ 的坐标是固定的，$P$ 的坐标相互独立地变化。用 $S_{11},S_{22},\cdots,S_{pp}$ 表示 $p$ 个变量 $X_1,X_2,\cdots,X_p$ 的 $n$ 次观测的样本方差。将坐标的各维度除以相应变量的样本标准差 $\sqrt{S_{ii}}$，得到标准化的坐标，其中各变量的样本标准差的倒数可以看作坐标各维度的权重系数，则 $P$ 到 $Q$ 的统计距离为：

$$d(P,Q)=\sqrt{\frac{(x_1-y_1)^2}{S_{11}}+\frac{(x_2-y_2)^2}{S_{22}}+\cdots+\frac{(x_p-y_p)^2}{S_{pp}}}.\tag{1.18}$$

所有与点 $Q$ 的距离平方为常数的点 $P$ 构成一个椭球，其中心在点 $Q$，其长短轴平行于坐标轴。容易看到：

（1）在式（1.18）中，令 $y_1=y_2=\cdots=y_p=0$，得到点 $P$ 到原点 $O$ 的距离。

（2）如果 $S_{11}=S_{22}=\cdots=S_{pp}$，则用欧氏距离式（1.17）是方便可行的。

还可以利用旋转变换的方法得到合理的距离。考虑点 $P=(x_1,x_2,\cdots,x_p)$ 和点 $Q=(y_1,y_2,\cdots,y_p)$，这里 $Q$ 为固定点，而 $P$ 的坐标是变化的，且彼此相关，$O=(0,0,\cdots,0)$ 为坐标原点，则 $P$ 到 $O$ 和 $Q$ 的距离分别为：

$$d(O,P)=(a_{11}x_1^2+a_{22}x_2^2+\cdots+a_{pp}x_p^2+2a_{12}x_1x_2+\cdots+2a_{p-1,p}x_{p-1}x_p)^{1/2}=(\boldsymbol X'A\boldsymbol X)^{1/2}.\tag{1.19}$$

和

$$\begin{aligned}d(P,Q)&=[a_{11}(x_1-y_1)^2+a_{22}(x_2-y_2)^2+\cdots+a_{pp}(x_p-y_p)^2\\&\quad+2a_{12}(x_1-y_1)(x_2-y_2)+\cdots\\&\quad+2a_{p-1,p}(x_{p-1}-y_{p-1})(x_p-y_p)]^{1/2}\\&=[(\boldsymbol X-\boldsymbol Y)'A(\boldsymbol X-\boldsymbol Y)]^{1/2}.\end{aligned}\tag{1.20}$$

这里

$$A=\begin{bmatrix}a_{11}&a_{12}&\cdots&a_{1p}\\a_{21}&a_{22}&\cdots&a_{2p}\\\vdots&\vdots&&\vdots\\a_{p1}&a_{p2}&\cdots&a_{pp}\end{bmatrix},\quad \boldsymbol X=\begin{bmatrix}x_1\\x_2\\\vdots\\x_p\end{bmatrix},\quad \boldsymbol Y=\begin{bmatrix}y_1\\y_2\\\vdots\\y_p\end{bmatrix}$$

且 $A$ 为对称阵，满足条件：对任意的 $\boldsymbol X$，恒有 $\boldsymbol X' A\boldsymbol X\ge0$，且等号成立当且仅当 $\boldsymbol X=0$，即 $A$ 为正定方阵。

最常用的一种统计距离是印度统计学家马哈拉诺比斯（Mahalanobis）于1936年引入的，称为马氏距离。下面先用一个一维的例子说明欧氏距离与马氏距离在概率上的差异。设有两个一维正态总体 $G_1:N(\mu_1,\sigma_1^2)$ 和 $G_2:N(\mu_2,\sigma_2^2)$。若有一个样品，其值在点 $A$ 处，点 $A$ 距离哪个总体近些呢？如图1-2所示。

![图1-2（原书第8页）][c01-p008-01]

由图1-2可看出，从绝对长度来看，点 $A$ 距左面总体 $G_1$ 近些，即点 $A$ 到 $\mu_1$ 比点 $A$ 到 $\mu_2$ 要近一些（这里用的是欧氏距离，比较的是点 $A$ 坐标与 $\mu_1$ 到 $\mu_2$ 值之差的绝对值），但从概率观点来看，点 $A$ 在 $\mu_1$ 右侧约 $4\sigma_1$ 处，点 $A$ 在 $\mu_2$ 的左侧约 $3\sigma_2$ 处，若以标准差的观点来衡量，点 $A$ 离 $\mu_2$ 比离 $\mu_1$ 要近一些。显然，后者是从概率角度来考虑的，因而更为合理，它是用坐标差平方除以方差（或说乘以方差的倒数），从而转化为无量纲数的，推广到多维就要乘以协方差阵 $\Sigma$ 的逆矩阵 $\Sigma^{-1}$，这就是马氏距离的概念。以后将会看到，这一距离在多元分析中起着十分重要的作用。

有了上面的讨论，现在可以定义马氏距离了。

设 $\boldsymbol X,\boldsymbol Y$ 是从均值向量为 $\boldsymbol\mu$、协方差阵为 $\Sigma$ 的总体 $G$ 中抽取的两个样品。定义 $\boldsymbol X,\boldsymbol Y$ 两点之间的马氏距离为：

$$d_m^2(\boldsymbol X,\boldsymbol Y)=(\boldsymbol X-\boldsymbol Y)'\Sigma^{-1}(\boldsymbol X-\boldsymbol Y).\tag{1.21}$$

定义 $\boldsymbol X$ 与总体 $G$ 的马氏距离为：

$$d_m^2(\boldsymbol X,G)=(\boldsymbol X-\boldsymbol\mu)'\Sigma^{-1}(\boldsymbol X-\boldsymbol\mu).\tag{1.22}$$

设 $E$ 表示一个点集，$d$ 表示距离，它是 $E\times E$ 到 $[0,\infty)$ 的函数，可以证明，马氏距离符合如下距离的四条基本公理：

1. $d(x,y)\ge0$，$\forall x,y\in E$；
2. $d(x,y)=0$ 当且仅当 $x=y$；
3. $d(x,y)=d(y,x)$，$\forall x,y\in E$；
4. $d(x,y)\le d(x,z)+d(z,y)$，$\forall x,y,z\in E$。

> 红笔标注：可标准化；马氏距离两条公式、距离基本公理被划线。关于 $\Sigma$ 的手写说明保留在原页8，未完整逐字辨录。

## 1.3 多元正态分布（第8—13页）

多元正态分布是一元正态分布的推广。迄今为止，多元分析的主要理论都是建立在多元正态总体基础上的，多元正态分布是多元分析的基础。另外，许多实际问题的分布常是多元正态分布或近似正态分布，或虽然本身不是正态分布，但它的样本均值近似于多元正态分布。

本节将介绍多元正态分布的定义，并简要给出它的基本性质。

### 1.3.1 多元正态分布的定义（第9—10页）

在概率论中学过，一元正态分布的密度函数为：

$$f(x)=\frac{1}{\sqrt{2\pi}\sigma}\exp\left[-\frac{(x-\mu)^2}{2\sigma^2}\right],\quad\sigma>0.$$

上式可以改写成

$$f(x)=(2\pi)^{-1/2}\sigma^{-1}\exp\left[-\frac12(x-\mu)'(\sigma^2)^{-1}(x-\mu)\right].\tag{1.23}$$

式（1.23）用 $(x-\mu)'$ 代表 $(x-\mu)$ 的转置。由于 $x,\mu$ 均为一维的数字，转置与否都相同，所以可以这样写。

当遵从一元正态分布的随机变量 $X$ 的概率密度函数改写为式（1.23）时，我们就可以将其推广，给出多元正态分布的定义。

**定义1.5** 若 $p$ 元随机向量 $\boldsymbol X=(X_1,\ldots,X_p)'$ 的概率密度函数为

$$f(x_1,\ldots,x_p)=\frac1{(2\pi)^{p/2}|\Sigma|^{1/2}}\exp\left[-\frac12(\boldsymbol x-\boldsymbol\mu)'\Sigma^{-1}(\boldsymbol x-\boldsymbol\mu)\right],\quad\Sigma>0,\tag{1.24}$$

则称 $\boldsymbol X$ 遵从 $p$ 元正态分布，也称 $\boldsymbol X$ 为 $p$ 元正态变量，记为 $\boldsymbol X\sim N_p(\boldsymbol\mu,\Sigma)$。$|\Sigma|$ 为协方差阵 $\Sigma$ 的行列式。式（1.24）实际上是在 $|\Sigma|\ne0$ 时定义的。若 $|\Sigma|=0$，则不存在通常意义下的密度，但可以在形式上给出一个表达式，使有些问题可以利用这一形式对 $|\Sigma|\ne0$ 及 $|\Sigma|=0$ 的情况给出统一的处理。

当 $p=2$ 时，可以得到二元正态分布的密度公式。

设 $\boldsymbol X=(X_1,X_2)\prime$ 遵从二元正态分布，则

$$\Sigma=\begin{bmatrix}\sigma_1^2&\sigma_1\sigma_2r\\\sigma_1\sigma_2r&\sigma_2^2\end{bmatrix},\quad r\ne\pm1,$$

这里 $\sigma_1^2,\sigma_2^2$ 分别是 $X_1$ 与 $X_2$ 的方差，$r$ 是 $X_1$ 与 $X_2$ 的相关系数。此时

$$|\Sigma|=\sigma_1^2\sigma_2^2(1-r^2),\qquad\Sigma^{-1}=\frac1{\sigma_1^2\sigma_2^2(1-r^2)}\begin{bmatrix}\sigma_2^2&-\sigma_1\sigma_2r\\-\sigma_1\sigma_2r&\sigma_1^2\end{bmatrix}.$$

故 $X_1$ 与 $X_2$ 的密度函数为：

$$f(x_1,x_2)=\frac1{2\pi\sigma_1\sigma_2\sqrt{1-r^2}}\exp\left\{-\frac1{2(1-r^2)}\left[\frac{(x_1-\mu_1)^2}{\sigma_1^2}-2r\frac{(x_1-\mu_1)(x_2-\mu_2)}{\sigma_1\sigma_2}+\frac{(x_2-\mu_2)^2}{\sigma_2^2}\right]\right\}.$$

这与我们学过的概率统计中的结果是一致的。

如果 $r=0$，那么 $X_1$ 与 $X_2$ 是独立的；若 $r>0$，则 $X_1$ 与 $X_2$ 趋于正相关；若 $r<0$，则 $X_1$ 与 $X_2$ 趋于负相关。

**定理1.1** 设 $\boldsymbol X\sim N_p(\boldsymbol\mu,\Sigma)$，则 $E(\boldsymbol X)=\boldsymbol\mu,\ D(\boldsymbol X)=\Sigma$。定理1.1将正态分布的参数 $\mu$ 和 $\Sigma$ 赋予了明确的统计意义。有关这个定理的证明可参见参考文献[3]。

多元正态分布不止定义1.5一种形式，更广泛的可采用特征函数来定义，也可用一切线性组合均为正态的性质来定义等。有关这些定义的方式参见参考文献[3]。

### 1.3.2 多元正态分布的性质（第10页）

1. 如果正态随机向量 $\boldsymbol X=(X_1,X_2,\cdots,X_p)\prime$ 的协方差阵 $\Sigma$ 是对角阵，则 $\boldsymbol X$ 的各分量是相互独立的随机变量。证明参见参考文献[4]。
2. 多元正态随机向量 $\boldsymbol X$ 的任何一个分量子集（多变量 $(X_1,X_2,\cdots,X_p)\prime$ 中的一部分变量构成的集合）的分布（称为 $\boldsymbol X$ 的边缘分布）仍然遵从正态分布。反之，若一个随机向量的任何边缘分布均为正态分布，并不能导出它是多元正态分布。

   例如，设 $\boldsymbol X=(X_1,X_2)\prime$ 有分布密度

   $$f(x_1,x_2)=\frac1{2\pi}e^{-\frac12(x_1^2+x_2^2)}\left[1+x_1x_2e^{-\frac12(x_1^2+x_2^2)}\right].$$

   容易验证 $X_1\sim N(0,1),X_2\sim N(0,1)$，但 $(X_1,X_2)$ 不遵从二元正态分布。

3. 多元正态向量 $\boldsymbol X=(X_1,X_2,\cdots,X_p)\prime$ 的任意线性变换仍然遵从多元正态分布。即设 $\boldsymbol X\sim N_p(\boldsymbol\mu,\Sigma)$，而 $\boldsymbol Z_{m\times1}=A\boldsymbol X+\boldsymbol b$，其中 $A$ 是 $m\times p$ 阶常数矩阵，$\boldsymbol b$ 是 $m$ 维常向量，则

   $$\boldsymbol Z\sim N_m(A\boldsymbol\mu+\boldsymbol b,A\Sigma A').$$

   即 $\boldsymbol Z$ 遵从 $m$ 元正态分布，其均值向量为 $A\boldsymbol\mu+\boldsymbol b$，协方差阵为 $A\Sigma A\prime$。

4. 若 $\boldsymbol X\sim N_p(\boldsymbol\mu,\Sigma)$，则

   $$d^2=(\boldsymbol X-\boldsymbol\mu)'\Sigma^{-1}(\boldsymbol X-\boldsymbol\mu)\sim\chi^2(p).$$

   $d^2$ 若为定值，随着 $\boldsymbol X$ 的变化，其轨迹为一椭球面，是 $\boldsymbol X$ 的密度函数的等值面。若 $\boldsymbol X$ 给定，则 $d^2$ 为 $\boldsymbol X$ 到 $\mu$ 的马氏距离。

   > 【疑似原文错误】此处原书称 $d^2$ 为“马氏距离”，按前文定义应为马氏距离的平方；保留原文。

### 1.3.3 条件分布和独立性（第10—13页）

设 $\boldsymbol X\sim N_p(\boldsymbol\mu,\Sigma),p\ge2$，将 $\boldsymbol X,\boldsymbol\mu,\Sigma$ 剖分：

$$\boldsymbol X=\begin{bmatrix}\boldsymbol X^{(1)}\\\boldsymbol X^{(2)}\end{bmatrix},\quad\boldsymbol\mu=\begin{bmatrix}\boldsymbol\mu^{(1)}\\\boldsymbol\mu^{(2)}\end{bmatrix},\quad\Sigma=\begin{bmatrix}\Sigma_{11}&\Sigma_{12}\\\Sigma_{21}&\Sigma_{22}\end{bmatrix}.\tag{1.25}$$

其中 $\boldsymbol X^{(1)},\boldsymbol\mu^{(1)}$ 为 $q\times1$ 维，$\Sigma_{11}$ 为 $q\times q$ 维，我们希望求给定 $\boldsymbol X^{(2)}$ 时 $\boldsymbol X^{(1)}$ 的条件分布，即 $(\boldsymbol X^{(1)}\mid\boldsymbol X^{(2)})$ 的分布。下一个定理指出：正态分布的条件分布仍为正态分布。

**定理1.2** 设 $\boldsymbol X\sim N_p(\boldsymbol\mu,\Sigma),\Sigma>0$，则

$$ (\boldsymbol X^{(1)}\mid\boldsymbol X^{(2)})\sim N_q(\boldsymbol\mu_{1\cdot2},\Sigma_{11\cdot2}),$$

其中

$$\boldsymbol\mu_{1\cdot2}=\boldsymbol\mu^{(1)}+\Sigma_{12}\Sigma_{22}^{-1}(\boldsymbol X^{(2)}-\boldsymbol\mu^{(2)}).\tag{1.26}$$

$$\Sigma_{11\cdot2}=\Sigma_{11}-\Sigma_{12}\Sigma_{22}^{-1}\Sigma_{21}.\tag{1.27}$$

证明参见参考文献[3]。

该定理告诉我们，$\boldsymbol X^{(1)}$ 的分布与 $(\boldsymbol X^{(1)}\mid\boldsymbol X^{(2)})$ 的分布均为正态，它们的协方差阵分别为 $\Sigma_{11}$ 与 $\Sigma_{11\cdot2}=\Sigma_{11}-\Sigma_{12}\Sigma_{22}^{-1}\Sigma_{21}$。由于 $\Sigma_{12}\Sigma_{22}^{-1}\Sigma_{21}\ge0$，故 $\Sigma_{11}\ge\Sigma_{11\cdot2}$，等号成立当且仅当 $\Sigma_{12}=0$。协方差阵是用来描述指标之间关系及散布程度的，$\Sigma_{11}\ge\Sigma_{11\cdot2}$，说明已知 $\boldsymbol X^{(2)}$ 的条件下，$\boldsymbol X^{(1)}$ 散布的程度比不知道 $\boldsymbol X^{(2)}$ 的情况下减小了，只有当 $\Sigma_{12}=0$ 时，两者相同。还可以证明，$\Sigma_{12}=0$，等价于 $\boldsymbol X^{(1)}$ 和 $\boldsymbol X^{(2)}$ 独立，这时，即使给出 $\boldsymbol X^{(2)}$，对 $\boldsymbol X^{(1)}$ 的分布也是没有影响的。

**定理1.3** 设 $\boldsymbol X\sim N_p(\boldsymbol\mu,\Sigma),\Sigma>0$，剖分为 $r,s,t$ 三组：

$$\boldsymbol X=\begin{bmatrix}\boldsymbol X^{(1)}\\\boldsymbol X^{(2)}\\\boldsymbol X^{(3)}\end{bmatrix},\quad\boldsymbol\mu=\begin{bmatrix}\boldsymbol\mu^{(1)}\\\boldsymbol\mu^{(2)}\\\boldsymbol\mu^{(3)}\end{bmatrix},\quad\Sigma=\begin{bmatrix}\Sigma_{11}&\Sigma_{12}&\Sigma_{13}\\\Sigma_{21}&\Sigma_{22}&\Sigma_{23}\\\Sigma_{31}&\Sigma_{32}&\Sigma_{33}\end{bmatrix}.\tag{1.28}$$

则 $\boldsymbol X^{(1)}$ 有如下的条件均值和条件协方差阵的递推公式：

$$E(\boldsymbol X^{(1)}\mid\boldsymbol X^{(2)},\boldsymbol X^{(3)})=\boldsymbol\mu_{1\cdot3}+\Sigma_{12\cdot3}\Sigma_{22\cdot3}^{-1}(\boldsymbol X^{(2)}-\boldsymbol\mu_{2\cdot3}).\tag{1.29}$$

$$D(\boldsymbol X^{(1)}\mid\boldsymbol X^{(2)},\boldsymbol X^{(3)})=\Sigma_{11\cdot3}-\Sigma_{12\cdot3}\Sigma_{22\cdot3}^{-1}\Sigma_{21\cdot3}.\tag{1.30}$$

其中

$$\Sigma_{ij\cdot k}=\Sigma_{ij}-\Sigma_{ik}\Sigma_{kk}^{-1}\Sigma_{kj},\quad i,j,k=1,2,3;\qquad\boldsymbol\mu_{i\cdot3}=E(\boldsymbol X^{(i)}\mid\boldsymbol X^{(3)}),\quad i=1,2.$$

证明参见参考文献[3]。

定理1.2和定理1.3在20世纪70年代中期国家标准部门制定服装标准时有成功的应用（参见参考文献[3]）。在制定服装标准时需抽样进行人体测量，现从某年龄段女性测量取出部分结果：

$X_1$ 身高，$X_2$ 胸围，$X_3$ 腰围，$X_4$ 上体长，$X_5$ 臀围。已知它们遵从 $N_5(\boldsymbol\mu,\Sigma)$，其中

$$\boldsymbol\mu=\begin{bmatrix}154.98\\83.39\\70.26\\61.32\\91.52\end{bmatrix},\qquad\Sigma=\begin{bmatrix}29.66&6.51&1.85&9.36&10.34\\6.51&30.53&25.54&3.54&19.53\\1.85&25.54&39.86&2.23&20.70\\9.36&3.54&2.23&7.03&5.21\\10.34&19.53&20.70&5.21&27.36\end{bmatrix}.$$

取 $\boldsymbol X^{(1)}=(X_1,X_2,X_3)'$，$\boldsymbol X^{(2)}=(X_4)$，$\boldsymbol X^{(3)}=(X_5)$。由(1.26)(1.27)得到

$$\begin{aligned}E\left(\begin{bmatrix}X_1\\X_2\\X_3\\X_4\end{bmatrix}\middle|X_5\right)&=\begin{bmatrix}154.98\\83.39\\70.26\\61.32\end{bmatrix}+\begin{bmatrix}10.34\\19.53\\20.70\\5.21\end{bmatrix}(27.36)^{-1}(X_5-91.52)\\&=\begin{bmatrix}154.98+0.38(X_5-91.52)\\83.39+0.71(X_5-91.52)\\70.26+0.76(X_5-91.52)\\61.32+0.19(X_5-91.52)\end{bmatrix}.\end{aligned}$$

$$\begin{aligned}D\left(\begin{bmatrix}X_1\\X_2\\X_3\\X_4\end{bmatrix}\middle|X_5\right)&=\begin{bmatrix}29.66&6.51&1.85&9.36\\6.51&30.53&25.54&3.54\\1.85&25.54&39.86&2.23\\9.36&3.54&2.23&7.03\end{bmatrix}\\&\quad-\begin{bmatrix}10.34\\19.53\\20.70\\5.21\end{bmatrix}(27.36)^{-1}(10.34,19.53,20.70,5.21)\\&=\begin{bmatrix}25.76&-0.86&-5.97&7.39\\-0.86&16.59&10.76&-0.18\\-5.97&10.76&24.19&-1.72\\7.39&-0.18&-1.72&6.04\end{bmatrix}.\end{aligned}$$

再利用(1.30)得

$$\begin{aligned}D\left(\begin{bmatrix}X_1\\X_2\\X_3\end{bmatrix}\middle|X_4,X_5\right)&=\begin{bmatrix}25.76&-0.86&-5.97\\-0.86&16.59&10.76\\-5.97&10.76&24.19\end{bmatrix}-\begin{bmatrix}7.39\\-0.18\\-1.72\end{bmatrix}(6.04)^{-1}(7.39,-0.18,-1.72)\\&=\begin{bmatrix}16.72&-0.64&-3.87\\-0.64&16.58&10.71\\-3.87&10.71&23.71\end{bmatrix}.\end{aligned}$$

此时看到

$$\begin{aligned}D(X_1\mid X_4,X_5)&=16.72<29.66=D(X_1),\\D(X_2\mid X_4,X_5)&=16.58<30.53=D(X_2),\\D(X_3\mid X_4,X_5)&=23.71<39.86=D(X_3).\end{aligned}$$

这说明，若已知一个人的上体长和臀围，则身高、胸围和腰围的条件方差比原来的方差大大减小。

在定理1.2中，我们给出了对 $\boldsymbol X,\mu$ 和 $\Sigma$ 做形如式（1.25）的剖分时条件协方差阵 $\Sigma_{11\cdot2}$ 的表达式及其与非条件协方差阵的关系。令 $\sigma_{ij\cdot q+1,\ldots,p}$ 表示 $\Sigma_{11\cdot2}$ 的元素，则可以定义偏相关系数的概念如下：

**定义1.6** 当 $\boldsymbol X^{(2)}$ 给定时，$X_i$ 与 $X_j$ 的偏相关系数为

$$r_{ij\cdot q+1,\ldots,p}=\frac{\sigma_{ij\cdot q+1,\ldots,p}}{(\sigma_{ii\cdot q+1,\ldots,p}\sigma_{jj\cdot q+1,\ldots,p})^{1/2}}.$$

在上面制定服装标准的例子中，给出 $X_4$ 和 $X_5$ 时，$X_1$ 与 $X_2$，$X_1$ 与 $X_3$，$X_2$ 与 $X_3$ 的偏相关系数为：

$$r_{12\cdot45}=\frac{-0.643}{\sqrt{16.717\times16.582}}=-0.0386,$$

$$r_{13\cdot45}=\frac{-3.873}{\sqrt{16.717\times23.707}}=-0.195,$$

$$r_{23\cdot45}=\frac{10.707}{\sqrt{16.582\times23.707}}=0.540.$$

**定理1.4** 设 $\boldsymbol X\sim N_p(\boldsymbol\mu,\Sigma)$，将 $\boldsymbol X,\boldsymbol\mu,\Sigma$ 按同样方式剖分为 $k$ 组：

$$\boldsymbol X=\begin{bmatrix}\boldsymbol X^{(1)}\\\vdots\\\boldsymbol X^{(k)}\end{bmatrix},\quad\boldsymbol\mu=\begin{bmatrix}\boldsymbol\mu^{(1)}\\\vdots\\\boldsymbol\mu^{(k)}\end{bmatrix},\quad\Sigma=\begin{bmatrix}\Sigma_{11}&\cdots&\Sigma_{1k}\\\vdots&&\vdots\\\Sigma_{k1}&\cdots&\Sigma_{kk}\end{bmatrix}.$$

其中 $\boldsymbol X^{(j)},\boldsymbol\mu^{(j)}$ 为 $S_j\times1$，$\Sigma_{jj}$ 为 $S_j\times S_j$。则 $\boldsymbol X^{(1)},\boldsymbol X^{(2)},\ldots,\boldsymbol X^{(k)}$ 相互独立当且仅当 $\Sigma_{ij}=0$ 对一切 $i\ne j$ 成立。证明参见参考文献[3]。

因为 $\Sigma_{12}=\operatorname{cov}(\boldsymbol X^{(1)},\boldsymbol X^{(2)})$，该定理同时指出对多元正态分布而言，“$\boldsymbol X^{(1)}$ 和 $\boldsymbol X^{(2)}$ 不相关”等价于“$\boldsymbol X^{(1)}$ 和 $\boldsymbol X^{(2)}$ 独立”。

> 红笔标注：条件均值、条件协方差阵、偏相关系数及独立性；服装标准例原始矩阵旁标有星号；手写提问及说明见第11、13页原图。

## 1.4 均值向量和协方差阵的估计（第13—14页）

上节已经给出了多元正态分布的定义和有关的性质，在实际问题中，通常可以假定研究对象是多元正态分布，但分布中的参数 $\mu$ 和 $\Sigma$ 是未知的，一般的做法是通过样本来估计。

在一般情况下，如果样本资料矩阵为：

$$\boldsymbol X=\begin{bmatrix}x_{11}&x_{12}&\cdots&x_{1p}\\x_{21}&x_{22}&\cdots&x_{2p}\\\vdots&\vdots&&\vdots\\x_{n1}&x_{n2}&\cdots&x_{np}\end{bmatrix}=(\boldsymbol X_1,\boldsymbol X_2,\cdots,\boldsymbol X_p)=\begin{bmatrix}\boldsymbol X_{(1)}'\\\boldsymbol X_{(2)}'\\\vdots\\\boldsymbol X_{(n)}'\end{bmatrix}$$

设样品 $\boldsymbol X_{(1)},\ldots,\boldsymbol X_{(n)}$ 相互独立，同遵从 $p$ 元正态分布 $N_p(\boldsymbol\mu,\Sigma)$，而且 $n>p,\Sigma>0$，则总体参数均值 $\mu$ 的估计量为：

$$\hat{\boldsymbol\mu}=\bar{\boldsymbol X}=\frac1n\sum_{i=1}^n\boldsymbol X_{(i)}=\frac1n\begin{bmatrix}\sum_i x_{i1}\\\sum_i x_{i2}\\\vdots\\\sum_i x_{ip}\end{bmatrix}=\begin{bmatrix}\bar X_1\\\bar X_2\\\vdots\\\bar X_p\end{bmatrix}.\tag{1.31}$$

即均值向量 $\mu$ 的估计量就是样本均值向量。这可由极大似然法推导出来。很显然，当样本资料选取的是 $p$ 个指标的数据时，当然 $\hat{\mu}=\bar{\boldsymbol X}$ 也是 $p$ 维向量。

总体参数协方差阵 $\Sigma$ 的极大似然估计为：

$$\begin{aligned}\hat\Sigma_p&=\frac1n L=\frac1n\sum_{i=1}^n(\boldsymbol X_{(i)}-\bar{\boldsymbol X})(\boldsymbol X_{(i)}-\bar{\boldsymbol X})'\\&=\frac1n\begin{bmatrix}\sum_{i=1}^n(x_{i1}-\bar X_1)^2&\cdots&\sum_{i=1}^n(x_{i1}-\bar X_1)(x_{ip}-\bar X_p)\\&\sum_{i=1}^n(x_{i2}-\bar X_2)^2\ \cdots&\sum_{i=1}^n(x_{i2}-\bar X_2)(x_{ip}-\bar X_p)\\&&\vdots\\&&\sum_{i=1}^n(x_{ip}-\bar X_p)^2\end{bmatrix}.\end{aligned}$$

其中 $L$ 是离差阵，它是每一个样品（向量）与样本均值（向量）的离差积形成的 $n$ 个 $p\times p$ 阶对称阵的和。同一元相似，$\hat\Sigma_p$ 不是 $\Sigma$ 的无偏估计。为了得到无偏估计，我们常用样本协方差阵 $\hat\Sigma=\frac1{n-1}L$ 作为总体协方差阵的估计。

可以证明，$\bar{\boldsymbol X}$ 是 $\mu$ 的无偏估计，是极小极大估计，是强相合估计，$\bar{\boldsymbol X}$ 还是 $\mu$ 的充分统计量；$\hat\Sigma$ 是 $\Sigma$ 的强相合估计，但用 $\hat\Sigma$ 估计 $\Sigma$ 是有偏的，$\frac1{n-1}L$ 才是 $\Sigma$ 的无偏估计。在实际应用中，当 $n$ 不是很大时，人们常用 $\frac1{n-1}L$ 来估计 $\Sigma$，但当 $n$ 比较大时，用 $\hat\Sigma$ 或 $\frac1{n-1}L$ 差别不大。关于估计量 $\bar{\boldsymbol X},\hat\Sigma$ 的统计性质的证明，有兴趣的读者可参见参考文献[3]。

> 【疑似原文错误·第14页】末段使用的 $\hat\Sigma$ 与前段定义的无偏估计 $\hat\Sigma=\frac1{n-1}L$ 矛盾。按前段，极大似然估计应记为 $\hat\Sigma_p=\frac1nL$；此处保留原书末段原有记号，不擅改。

## 1.5 常用分布及抽样分布（第15—19页）

多元统计研究的是多指标问题，为了解总体的特征，通过对总体抽样得到代表总体的样本，但因为信息是分散在每个样本上的，就需要对样本进行加工，把样本的信息浓缩到不包含未知量的样本函数中，这个函数称为统计量，如前面介绍的样本均值向量 $\bar{\boldsymbol X}$、样本离差阵 $L$ 等都是统计量。统计量的分布称为抽样分布。

在数理统计中常用的抽样分布有 $\chi^2$ 分布、$t$ 分布和 $F$ 分布。在多元统计中，与之对应的分布分别为 Wishart 分布、$T^2$ 分布和 Wilks 分布。

### 1.5.1 χ² 分布与 Wishart 分布（第15—16页）

在数理统计中，若 $X_i\sim N(0,1)$（$i=1,2,\cdots,n$），且相互独立，则 $\sum_{i=1}^n X_i^2$ 所遵从的分布为自由度为 $n$ 的 $\chi^2$ 分布（chi-squared distribution），记为 $\chi^2(n)$。

$\chi^2(n)$ 分布是刻画正态变量二次型的一个重要分布，在一元统计分析中有着十分重要的地位，在对有关样本均值、样本方差的假设检验或非参数检验中经常用到 $\chi^2$ 统计量。

$\chi^2(n)$ 分布的均值与方差：

$$E(\chi^2(n))=n,\quad D(\chi^2(n))=2n.$$

$\chi^2(n)$ 分布有两个重要的性质：

1. **可加性**：若 $\chi_i^2\sim\chi^2(n_i)$ 且相互独立，则 $\sum_{i=1}^k\chi_i^2\sim\chi^2(\sum_{i=1}^k n_i)$。
2. **Cochran 定理**：设 $X_i\sim N(0,1)$ 且相互独立，$A_j$ 为 $n$ 阶对称阵，$\sum_{j=1}^mA_j=I_n$，记 $\boldsymbol X=(X_1,\ldots,X_n)'$，$Q_j=\boldsymbol X'A_j\boldsymbol X$。则 $Q_1,\ldots,Q_m$ 为相互独立的 $\chi^2$ 分布变量的充要条件为 $\sum_{j=1}^m\operatorname{rank}(A_j)=n$。此时 $Q_j\sim\chi^2(n_j),\ n_j=\operatorname{rank}(A_j)$。这个性质称为 Cochran 定理，在方差分析和回归分析中起着重要作用。

从一元正态总体 $N(\mu,\sigma^2)$ 抽取容量为 $n$ 的随机样本 $X_1,X_2,\cdots,X_n$，其样本均值 $\bar X$ 和样本方差 $S^2=\frac{l_{xx}}{n-1}=\frac1{n-1}\sum_{i=1}^n(X_i-\bar X)^2$ 的抽样分布有如下结果：

（1）$\bar X$ 和 $S^2$ 相互独立。

（2）

$$\bar X\sim N\left(\mu,\frac{\sigma^2}{n}\right),\qquad\frac{(n-1)S^2}{\sigma^2}=\frac{l_{xx}}{\sigma^2}\sim\chi^2(n-1).$$

相互独立。

以上两个结论在数理统计中有着重要的应用。

在多元统计中，$\chi^2$ 分布发展为 Wishart 分布。Wishart 分布是由统计学家威沙特（Wishart）为研究多元样本离差阵 $L$ 的分布于1928年推导出来的，有人就将这个时间作为多元分析诞生的时间。Wishart 分布在多元统计中的作用与 $\chi^2$ 分布在一元统计中类似，它可以由遵从多元正态分布的随机向量直接得到，同时它也是构成其他重要分布的基础。

**定义1.7** 设 $\boldsymbol X_{(\alpha)}$（$\alpha=1,\ldots,n$）相互独立，且 $\boldsymbol X_{(\alpha)}\sim N_p(0,\Sigma)$，记样本资料矩阵 $\boldsymbol X=(\boldsymbol X_{(1)},\ldots,\boldsymbol X_{(n)})'$，则随机矩阵

$$W=\boldsymbol X'\boldsymbol X=\sum_{\alpha=1}^n\boldsymbol X_{(\alpha)}\boldsymbol X_{(\alpha)}'.\tag{1.32}$$

所遵从的分布称为自由度为 $n$ 的 $p$ 维中心 Wishart 分布，记为 $W\sim W_p(n,\Sigma)$，其中 $n\ge p,\Sigma>0$。由 Wishart 分布的定义知，当 $p=1$ 时，$\Sigma$ 退化为 $\sigma^2$，此时中心 Wishart 分布就退化为 $\sigma^2\chi^2(n)$，由此可以看出，Wishart 分布实际上是 $\chi^2$ 分布在多维正态情形下的推广。

下面不加证明地给出 Wishart 分布的五条重要性质：

1. 从 $N_p(\boldsymbol\mu,\Sigma)$ 抽取 $n$ 个随机样本，$L=\sum_{\alpha=1}^n(\boldsymbol X_{(\alpha)}-\bar{\boldsymbol X})(\boldsymbol X_{(\alpha)}-\bar{\boldsymbol X})'$。则 $\bar{\boldsymbol X}$ 与 $L$ 相互独立，且 $\bar{\boldsymbol X}\sim N_p(\boldsymbol\mu,\Sigma/n),\ L\sim W_p(n-1,\Sigma)$。
2. 若 $W_i\sim W_p(n_i,\Sigma)$（$i=1,\ldots,k$）且相互独立，则 $\sum_{i=1}^kW_i\sim W_p(\sum_{i=1}^k n_i,\Sigma)$。
3. 若 $W\sim W_p(n,\Sigma)$， $C_{q\times p}$ 为非奇异阵，则 $CWC'\sim W_q(n,C\Sigma C')$。

   > 【疑似原文表述问题】$C_{q\times p}$ 一般为矩形矩阵，“非奇异阵”通常用于方阵；这里保留原词。
4. 若 $W\sim W_p(n,\Sigma)$，$\boldsymbol a$ 为任一 $p$ 元常向量，满足 $\boldsymbol a'\Sigma\boldsymbol a\ne0$，则 $\dfrac{\boldsymbol a'W\boldsymbol a}{\boldsymbol a'\Sigma\boldsymbol a}\sim\chi^2(n)$。
5. 若 $W\sim W_p(n,\Sigma)$，$\boldsymbol a$ 为任一 $p$ 元非零常向量，则 $\dfrac{\boldsymbol a'\Sigma^{-1}\boldsymbol a}{\boldsymbol a'W^{-1}\boldsymbol a}\sim\chi^2(n-p+1)$。特别地，若 $w_{ii},\sigma_{ii}$ 分别为 $W^{-1},\Sigma^{-1}$ 的第 $i$ 个对角元，则 $\sigma_{ii}/w_{ii}\sim\chi^2(n-p+1)$。

### 1.5.2 t 分布与 T² 分布（第17—18页）

在数理统计中，若 $X\sim N(0,1)$，$Y\sim\chi^2(n)$，且 $X$ 与 $Y$ 相互独立，则称 $T=\frac{X}{\sqrt{Y/n}}$ 遵从自由度为 $n$ 的 $t$ 分布，又称为学生分布（student distribution），记为 $T\sim t(n)$。如果将 $T$ 平方，即 $T^2=n\frac{X^2}{Y}$，则 $T^2\sim F(1,n)$，即 $t(n)$ 分布变量的平方遵从第一自由度为1、第二自由度为 $n$ 的中心 $F$ 分布。

将上述 $F$ 分布的定义改写成

$$F=nX'Y^{-1}X$$

式中，用 $X'$ 表示 $X$ 的转置。由于 $X$ 为一维数字，转置与否都相同，所以可以这样写。

在多元统计中，仿照上式推广得到 $T^2$ 分布的定义如下：

**定义1.8** 设 $W\sim W_p(n,\Sigma)$，$\boldsymbol X\sim N_p(0,c\Sigma)$，$c>0,n\ge p,\Sigma>0$，且 $W$ 与 $\boldsymbol X$ 相互独立，则随机变量

$$T^2=\frac{n}{c}\boldsymbol X'W^{-1}\boldsymbol X\tag{1.33}$$

所遵从的分布为第一自由度为 $p$、第二自由度为 $n$ 的中心 $T^2$ 分布，记为 $T^2\sim T^2(p,n)$。$T^2$ 分布是霍特林（Hotelling）于1931年由一元统计推广而来的，故 $T^2$ 分布又称为 Hotelling $T^2$ 分布。其作用相当于数理统计学中的 $t$ 分布。

中心 $T^2$ 分布可化为中心 $F$ 分布，其关系可表示为：

$$\frac{n-p+1}{pn}T^2(p,n)\sim F(p,n-p+1).$$

$p=1$ 时有 $T^2(1,n)=F(1,n)$（分布意义下）。

下面不加证明地给出 $T^2$ 分布的两条重要性质：

**(1)** 设 $\boldsymbol X\sim N_p(\boldsymbol\mu,\Sigma),W\sim W_p(n,\Sigma)$ 且相互独立，则

$$n(\boldsymbol X-\boldsymbol\mu)'W^{-1}(\boldsymbol X-\boldsymbol\mu)\sim T^2(p,n).$$

**推论** 设 $\boldsymbol X_{(\alpha)}=(X_{\alpha1},X_{\alpha2},\cdots,X_{\alpha p})\prime$（$\alpha=1,2,\cdots,n$）是从 $N_p(\boldsymbol\mu,\Sigma)$ 中抽取的随机样本，$\bar{\boldsymbol X}$ 为样本均值，样本离差阵为 $L=\sum_{\alpha=1}^n(\boldsymbol X_{(\alpha)}-\bar{\boldsymbol X})(\boldsymbol X_{(\alpha)}-\bar{\boldsymbol X})\prime$，则

$$n(n-1)(\bar{\boldsymbol X}-\boldsymbol\mu)'L^{-1}(\bar{\boldsymbol X}-\boldsymbol\mu)\sim T^2(p,n-1),$$

或

$$n(\bar{\boldsymbol X}-\boldsymbol\mu)'S^{-1}(\bar{\boldsymbol X}-\boldsymbol\mu)\sim T^2(p,n-1),\quad S=\frac1{n-1}L.$$

**(2)** 设 $\boldsymbol X_i\sim N_p(\boldsymbol\mu_i,\Sigma)$（$i=1,2$），从两总体取得容量分别为 $n_1,n_2$ 的两个随机样本，若 $\boldsymbol\mu_1=\boldsymbol\mu_2$，则

$$\frac{n_1n_2}{n_1+n_2}(\bar{\boldsymbol X}_1-\bar{\boldsymbol X}_2)'S_p^{-1}(\bar{\boldsymbol X}_1-\bar{\boldsymbol X}_2)\sim T^2(p,n_1+n_2-2),$$

或

$$(\bar{\boldsymbol X}_1-\bar{\boldsymbol X}_2)'S_p^{-1}(\bar{\boldsymbol X}_1-\bar{\boldsymbol X}_2)\sim\frac{n_1+n_2}{n_1n_2}T^2(p,n_1+n_2-2).$$

其中 $\bar{\boldsymbol X}_1,\bar{\boldsymbol X}_2$ 是两样本的均值向量，$S_1,S_2$ 是各自的协方差阵，合并样本协方差阵为

$$S_p=\frac{(n_1-1)S_1+(n_2-1)S_2}{n_1+n_2-2}.$$

这个性质在下章的假设检验中有重要应用。

### 1.5.3 中心 F 分布与 Wilks 分布（第18—19页）

在一元统计中，若 $X\sim\chi^2(m)$，$Y\sim\chi^2(n)$，且 $X$ 与 $Y$ 相互独立，则称 $F=\frac{X/m}{Y/n}$ 所遵从的分布为第一自由度为 $m$、第二自由度为 $n$ 的中心 $F$ 分布，记为 $F\sim F(m,n)$。$F$ 分布本质上是从正态总体 $N(\mu,\sigma^2)$ 中随机抽取的两个样本方差的比。

$F$ 分布能否推广到多元呢？由于 $F$ 分布由两个方差比构成，而多元总体 $N_p(\mu,\Sigma)$ 的变异由协方差阵确定，它不是一个数字，这就产生了如何用一个与协方差阵 $\Sigma$ 有关的量来描述总体 $N_p(\mu,\Sigma)$ 的变异的问题，它是将 $F$ 分布推广到多元情形的关键。

描述 $N_p(\mu,\Sigma)$ 的变异度的统计参数称为广义方差。围绕这一问题产生了许多方法，有的用行列式，有的用迹，主要的方法有以下几种：

1. $|\Sigma|$；
2. $\operatorname{tr}(\Sigma)=\sum_{i=1}^p\sigma_i^2$，即主对角线元素之和；
3. 广义方差 $\triangleq\operatorname{tr}(\Sigma)=\prod_{i=1}^p\sigma_i^2$；

   > 【疑似原文错误·第18页】原书将迹写成对角元素的乘积，与第（2）项定义的迹（对角元素之和）冲突。原式保留。
4. $|\Sigma|^{1/p}$；
5. $(\operatorname{tr}(\Sigma))^{1/2}=\sqrt{\sigma_1^2+\cdots+\sigma_p^2}$；
6. $\max\{\lambda_i\}$，其中 $\lambda_i$ 是 $\Sigma$ 的特征根；
7. $\min\{\lambda_i\}$，其中 $\lambda_i$ 是 $\Sigma$ 的特征根。

在以上各种广义方差的定义中，目前使用最多的是第一种，它是 T. W. 安德森（T. W. Anderson）于1958年提出的。

下面根据第一种广义方差，仿照 $F$ 分布的定义给出多元统计中两个广义方差之比的统计量，称为 Wilks $\Lambda$ 分布。

**定义1.9** 设 $W_1\sim W_p(n_1,\Sigma),W_2\sim W_p(n_2,\Sigma)$，$\Sigma>0,n_1>p$，且 $W_1$ 与 $W_2$ 相互独立，则

$$\Lambda=\frac{|W_1|}{|W_1+W_2|}\tag{1.34}$$

所遵从的分布称为维数为 $p$、第一自由度为 $n_1$、第二自由度为 $n_2$ 的 Wilks $\Lambda$ 分布，记为 $\Lambda\sim\Lambda(p,n_1,n_2)$。

由上述定义，$\Lambda$ 分布为两个广义方差之比。

由于 $\Lambda$ 分布在多元统计中的重要性，关于它的近似分布和精确分布不断有学者进行研究。当 $p$ 和 $n_2$ 中的一个比较小时，$\Lambda$ 分布可化为 $F$ 分布，表1-2列举了常见的情况。

**表1-2 $\Lambda\sim\Lambda(p,n_1,n_2)$ 与 $F$ 分布的关系（$n_1>p$）**

| $p$ | $n_2$ | 统计量 $F$ | $F$ 的自由度 |
|---|---|---|---|
| 任意 | 1 | $\frac{1-\Lambda}{\Lambda}\frac{n_1-p+1}{p}$ | $p,n_1-p+1$ |
| 任意 | 2 | $\frac{1-\sqrt\Lambda}{\sqrt\Lambda}\frac{n_1-p}{p}$ | $2p,2(n_1-p)$ |
| 1 | 任意 | $\frac{1-\Lambda}{\Lambda}\frac{n_1}{n_2}$ | $n_2,n_1$ |
| 2 | 任意 | $\frac{1-\sqrt\Lambda}{\sqrt\Lambda}\frac{n_1-1}{n_2}$ | $2n_2,2(n_1-1)$ |

当 $p,n_2$ 不属于表1-2所列举的情况时，巴特莱特（Bartlett）指出可用 $\chi^2$ 分布来近似表示，即

$$V=-\left(n_1+n_2-\frac{p+n_2+1}{2}\right)\ln\Lambda(p,n_1,n_2)\ \overset{\text{近似}}{\sim}\ \chi^2(pn_2).$$

拉奥（Rao）后来又研究用 $F$ 分布来近似，即

$$R=\frac{1-\Lambda^{1/s}}{\Lambda^{1/s}}\frac{ts-2\lambda}{pn_2}\ \overset{\text{近似}}{\sim}\ F(pn_2,ts-2\lambda),$$

其中

$$\begin{cases}t=n_1+n_2-\dfrac{p+n_2+1}{2},\\s=\sqrt{\dfrac{p^2n_2^2-4}{p^2+n_2^2-5}},\\\lambda=\dfrac{pn_2-2}{4}.\end{cases}$$

$ts-2\lambda$ 不一定是整数，用与它最近的整数来作为 $F$ 分布的第二自由度。

若 $n_2<p$，有 $\Lambda(p,n_1,n_2)=\Lambda(n_2,p,n_1+n_2-p)$。该结论说明，在使用 $\Lambda$ 统计量时也可考虑 $n_2>p$ 的情形，有关 $\Lambda$ 统计量的其他性质参见参考文献[1]。

> 【待核·第19页】此处参数次序依原书，建议核对教材勘误。

## 参考文献（第19—20页）

1. 张尧庭，方开泰．多元统计分析引论．北京：科学出版社，1982．
2. Robb J. Muirhead. *Aspects of Multivariate Statistical Theory*. John Wiley, 1982.
3. 方开泰．实用多元统计分析．上海：华东师范大学出版社，1989．
4. 王学仁．地质数据的多变量统计分析．北京：科学出版社，1986．
5. 王国梁，何晓群．多变量经济数据统计分析．西安：陕西科学出版社，1993．
6. G. A. F. Seber. *Multivariate Observations*. John Wiley & Sons, Inc., 1984.
7. 王静龙．多元统计分析．北京：科学出版社，2008．

## 思考与练习（第20页，题目转录，未附答案）

1. 在数据处理时，为什么通常要进行标准化处理？
2. 欧氏距离与马氏距离的优缺点是什么？
3. 当变量 $X_1$ 和 $X_2$ 方向上的变差相等，且 $X_1$ 与 $X_2$ 互相独立时，采用欧氏距离与统计距离是否一致？
4. 如果正态随机向量 $\boldsymbol X=(x_1,x_2,\ldots,x_p)'$ 的协方差阵 $\Sigma$ 是对角阵，证明 $\boldsymbol X$ 的分量是相互独立的随机变量。
5. $y_1$ 与 $y_2$ 是相互独立的随机变量，且 $y_1\sim N(0,1),y_2\sim N(3,4)$。
   - (a) 求 $y_1^2$ 的分布。
   - (b) 如果 $\boldsymbol y=\begin{bmatrix}y_1\\(y_2-3)/2\end{bmatrix}$，写出 $\boldsymbol y'\boldsymbol y$ 关于 $y_1$ 与 $y_2$ 的表达式，并写出 $\boldsymbol y'\boldsymbol y$ 的分布。
   - (c) 如果 $\boldsymbol y=\begin{bmatrix}y_1\\y_2\end{bmatrix}$ 且 $\boldsymbol y\sim N(\boldsymbol\mu,\Sigma)$，写出 $\boldsymbol y'\Sigma^{-1}\boldsymbol y$ 关于 $y_1$ 与 $y_2$ 的表达式，并写出 $\boldsymbol y'\Sigma^{-1}\boldsymbol y$ 的分布。

> 注意：第5题(c)原题的二次型没有减均值；这里保留原题，不自行改为中心化形式。

<!-- 本章局部图表引用 -->
[c01-p006-01]: images/c01-p006-01.jpg
[c01-p008-01]: images/c01-p008-01.jpg
