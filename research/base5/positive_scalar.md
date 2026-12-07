# 底5のフェルマー商を検出する正の有理数

$p>5$ を素数、$q_p(5)=(5^{p-1}-1)/p\pmod p$ とする。$p^2\mid 5^{p-1}-1$ を満たすとき、$p$ を底5の Wieferich 素数と呼ぶ。以下の合同式では、$p\bmod 5$ の四つの類に同じ有理数を用いる。

## 1. 二つの終点は同じ二次式の根になる

$H_t=\sum_{j=1}^t1/j$, $H_0=0$ とし、整数 $h$ を

$$
h=h(p)=\begin{cases}
\lfloor p/5\rfloor & (p\equiv 1,4\pmod5),\\
\lfloor 2p/5\rfloor & (p\equiv 2,3\pmod5)
\end{cases}
$$

で定める。$p\bmod 5$ が順に $1,2,3,4$ のとき、$h\pmod p$ は順に $-1/5,-4/5,-1/5,-4/5$ になる。従って $h(h+1)\equiv-4/25$ である。すべての場合に $2h+1<p$ である。

**補題.** $G(t)=3/t+4t/(4t^2-1)$ とおくと

$$
\sum_{j=1}^{h}G(j)\equiv\frac23-5q_p(5)\pmod p.
$$

**証明.** $x\in\mathbb F_p$ に対し、その $0,\ldots,p-1$ の代表元を $[x]_p$ とし、$D(x)=H_{[x]_p}\pmod p$ と書く。$D(x)=D(-1-x)$ である。$\lfloor kp/5\rfloor$ は $-(kp\bmod 5)/5$ に合同なので、$k=1,\ldots,4$ の四つの値を取れば $-r/5$ ($1\le r\le4$) が一度ずつ現れる。Lerch の合同式と反射から

$$
-5q_p(5)=2D(-1/5)+2D(-2/5)
$$

を得る。一方、$4j/(4j^2-1)=1/(2j-1)+1/(2j+1)$ より

$$
\sum_{j=1}^h G(j)=2(H_h+H_{2h})+\frac1{2h+1}-1.
$$

$h\equiv-1/5$ なら最後の二項は $2/3$ である。$h\equiv-4/5$ なら $D(h)=D(-1/5)$, $D(2h)=D(3/5)=D(-2/5)+5/3$ であり、最後の二項は $-8/3$ になる。両方から同じ合同式が従う。$\square$

## 2. 二次格子上の補間

$(z)_k=z(z+1)\cdots(z+k-1)$ とする。各整数 $n\ge1$ に対して

$$
Y_n=\frac23+\frac12\sum_{k=1}^n
\frac{(1/5)_k(4/5)_k}{k}
\left(\frac3{(k!)^2}+\frac1{(1/2)_k(3/2)_k}\right)
$$

とおく。

**定理.** $Y_n>2/3$ である。$p>5$, $2n+1<p$, $h(p)\le n$ ならば

$$
Y_n\equiv 5q_p(5)\pmod p.
$$

特に、この範囲では $p$ が $Y_n$ の既約分子を割ることと、$p$ が底5の Wieferich 素数であることは同値である。

**証明.** $x_j=j(j+1)$ および $J_k(x)=\prod_{i=0}^{k-1}(x-i(i+1))$ とおく。$x_j-i(i+1)=(j-i)(j+i+1)$ を用いると

$$
J_k(x_j)-J_k(x_{j-1})=2kj\prod_{i=1}^{k-1}(j^2-i^2).
$$

$G(j)/(2j)=3/(2j^2)+1/(2(j^2-1/4))$ である。$y\mapsto1/(y-\beta)$ の $1^2,\ldots,k^2$ における差商は $(-1)^{k-1}/\prod_{i=1}^k(i^2-\beta)$ となる。よって Newton 補間から

$$
P_n(x)=\frac12\sum_{k=1}^n\frac{(-1)^{k-1}}{k}J_k(x)
\left(\frac3{(k!)^2}+\frac1{(1/2)_k(3/2)_k}\right)
$$

は $P_n(0)=0$, $P_n(x_j)-P_n(x_{j-1})=G(j)$ ($1\le j\le n$) を満たす。$J_k(-4/25)=(-1)^k(1/5)_k(4/5)_k$ なので $Y_n=2/3-P_n(-4/25)$ である。条件 $2n+1<p$ により係数の分母は $p$ の単元である。従って $P_n(-4/25)\equiv P_n(x_h)$。補題と各加数の正値性から結論を得る。$\square$

## 3. 無限性に必要な比較

上の定理の範囲の素数の集合を $\mathcal P_n$ とする。$p>\max(5,2n+1)$ のうち $p\equiv\pm1\pmod 5$ なら $p<5(n+1)$ まで、$p\equiv\pm2\pmod5$ なら $p<5(n+1)/2$ までが入る。算術級数の素数定理により

$$
\sum_{p\in\mathcal P_n}\log p
=\left(\frac{5-2}{2}+\frac{5/2-2}{2}+o(1)\right)n
=\left(\frac74+o(1)\right)n.
$$

$\operatorname{num}$ は正の有理数の既約分子とする。従って

$$
\sum_{\substack{p\in\mathcal P_n\\q_p(5)\ne0}}\log p
\ \ge\ \left(\frac74+o(1)\right)n-\log\operatorname{num}Y_n .
$$

ある固定した $\eta>0$ に対して $\log\operatorname{num}Y_n\le(7/4-\eta)n$ が無限個の $n$ で成立すれば、非 Wieferich 素数の無限性が従う。

## 4. 分母に残る5の冪

**命題.** $n=5^r$, $r\ge1$ のとき

$$
v_5(Y_n)=-2n-2v_5(n!)-r.
$$

**証明.** 第 $k$ 加数は

$$
\frac{\prod_{i=0}^{k-1}(5i+1)(5i+4)}
{2k5^{2k}(k!)^2}
\left(3+\frac{16^k}{(2k+1)\binom{2k}{k}^2}\right).
$$

$k=n$ では $(1+X)^{2n}\equiv(1+X^n)^2\pmod5$ より $\binom{2n}{n}\equiv2\pmod5$。括弧内は $3+1/4\equiv2\pmod5$ になる。$k<n$ では $v_5\binom{2k}{k}\le r$, $v_5((2k+1)\binom{2k}{k})\le r$ である。実際、階乗の付値を与える床関数の差は、どちらも各 $5^e\le2k+1$ につき高々1である。従って括弧内の付値は $-2r$ 以上である。$j=n-k$ とおくと $v_5(k!)\le v_5(n!)-r$, $v_5(k)=v_5(j)$ なので、第 $k$ 加数の付値は

$$
-2n-2v_5(n!)+2j-v_5(j)>-2n-2v_5(n!)
$$

となる。最小の付値を持つ項は第 $n$ 加数だけである。$\square$

$Y_n>2/3$ と $v_5(n!)=(n-1)/4$ から、$n=5^r$ 上では

$$
\log\operatorname{num}Y_n\ \ge\ \left(\frac52\log 5+o(1)\right)n .
$$

$\frac52\log5=4.02359\ldots>7/4$ なので、この部分列では第3節の十分条件は成立しない。

一方、全 $n$ で $\log\operatorname{num}Y_n\le(5+\frac52\log 5+o(1))n$ という上界は得られる。実際、$A_k=(1/5)_k(4/5)_k/(k!)^2$, $B_k=(1/5)_k(4/5)_k/((1/2)_k(3/2)_k)$ はともに $1$ 以下で、$Y_n\le 2/3+2H_n$ である。$\ell\ne5$ の各素数冪 $\ell^e$ に対して二つの分子の等差数列 $5i+1,5i+4$ には各々 $\lfloor k/\ell^e\rfloor$ 個以上の倍数がある。よって $A_k$ は $5$ 以外で整である。$B_k$ の二つの分母の列 $2j-1,2j+1$ ($1\le j\le k$) では、奇素数冪の倍数は各々高々 $\lfloor k/\ell^e\rfloor+1$ 個で、偶数は現れない。従って $5$ 以外の共通分母は $6\operatorname{lcm}(1,\ldots,n)\operatorname{lcm}(1,\ldots,2n+1)^2$ で消せる。$5$ の必要な指数は同じ数え方で $2n+2v_5(n!)+O(\log n)$ 以下である。$\log\operatorname{lcm}(1,\ldots,m)\sim m$ を用いれば上界が従う。第3節の係数に届く上界は得られていない。

[厳密検算](verify_positive_scalar.py) · [一般の底の区間和と Lerch の合同式](../general/common_matrix.md)
