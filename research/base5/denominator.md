# 区間調和和から作る有理数の既約分母と非 Wieferich 素数

$H_j=\sum_{k=1}^j1/k$ とし、次の正の有理数を考える。

$$
A_n=\sum_{j=1}^n
\frac{5}{(5j+1)(5j+4)}
\left(2H_j+2H_{2j}+\frac1{2j+1}-\frac53\right),\qquad
D_n=\operatorname{den}(A_n).
$$

$\operatorname{den}$ は既約分母を表す。$p>5$ に対し $h(p)=\lfloor p/5\rfloor$ ($p\equiv\pm1\pmod5$)、$h(p)=\lfloor2p/5\rfloor$ ($p\equiv\pm2\pmod5$) とする。

**定理 1.** $p>\max(5,2n+1)$ なら

$$
v_p(D_n)=
\begin{cases}
1 & h(p)\le n\ \text{かつ}\ 5^{p-1}\not\equiv1\pmod{p^2},\\
0 & \text{それ以外}.
\end{cases}
$$

従って、底5の非 Wieferich 素数が無限に存在するための必要十分条件は、無限個の $n$ で $D_n$ が $2n+1$ より大きい素因数を持つことである。一方、すべての $n$ で $v_5(D_n)\le\max(0,\lfloor\log_5(2n+1)\rfloor-1)$ が成り立つ。

**証明.** 括弧の中を $R_j$、$d_j=(5j+1)(5j+4)$ とする。$p>2n+1$ なら $R_j$ は $p$ で整である。$d_j\equiv0\pmod p$ の二つの根は $h(p)$ と $p-1-h(p)$ であり、区間 $[1,n]$ に入り得るのは前者だけである。$p>5$ と $p>2n+1$ より $5n+4<p^2$ で、二つの因子の差は $3$ だから、$p\mid d_j$ なら $v_p(d_j)=1$ である。

[調和和の反射公式](positive_scalar.md)により $R_{h(p)}\equiv-5q_p(5)$ である。従って $p$ で極を持ち得るただ一つの項が、まさに $q_p(5)\ne0$ のときに単純極を持つ。付値の異なる項を加えてもこの極は消えない。$h(p)\le2p/5$ ゆえ $p>5$ なら $2h(p)+1<p$。増大する $p$ に対して $n=h(p)$ を取れば必要十分性を得る。最後に $5\nmid d_j$ で、$R_j$ に現れる分母の5の指数は高々 $\lfloor\log_5(2n+1)\rfloor$ である。$\square$

### 小さい素数の寄与

$\mathcal P_n$ を $p>\max(5,2n+1)$, $h(p)\le n$ を満たす素数全体とする。

**定理 2.** $n\to\infty$ のとき

$$
\sum_{\substack{p\in\mathcal P_n\\q_p(5)\ne0}}\log p
\ \ge\ \log D_n-\left(\frac{83}{24}+o(1)\right)n .
$$

特に $\limsup_{n\to\infty}\log D_n/n>83/24$ なら、底5の非 Wieferich 素数は無限に存在する。無条件の上界は $\log D_n\le(125/24+o(1))n$ である。必要な下界は得られていない。

**証明.** 定理 1 により、左辺は $\log D_n$ のうち $2n+1$ より大きな素数からの寄与そのものである。$p\le\sqrt{5n+4}$ の寄与は $O(\sqrt n\log n)=o(n)$ である。実際、各項の調和和には最小公倍数 $\operatorname{lcm}(1,\ldots,2n+1)$ の分母しか要らず、ほかに $d_j$ の二因子があるので、$v_p(D_n)\log p=O(\log n)$ が一様に成り立つ。

これより大きい $p$ では $v_p(D_n)\le2$ である。さらに $n<p\le2n+1$ で付値が2になるには、同じ項で $p\mid d_j$ かつ $2j+1\ge p$ が必要である。小さい方の根では $2h(p)+1<p$ なので、大きい方の根 $j=p-1-h(p)$ が $n$ 以下でなければならない。従って $p\equiv\pm1\pmod5$ なら $p\le5(n+1)/4$、$p\equiv\pm2\pmod5$ なら $p\le5(n+1)/3$ が必要である。

最初の1乗は $p\le2n+1$ 全体で数える。追加の1乗は $p\le n$ 全体と、直前の二つの短い区間だけで数えればよい。算術級数の素数定理により、小さい側の寄与の上限の係数は

$$
2+1+\frac12\left(\frac54-1\right)+\frac12\left(\frac53-1\right)=\frac{83}{24}.
$$

最後の上界は $\mathcal P_n$ 全体の対数重みが $(7/4+o(1))n$ であることから従う。$\square$

$n=125,625,1500,3000$ における $\log D_n/n$ は、既約分母を整数で計算した後で丸めると、それぞれ $5.146744,5.188693,5.196081,5.198884$ である。これらは有限個の検算値である。

### すべての素数で同じ有理数を還元する形

$B_n=1+\sum_{j=1}^n5/d_j$, $Z_n=A_n/B_n$ とおくと $Z_n>0$ である。$p\in\mathcal P_n$ では、分子と分母を $p$ 倍して還元すると添字 $h(p)$ の項だけが残り、$Z_n\equiv-5q_p(5)\pmod p$ を得る。$B_n\equiv1\pmod5$ なので $Z_n$ の分母に必要な5の指数も $O(\log n)$ である。先の多項式補間で現れた指数 $2n+2v_5(n!)+v_5(n)$ を、この式では回避できる。

### 他の底

$a\ge3$ とし、[一般の反射公式](../general/positive_scalar.md)の記号で $S_j=\sum_{k=1}^{\lfloor a/2\rfloor}c_kT_k(j)$, $d_{a,j}=(aj+1)(aj+a-1)$ とおく。

$$
A_{a,n}=\sum_{j=1}^n\frac{a(S_j-C_a)}{d_{a,j}} .
$$

$p>\max(a^2,\lfloor a/2\rfloor(n+1),2n+1)$ では、$d_{a,j}$ は $[1,n]$ に高々一つの根を持つ。これは $-1/a,-1+1/a$ の二つの最小非負代表のうち小さい方 $h$ である。各因子は $p^2$ 未満、差は $a-2$ なので、その根での分母の付値は1である。従って $v_p(\operatorname{den} A_{a,n})=1$ は、$h\le n$ かつ $q_p(a)\ne0$ と同値であり、それ以外では付値0である。$a\ge7$ ではこの十分条件が拾う剰余類は限られる。

さらに各既約剰余類を個別に扱えば、すべての $a\ge2$ とすべての十分大きい $p$ を拾える。$1\le s<a$, $(s,a)=1$ に対し、[短い区間和の公式](../general/common_matrix.md)に現れた $G_a,\gamma_{a,s}$ を使い、

$$
A_{a,s,n}=\sum_{j=1}^n\frac{\sum_{i=1}^jG_a(i)-\gamma_{a,s}}{aj+s}
$$

とする。$p\equiv s\pmod a$, $p>\max(a^2,\lfloor a/2\rfloor(n+1),n+1)$ のとき、$v_p(\operatorname{den} A_{a,s,n})=1$ と「$\lfloor p/a\rfloor\le n$ かつ $q_p(a)\ne0$」は同値で、残りの場合の付値は0である。実際 $aj+s\equiv0$ の区間内の根はあれば $j=(p-s)/a$ だけであり、この点の分子は $-a q_p(a)$ に合同である。どの十分大きい $p$ に対しても $s=p\bmod a$, $n=\lfloor p/a\rfloor$ と取れる。この表示でも、$a$ を割る固定素数の分母の指数は $O_a(\log(n+1))$ である。

[検算コード](verify_denominator.py)
