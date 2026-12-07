# 任意の整数底のフェルマー商と二次格子上の補間

底5で二つの終点を一つにまとめた反射は、整数 $a\ge2$ のすべてに通用する。以下では、固定した $a,n$ からただ一つの正の有理数を作る。適用範囲に入る素数では、その還元が $a q_p(a)$ に等しくなる。

$b=\lfloor a/2\rfloor$ とおき、$1\le k\le b$ に対して $c_k=2$、ただし $2k=a$ のときだけ $c_k=1$ とする。

$$
C_a=\frac12\sum_{k=1}^b c_k\sum_{j=1}^{k-1}
\left(\frac1{j-k/a}-\frac1j\right).
$$

任意の整数 $n\ge1$ に対して

$$
Y_{a,n}=C_a+
\sum_{m=1}^n
\frac{(1/a)_m(1-1/a)_m}{m}
\sum_{k=1}^b\frac{c_k}{2k}\sum_{j=0}^{k-1}
\frac{1}{(1-j/k)_m(1+j/k)_m}
$$

と定める。$(u)_m$ は上昇階乗である。

**定理.** $p>\max\{a^2,b(n+1)\}$ を素数とする。$h$ を $-1/a,-1+1/a\in\mathbb F_p$ の二つの最小非負代表のうち小さい方とする。$h\le n$ なら

$$
Y_{a,n}>0,\qquad Y_{a,n}\equiv a q_p(a)\pmod p.
$$

特にこの範囲で $p\mid\operatorname{num}Y_{a,n}$ と $p^2\mid a^{p-1}-1$ は同値である。$a=5$ のとき $C_5=2/3$ で、この式は[底5の式](../base5/positive_scalar.md)に一致する。

### 証明

$H_v=\sum_{i=1}^v1/i$, $H_0=0$ とし、$D(x)$ を $x\in\mathbb F_p$ の最小非負代表までの調和和の法 $p$ での値とする。$D(x)=D(-1-x)$ であり、$x\ne0$ なら $D(x)-D(x-1)=1/x$ である。$\tau=-1/a$ とおく。[Lerch の合同式](common_matrix.md)において $\lfloor ip/a\rfloor\equiv-(ip\bmod a)/a$ であり、$p$ 倍は $1,\ldots,a-1$ の法 $a$ における置換である。$i$ と $a-i$ の反射を併せると

$$
-aq_p(a)=\sum_{k=1}^{b}c_k D(k\tau).
$$

各 $k$ に対して、整数 $t\ge0$ で

$$
T_k(t)=H_{kt}+\frac12\sum_{j=1}^{k-1}\left(\frac1{kt+j}-\frac1j\right)
$$

とおく。$h\le n$ かつ $p>b(n+1)$ なので $kh+k-1<p$ である。$h\equiv\tau$ なら

$$
T_k(h)\equiv D(k\tau)+\frac12\sum_{j=1}^{k-1}\left(\frac1{k\tau+j}-\frac1j\right).
$$

$h\equiv-1-\tau$ のときにも同じ式になる。実際、$D(kh)=D(k\tau+k-1)=D(k\tau)+\sum_{j=1}^{k-1}1/(k\tau+j)$ で、$kh+j$ を逆順に並べると $-(k\tau+j)$ になる。$p>a^2$ だからこれらの分母はすべて単元である。従って $\sum_k c_kT_k(h)\equiv C_a-aq_p(a)$。

$T_k(0)=0$ であり、$t\ge1$ において

$$
\frac{T_k(t)-T_k(t-1)}{2t}
=\frac1{2k}\sum_{j=0}^{k-1}\frac1{t^2-(j/k)^2}.
$$

$x_t=t(t+1)$, $J_m(x)=\prod_{i=0}^{m-1}(x-i(i+1))$ とおくと $J_m(x_t)-J_m(x_{t-1})=2mt\prod_{i=1}^{m-1}(t^2-i^2)$ である。$y\mapsto1/(y-\beta)$ の $1^2,\ldots,m^2$ における差商は $(-1)^{m-1}/\prod_{i=1}^m(i^2-\beta)$ である。よって $P_n(x_t)=\sum_k c_kT_k(t)$ ($0\le t\le n$) を満たす次数 $\le n$ の多項式は

$$
P_n(x)=\sum_{m=1}^n\frac{(-1)^{m-1}J_m(x)}{m}
\sum_{k=1}^b\frac{c_k}{2k}\sum_{j=0}^{k-1}
\frac1{(1-j/k)_m(1+j/k)_m}.
$$

$x_h\equiv\tau(1+\tau)=-(a-1)/a^2$ である。$J_m(\tau(1+\tau))=(-1)^m(1/a)_m(1-1/a)_m$ より $C_a-P_n(\tau(1+\tau))=Y_{a,n}$。$P_n$ の係数の分母には $p$ が現れない。実際 $k i\pm j$ は $1\le i\le n$ で正かつ $b(n+1)$ 未満である。$C_a\ge0$ で各加数は正なので、定理を得る。

### この式が捉える素数の重み

$1\le s<a$, $(s,a)=1$ に対し、$d_s$ を $d_ss\equiv\pm1\pmod a$ を満たす最小の正整数とする。$p\equiv s\pmod a$ なら $h=\lfloor d_sp/a\rfloor$ である。実際、$d_sp$ の $a$ による余りが $1$ か $a-1$ なので、右辺は所要の二つの根の一方を与え、$d_s\le a/2$ よりそれが小さい方である。

$\mathcal P_{a,n}$ を定理で扱う素数全体とする。$a$ を固定し、$(u)_+=\max(u,0)$ とすれば算術級数の素数定理から

$$
\sum_{p\in\mathcal P_{a,n}}\log p=(\kappa_a+o(1))n,\qquad
\kappa_a=\frac1{\varphi(a)}\sum_{(s,a)=1,\,1\le s<a}\left(\frac a{d_s}-b\right)_+.
$$

偶数 $a\ge4$ では $d_s=1$ の二つの類のみが寄与し、$\kappa_a=a/\varphi(a)$。奇数 $a\ge5$ では $d_s=1,2$ の各二類が寄与し、$\kappa_a=(a+2)/\varphi(a)$。$a=2,3$ では順に $1,2$ を得る。とくに $\kappa_5=7/4$ である。

有限個を除き $q_p(a)=0$ とすれば、十分大きな $n$ で $\prod_{p\in\mathcal P_{a,n}}p$ が $Y_{a,n}$ の既約分子を割る。従って、ある固定した $\eta>0$ について $\log\operatorname{num}Y_{a,n}\le(\kappa_a-\eta)n$ が無限個の $n$ で成立すれば、底 $a$ の非 Wieferich 素数は無限に存在する。この上界は未証明である。

一般化のもう一つの帰結として、恒等式 $q_p(a^d)=dq_p(a)$ により、ある底の無限性が証明されれば、その正整数冪のすべてにも移る。

[厳密算術による検算](verify_symmetric_scalar.py) · [一般の整数底に対する行列法](common_matrix.md)

[各剰余類で非 Wieferich 素数を既約分母から検出する表示](../base5/denominator.md)
