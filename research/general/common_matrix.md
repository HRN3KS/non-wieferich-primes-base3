# 任意の整数底に対するフェルマー商の区間和と有理行列

整数 $a\ge2$ を固定する。$p>a$ を素数とし、$q_p(a)=(a^{p-1}-1)/p\pmod p$ とおく。以下では、底ごとに一つの有理行列を構成して、その法 $p$ での階数をフェルマー商に結び付ける。非 Wieferich 素数の無限性には、別に行列式の既約分子の上界が要る。

## 1. 共通の区間和

$p=ah+s$, $1\le s<a$ とし、$b=\lfloor a/2\rfloor$ とする。$1\le k\le b$ に対して $c_k=2$ とおき、$2k=a$ の場合だけ $c_k=1$ とする。次を定める。

$$
 G_a(t)=\sum_{k=1}^b\frac{c_k}{k}\sum_{j=0}^{k-1}\frac1{t-j/k},\qquad
 \gamma_{a,s}=\sum_{k=1}^b c_k\sum_{j=1}^{\lfloor ks/a\rfloor}\frac{a}{ks-aj}.
$$

**命題 1.** すべての素数 $p>a$ について

$$
 \sum_{n=1}^{\lfloor p/a\rfloor}G_a(n)\equiv\gamma_{a,s}-a q_p(a)\pmod p.
$$

**証明.** Lerch の合同式は $a q_p(a)=\sum_{i=1}^{p-1}\lfloor ai/p\rfloor/i$ を与える。これは $ai-p\lfloor ai/p\rfloor$ が $1,\ldots,p-1$ を置換することから、その積を法 $p^2$ で展開しても得られる。和の順序を交換し、$H_{p-1}=0$, $H_{p-1-m}=H_m$ を用いると

$$
 -a q_p(a)=\sum_{k=1}^{a-1} H_{\lfloor kp/a\rfloor}=\sum_{k=1}^b c_k H_{kh+\lfloor ks/a\rfloor}\quad\text{in }\mathbb F_p.
$$

$H_{kh}$ を $k$ 個ずつの組に分ければ、その寄与が $G_a$ の和になる。残りの各項は $1/(kh+j)\equiv -a/(ks-aj)$ である。ここで $1\le kh+j\le\lfloor kp/a\rfloor<p$ なので、実際に現れる分母は $p$ の単元である。$\square$

底 $5$ では $G_5(t)=3/t+1/(t-1/2)$ になり、$\gamma_{5,s}$ は順に $0,0,10,10/3$ である。一般に、$G_a$ の極は $0\le\alpha<1$ で既約分母が $b$ 以下の有理数である。分母 $v$ の極の留数は $\rho_\alpha=\sum_{v\mid k,\,1\le k\le b}c_k/k$ で、すべて正である。

## 2. 整数上の評価を異なる極に移す

$N\ge1$, $d=2N-2$ とおく。次数 $d$ 以下の多項式 $U$ に対し、$\lambda(U)=\sum_{i=0}^{N-1}U(-i)$ とする。各極 $\alpha$ に $d+1$ 個の点 $x_{\alpha,j}=\alpha-j$ ($0\le j\le d$) を置く。これらの点での Lagrange 基底を $l_{\alpha,j}$ とし、$w_{\alpha,j}=\lambda(l_{\alpha,j})$ と置けば

$$
 \sum_{j=0}^d w_{\alpha,j} U(x_{\alpha,j})=\lambda(U).
$$

従って $W(t)=\sum_{\alpha,j}\rho_\alpha w_{\alpha,j}/(t-x_{\alpha,j})$ とすれば、$WU-\lambda(U)G_a$ の留数の和は、極を整数差ごとにまとめた各類で零である。$\Delta P(t)=P(t)-P(t-1)$ と書くと

$$
 WU=\Delta P_U+\lambda(U)G_a
$$

となる有理関数 $P_U$ を $U$ に線形に取れる。実際、$1/(t-\alpha+j)-1/(t-\alpha)$ は $\sum_{i=1}^j1/(t-\alpha+i)$ の差分であり、多項式部分も有理係数で差分を戻せる。$P_U$ は非負整数と $z_s=-s/a$ ($\gcd(s,a)=1$) で正則である。後者では $z_s$ の既約分母が $a$、極の既約分母が $b$ 以下であることを使った。

$f_i(t)=\binom{-t}{i}$ ($0\le i<N$), $\Lambda_{ij}=\lambda(f_if_j)$ とする。$V_{ki}=\binom{k}{i}$ ($0\le k,i<N$) は対角成分 1 の下三角行列なので、$\Lambda=V^{\mathsf T}V$ であり **$\det\Lambda=1$** である。

## 3. すべての剰余類で同じ行列を使う

$A_U(t)=\sum_{k=0}^{d}(-1)^k(\Delta^{d-k}B)(t-k)(\Delta^kU)(t)$ とおくと、差分の積の公式から $\Delta A_U=U\Delta^{d+1}B$ となる。各 $z_s$ において $U\mapsto(\Delta^kU)(z_s)$ は双対空間の基底である。このため $A_U(z_s)=-P_U(z_s)-\gamma_{a,s}\lambda(U)$ を全 $U$ で満たすために必要な $(\Delta^{d-k}B)(z_s-k)$ が定まる。$k=d$ から順に $B(z_s-k)$ を復元できる。異なる $s$ の補間点は整数差で重ならないので、ただ一つの次数 $<\varphi(a)(d+1)$ の多項式 $B$ が得られる。

$\widetilde W=W+\Delta^{d+1}B$, $\widetilde P_U=P_U+A_U$ とおく。整数 $L\ge0$ と $U=f_i f_j$ に対して

$$
 M_{ij}=-\widetilde P_U(L)-\lambda(U)\sum_{n=1}^L G_a(n),\qquad v(n)=(f_0(n),\ldots,f_{N-1}(n))^{\mathsf T}
$$

とする。$p>\max\{2a^2(N+2),b(L+2N+1)\}$ なら

$$
 M-aq_p(a)\Lambda\equiv\sum_{L<n\le h}\widetilde W(n)v(n)v(n)^{\mathsf T}\pmod p.
$$

$h<L$ の場合は逆向きの和とする。これは $h\equiv z_s\pmod p$ と命題 1、そして $\widetilde P_U(z_s)=-\gamma_{a,s}\lambda(U)$ から従う。上の十分条件では、$P_U(z_s)$ に現れる単純分数の分母の素因数は $a v(d+2)$ 以下、$v\le b$ である。$B$ の補間点の差の分子は $a(d+1)$ 以下で、各多項式基底の変換には $d+1$ 以下の素因数しか要らない。和の評価では $v n+v j-v\alpha\le v\max(L,h)+v d<p$ である。$n\ge1$ なので分母は正である。特に左辺の階数は $|h-L|$ 以下になる。

## 4. 無限性を導くための上界

$Z(t)=\prod_{\gcd(s,a)=1,\,1\le s<a}\prod_{k=0}^d(t-z_s+k)$ とおく。$B$ に $ZC$ ($C\in\mathbb Z[t]$) を足しても端点の条件は保たれる。すべての十分大きな素数で $q_p(a)=0$ と仮定し、大きな素数 $\ell$ に対し $N=\lfloor\ell/(20a^2)\rfloor$, $H=\lfloor\ell/a\rfloor$, $L=H-N$ とする。

$D=ZC$ と書く。$D(H),\ldots,D(H-d)$ は法 $\ell$ で零である。$r=0,\ldots,N-1$ の順に、$\Delta^{d+1}D(H-r)$ に初めて現れる $D(H-d-1-r)$ の値を指定して、新しい $\widetilde W(H-r)$ を $1\pmod\ell$ にできる。この $N$ 点で $Z$ は零でない。同じ端点の零点からは外れ、他の端点とぶつかれば $\ell$ が絶対値 $a(d+N+1)<\ell$ の非零整数を割ることになる。従って $C$ の必要な値を法 $\ell$ で補間し、係数を整数に持ち上げればよい。$N$ 個の相異なる点での多項式評価行列は正則であるから、$\det M\ne0\pmod\ell$ となる。

$|h-L|<N$ のすべての素数は上の整性条件を満たす（$a$ は固定し $N$ を十分大きくする）。階数評価から $v_p(\det M)\ge N-|h-L|$。素数定理で三角形の重みを足すと、仮定の下で

$$
 \log |\operatorname{num}\det M|\ \ge\sum_p(N-|\lfloor p/a\rfloor-L|)_+\log p=(a+o(1))N^2.
$$

最後の係数は $\int_0^\infty(1-|t/a-\lim L/N|)_+\,dt=a$ から得られる。従って、この同じ非零行列に対し、ある固定した $\eta>0$ で $(a-\eta)N^2$ 以下の上界を無限個の $N$ で証明すれば、求める無限性が従う。その上界は本稿では得られていない。

[底5の原稿と検算コード](../base5/) · [一般の底での厳密検算](verify_general_matrix.py) · [S. Seki, Integers 24 (2024), A22, Theorem 4 (Lerch)](https://math.colgate.edu/~integers/y22/y22.pdf)
