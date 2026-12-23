---
title: 多项式-FFT和NTT
date: 2026-12-22 21:03:49
mathjax: true
categories: 
    - 算法学习
tags: 
    - 多项式
    - FFT
    - NTT
---

在多项式学习中，**FFT**与**NTT**算法的作用格外**重要**。

---

## 前置内容

先说一些重要的基础内容

记多项式 $F(x) = \sum_{i=0}^{n} f_i x^i$ ， $G(x) = \sum_{i=0}^{n} g_i x^i$

多项式乘法 : $F(x) \times G(x) = \sum_{i=0}^{n+m} x^i \sum_{j=0}^{i} f_j g_{i-j}$

多项式有两种表示方法，一种是表达式（系数）表示法，如上，另一种就是点值表示法。

即用一串点序列代表一个多项式 $\{(x_i,y_i)\}$ ，一个 $n$ 次多项式用 $n+1$个点表示

*（注：点值表示法可以表示唯一方程，可以通过插值求出原本系数）*

多项式乘法的公式如上，这种公式一看就只能 $O(n^2)$ 求，但是用了点值就不一样了，同一个横坐标的点相乘就可以得出新函数的对应点，但是要求 $n$ 次与 $m$次的多项式相乘，要至少有预留 $n+m+1$ 个点。

对了，你还要学虚数和割圆方程、单位根及偶次单位根，和数论原根，在此不再讲述

---

## 算法基本思想

现在你发现原本的直接套用公式求多项式乘积的方法太劣了！！！完全做不了优化，所以你希望使用点值表示法做乘积，但是你要求至少 $n+m+1$ 个点的点值，一个一个往里带入太麻烦了，还是 $O(n^2)$ 的，所以你想用一个优秀的方法，直接快速处理出多个点的点值。于是就有了两种方案。

1. 使用单位根的互换迭代

2. 使用模的既约剩余系下的原根的循环迭代性质

这分别对应了 **FFT** 与 **NTT** 对点值得两种处理形式。而且简单来说，他们得基本内容都是利用算符得相互迭代从而快速求出带入点值。

## FFT

~~非常有名气的音游曲~~

现在考虑对函数系数做转化

举个例子，对于一共 8 项的多项式：

$$
f(x) = a_0 + a_1x + a_2x^2 + a_3x^3 + a_4x^4 + a_5x^5 + a_6x^6 + a_7x^7
$$

按照次数的奇偶来分成两组，然后右边提出一个 $x$：

$$
\begin{aligned} f(x) &= (a_0 + a_2x^2 + a_4x^4 + a_6x^6) + (a_1x + a_3x^3 + a_5x^5 + a_7x^7) \\ &= (a_0 + a_2x^2 + a_4x^4 + a_6x^6) + x(a_1 + a_3x^2 + a_5x^4 + a_7x^6) \end{aligned}
$$

分别用奇偶次次数建立新的函数：

$$
\begin{aligned} G(x) &= a_0 + a_2x + a_4x^2 + a_6x^3 \\ H(x) &= a_1 + a_3x + a_5x^2 + a_7x^3 \end{aligned}
$$

那么原来的 $f(x)$ 用新函数表示为：

$$
f(x) = G(x^2) + x \times H(x^2)
$$

利用偶数次单位根的性质 $\omega_n^i = -\omega_n^{i+n/2}$，和 $G(x^2)$ 和 $H(x^2)$ 是偶函数，我们知道在复平面上 $\omega_n^i$ 和 $\omega_n^{i+n/2}$ 的 $G(x^2)$ 的 $H(x^2)$ 对应的值相同。得到：

$$
\begin{aligned} f(\omega_n^k) &= G((\omega_n^k)^2) + \omega_n^k \times H((\omega_n^k)^2) \\ &= G(\omega_n^{2k}) + \omega_n^k \times H(\omega_n^{2k}) \\ &= G(\omega_{n/2}^k) + \omega_n^k \times H(\omega_{n/2}^k) \end{aligned}
$$

和：

$$
\begin{aligned} f(\omega_n^{k+n/2}) &= G(\omega_n^{2k+n}) + \omega_n^{k+n/2} \times H(\omega_n^{2k+n}) \\ &= G(\omega_n^{2k}) - \omega_n^k \times H(\omega_n^{2k}) \\ &= G(\omega_{n/2}^k) - \omega_n^k \times H(\omega_{n/2}^k) \end{aligned}
$$

于是在系数角度可以分治。

从感性层面理解，在你多次分治的过程中，偶次单位根可以堆叠并反转，所以可以处理。

接下来，讲讲代码。

我们根据上面的做法可以得出一个直接进行分治的写法，需要注意由于要支持偶次单位根的足够的分治次数，所以尽量补齐 $2^n$ 的系数。参考代码如下(LUOGU P)

```cpp
#include<bits/stdc++.h>
using namespace std;
typedef long double ldb;
const ldb PI = acos(-1.00);
const int N = 3e6+10;
int n,m;
struct comp{ldb x,y;comp(ldb xx=0,ldb yy=0){x=xx,y=yy;}}a[N],b[N],c[N];
comp operator+ (comp a,comp b){return comp(a.x+b.x,a.y+b.y);}
comp operator- (comp a,comp b){return comp(a.x-b.x,a.y-b.y);}
comp operator* (comp a,comp b){return comp(a.x*b.x-a.y*b.y,a.x*b.y+a.y*b.x);}
void fft(int lim,comp *a,int tp)
{
    if(lim==1)return ;
    comp a1[lim>>1],a2[lim>>1];
    for(int i = 0;i<lim;i+=2)a1[i>>1]=a[i],a2[i>>1]=a[i+1];//分组
    fft(lim>>1,a1,tp),fft(lim>>1,a2,tp);//分治
    comp w(1,0),wn(cos(2.00*PI/(ldb)lim),tp*sin(2.00*PI/(ldb)lim));
    for(int i = 0;i<(lim>>1);i++,w=w*wn)a[i]=a1[i]+w*a2[i],a[i+(lim>>1)]=a1[i]-w*a2[i];//考虑直接
}
int main()
{
    ios::sync_with_stdio(false);
    cin.tie(0),cout.tie(0);
    cin>>n>>m;
    for(int i = 0;i<=n;i++)cin>>a[i].x;
    for(int i = 0;i<=m;i++)cin>>b[i].x;
    int lim=1;while(lim<=n+m)lim<<=1;
    fft(lim,a,1),fft(lim,b,1);
    for(int i = 0;i<=lim;i++)c[i] = a[i]*b[i];
    fft(lim,c,-1);
    for(int i = 0;i<=n+m;i++)c[i].x = c[i].x/lim;
    for(int i = 0;i<=n+m;i++)cout<<int(c[i].x+0.5)<<" ";
    return 0;
}
```

观察，我们分治的过程是不断地把对位分到两边，观察容易得到，互换位置的其实是二进制位（看作字符串）倒转的位置，例如：

当 $ n=8 $ 时

$$
1 (001)_2 \to 4 (100)_2
$$

$$
3 (011)_2 \to 6 (110)_2
$$

$$
0,1,2,3,4,5,6,7,8 \to 0,4,2,6,1,5,3,7
$$\

考虑预处理翻转流程后使用，迭代不断合并，循环第一层迭代步长并计算半区间，第二层枚举区间内的点值合并。可以写出如下代码。

```cpp
#include<bits/stdc++.h>
using namespace std;
typedef double ldb;
const ldb PI = acos(-1.00);
const int N = 5e6+10;
int n,m,l,lim=1;
int rev[N];
struct comp{ldb x,y;comp(ldb xx=0,ldb yy=0){x=xx,y=yy;}}a[N],b[N],c[N];
comp operator+ (comp a,comp b){return comp(a.x+b.x,a.y+b.y);}
comp operator- (comp a,comp b){return comp(a.x-b.x,a.y-b.y);}
comp operator* (comp a,comp b){return comp(a.x*b.x-a.y*b.y,a.x*b.y+a.y*b.x);}
void fft(comp *a,int tp)
{
    for(int i = 0;i<lim;i++)if(i<rev[i])swap(a[i],a[rev[i]]);
    for(int mid = 1;mid<lim;mid<<=1)//半区间迭代（步长=半区间长*2）
    {
        comp Wn(cos(PI/mid),tp*sin(PI/mid));//单位根旋转度
        for(int r = mid<<1,j=0;j<lim;j+=r)//对每个区间做合并
        {
            comp w(1,0);
            for(int k = 0;k<mid;k++,w=w*Wn)
            {
                comp x = a[j+k],y = w*a[j+mid+k];
                a[j+k]=x+y,a[j+mid+k]=x-y;//蝶形运算优化
            }
        }
    }
}
int main()
{
    ios::sync_with_stdio(false);
    cin.tie(0),cout.tie(0);
    cin>>n>>m;
    for(int i = 0;i<=n;i++)cin>>a[i].x;
    for(int i = 0;i<=m;i++)cin>>b[i].x;
    while(lim<=n+m)lim<<=1,l++;
    for(int i = 0;i<lim;i++)rev[i]=(rev[i>>1]>>1)|((i&1)<<(l-1));
    fft(a,1),fft(b,1);
    for(int i = 0;i<=lim;i++)c[i] = a[i]*b[i];
    fft(c,-1);
    for(int i = 0;i<=n+m;i++)cout<<int(c[i].x/ldb(lim)+0.5)<<" ";//注意这里一定要除以n
    return 0;
}
```

## NTT

快速数论变换，本质和FFT一致，但是，但是把单位根换成了原根，常数和精度损失就小了很多。

原根，指代一个数 $g$ 在摸 $m$ 下的幂次循环节位 $\varphi(m)$ 的数，也就是顶满欧拉定理的上界。但是在 NTT 中，一般要求 $m$ 是质数，且 $\varphi(m)$ 必须有足够多的 $2$ 因子去支持分治，例如模数 $998244353$ 的 $\varphi$ 就有 $23$ 个 $2$ 因子。

所以我们可以写出如下代码

```cpp
#include<bits/stdc++.h>
using namespace std;
typedef long long ll;
const ll mod = 998244353,pmod = 998244352,g = 3;
const int N = 4e6+10;
int n,m,k;
int rev[N];
ll F[N],G[N];
ll qpow(ll a,ll b)
{
    ll ret = 1;
    while(b)
    {
        if(b&1)ret = ret*a%mod;
        a = a*a%mod,b>>=1;
    }
    return ret;
}
void ntt(ll *a,int n,int on)
{
    for(int i = 0;i<n;i++)if(i<rev[i])swap(a[i],a[rev[i]]);
    for(int o = 2,m = 1;o<=n;o<<=1,m<<=1)
    {
        ll ng = qpow(g,pmod/o);
        for(int i = 0;i<n;i+=o)
        {
            ll cg = 1;
            for(int j = 0;j<m;j++,cg=ng*cg%mod)
            {
                ll x = a[i+j],y = a[i+m+j]*cg%mod;
                a[i+j]=(x+y)%mod,a[j+m+i]=((x-y)%mod+mod)%mod;
            }
        }
    }
    if(on==-1)
    {
        reverse(a+1,a+n);//此处注意，反转只能反转1~n-1，反转0会导致错误
        ll inv = qpow(n,mod-2);
        for(int i = 0;i<n;i++)a[i]=(a[i]*inv)%mod;
    }
}
int main()
{
    ios::sync_with_stdio(false);
    cin.tie(0),cout.tie(0);
    cin>>n>>m,k=1;
    while(k<=n+m)k<<=1;
    for(int i = 0;i<=n;i++)cin>>F[i];
    for(int i = 0;i<=m;i++)cin>>G[i];
    for(int i = 0;i<k;i++)rev[i]=rev[i>>1]>>1|((i&1)?(k>>1):0);
    ntt(F,k,1),ntt(G,k,1);
    for(int i = 0;i<k;i++)F[i] = (F[i]*G[i])%mod;
    ntt(F,k,-1);
    for(int i = 0;i<=n+m;i++)cout<<F[i]<<" ";
    return 0;
}
```