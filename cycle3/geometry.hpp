#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>

namespace conic {
using I = __int128_t;
using L = int64_t;
using V = std::array<L,3>;
using Word = std::array<L,8>;

inline void require(bool test, const char* message) {
    if (!test) throw std::runtime_error(message);
}
inline L narrow(I n) {
    require(n >= INT64_MIN && n <= INT64_MAX, "unsupported intermediate");
    return static_cast<L>(n);
}
inline L absolute(L x) { return x < 0 ? narrow(-I(x)) : x; }
inline L residue(L x,L m) { L r=x%m; return r<0?r+m:r; }
inline L root(I x) {
    require(x>=0 && x < (I(1)<<122), "radicand out of range");
    L k=static_cast<L>(std::sqrt(static_cast<double>(x)));
    while (I(k)*k>x) --k;
    while (I(k+1)*(k+1)<=x) ++k;
    return k;
}
inline V add(const V& u,const V& v,L k=1) {
    V a{};
    for (int i=0;i<3;++i) a[i]=narrow(I(u[i])+I(k)*v[i]);
    return a;
}
inline L dot(const V& x,const V& y) {
    return narrow(I(x[0])*y[0]+I(x[1])*y[1]+I(x[2])*y[2]);
}
inline V cross(const V& x,const V& y) {
    V v{};
    for (int i=0;i<3;++i) {
        int j=(i+1)%3,k=(i+2)%3;
        v[i]=narrow(I(x[j])*y[k]-I(x[k])*y[j]);
    }
    return v;
}
inline L Q(const V& h,const V& z) {
    return narrow(I(h[0])*z[1]*z[2]+I(h[1])*z[0]*z[2]+I(h[2])*z[0]*z[1]);
}
struct Form {
    V h,U,Vv;
    L N,D,A,B,C,x0=0,y0=0;
    Form(L a,L b,L c): h{a,b,c} {
        require(a>=1 && a<=b && b<=c && c<=256,"pattern range");
        N=narrow(I(a)*b*c);
        D=narrow((I(c)*c-I(a+b)*(a+b))*(I(c)*c-I(b-a)*(b-a)));
        L g=std::gcd(a,b),i=0;
        while ((a*i-c*g)%b) ++i;
        U={b/g,-a/g,0};
        Vv={i,(c*g-a*i)/b,-g};
        for (;;) {
            if (dot(U,U)>dot(Vv,Vv)) std::swap(U,Vv);
            L uv=dot(U,Vv),uu=dot(U,U);
            if (2*absolute(uv)<=uu) break;
            L k=(absolute(uv)+uu/2)/uu;
            Vv=add(Vv,U,uv>0?-k:k);
        }
        if (absolute(Q(h,U))<absolute(Q(h,Vv))) std::swap(U,Vv);
        require(cross(U,Vv)==h || cross(Vv,U)==h,"kernel index");
        A=Q(h,U); C=Q(h,Vv); B=Q(h,add(U,Vv))-A-C;
        require(I(B)*B-4*I(A)*C==D && std::gcd(std::gcd(A,B),C)==1,"form invariant");
        int found=0;
        for (int x=0;x<2;++x) for (int y=0;y<2;++y) {
            bool good=true;
            for (int j=0;j<3;++j) good &= ((h[j]+x*U[j]+y*Vv[j])%2!=0);
            if (good) {++found; x0=x; y0=y;}
        }
        require(found==1,"parity coset");
    }
    // Return false for a collision, never suppress two equal positions.
    bool reconstruct(L x,L y,L sigma,Word& w) const {
        V z=add(add(V{},U,x),Vv,y);
        require(dot(z,h)==0,"kernel");
        L sum=0;
        for (int side=0;side<2;++side) {
            V t=add(z,h,side?sigma:-sigma);
            L s=t[0]+t[1]+t[2];
            if (!side) sum=s;
            w[4*side]=s;
            for (int j=0;j<3;++j) w[4*side+1+j]=2*t[j]-s;
        }
        L off=-*std::min_element(w.begin(),w.end());
        off+=residue(-off-sum,4);
        for (int i=0;i<8;++i) {
            L d=w[i]+off;
            require(d%4==2*(i/4),"quartet parity");
            w[i]=d/2;
        }
        std::sort(w.begin(),w.end());
        return std::adjacent_find(w.begin(),w.end())==w.end();
    }
};
template<class Callback> void forms(int H,Callback process) {
    require(1<=H && H<=256,"height");
    for (L c=1;c<=H;++c) for (L b=1;b<=c;++b) for (L a=1;a<=b;++a) {
        if (!((a+b+c)&1)) continue;
        L D=narrow((I(c)*c-I(a+b)*(a+b))*(I(c)*c-I(b-a)*(b-a)));
        if (std::gcd(narrow(I(a)*b*c),D)!=1) continue;
        if (process(Form(a,b,c))) return;
    }
}
inline bool sharp(L m,L degree) {
    L d=degree+(degree&1);
    require(d>=0 && d<(L(1)<<40),"degree outside checked range");
    return I(37)*d*d*d<=I(1310)*1310*1310*m;
}
inline void verify(L m,const Word& w) {
    I j0=0,j1=0,j2=0,j3=0;
    L prev=-1;
    for (L k:w) {
        require(k>prev && k<(L(1)<<40),"position outside checked range");
        prev=k;
        I s=(k&1)?-1:1;
        j0+=s; j1-=s*k; j2+=s*k*(k-1)/2; j3-=s*k*(k-1)*(k-2)/6;
    }
    require(!j0 && !j1 && !j2 && j3==m,"Taylor check");
}
} // namespace conic
