#include "geometry.hpp"
using namespace conic;
int main() {
    L largest=0,patterns=0;
    forms(256,[&](const Form& f){
        ++patterns;
        if (!f.A) return false;
        L n=400000000000000LL+f.N,c=f.h[2];
        I term=4*I(absolute(f.A))*n;
        L y=f.D<0?root(term/(-f.D)):128*(1+root(n/(c*c)));
        I rad=term+(f.D>0?I(f.D)*y*y:0);
        L x=narrow((root(rad)+I(absolute(f.B))*y)/(2*absolute(f.A)));
        I extent=1;
        for (int j=0;j<3;j++)
            extent+=I(x)*absolute(f.U[j])+I(y)*absolute(f.Vv[j])+f.h[j];
        largest=std::max(largest,narrow(extent));
        return false;
    });
    require(largest<(L(1)<<40),"position bound");
    for (int b=1;b<=60;++b) {
        for (L k:{(L(1)<<b)-1,L(1)<<b,(L(1)<<b)+1}) {
            I q=I(k)*k;
            require(root(q-1)==k-1 && root(q)==k && root(q+1)==k,"integer root");
        }
    }
    std::cout<<patterns<<" "<<largest<<"\n";
}
