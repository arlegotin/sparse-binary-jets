// Enumerate completed-square intervals, writing only new, checked IDs.
#include "geometry.hpp"
#include <cstdio>
#include <vector>
using namespace conic;

int main(int argc,char **argv) try {
    require(argc==5,"interval P H L sharp|any");
    L P=std::stoll(argv[1]),H=std::stoll(argv[2]),scale=std::stoll(argv[3]);
    bool bound=std::string(argv[4])=="sharp";
    require(bound || std::string(argv[4])=="any","degree policy");
    require(1<=P && P<=100000000 && 1<=scale && scale<=128 && H>=1 && H<=256,"range");
    uint32_t test=1;
    require(*reinterpret_cast<unsigned char*>(&test)==1,"requires little endian output");
    std::vector<uint64_t> seen((P+127)/128);
    L remaining=(P+1)/2,last=0,entered=0,points=0,skips=0,collisions=0,over=0,largest=0;
    forms(H,[&](const Form& f){
        if (!remaining && f.h[2]!=last) return true;
        ++entered; last=f.h[2];
        if (!f.A) {++skips; return false;}
        L c=last,s=f.A>0?1:-1,M=4*absolute(f.A);
        L ymax=f.D<0 ? root(std::max(I(0),4*(I(absolute(f.A))*P-I(f.A)*f.N))/(-f.D))
                     : scale*(1+root((P+f.N)/(c*c)));
        for (L y=f.y0;y<=ymax;y+=2) {
            I K=I(f.D)*y*y-4*I(f.A)*f.N,limit=I(M)*P;
            if (K+limit<0) continue;
            L hi=root(K+limit),lo=K<=limit?0:1+root(K-limit-1);
            L base=narrow(I(s)*f.B*y);
            for (int half=0;half<2;++half) {
                L left=half?-hi:lo,right=half?-std::max(L(1),lo):hi;
                L start=left+residue(base+M/2*f.x0-left,M);
                if (start>right) continue;
                // The raw coefficient increments by s*(2*u+M) on this progression.
                I num=I(start)*start-K;
                require(num%M==0,"nonintegral first coefficient");
                L raw=narrow(s*(num/M));
                for (L u=start;u<=right;raw+=s*(2*u+M),u+=M) {
                    ++points;
                    L m=raw<0?-raw:raw;
                    require((m&1) && m<=P,"interval");
                    uint64_t bit=uint64_t(1)<<((m>>1)&63);
                    auto& bucket=seen[m>>7];
                    if (bucket&bit) continue;
                    require((u-base)%(M/2)==0,"x");
                    Word w;
                    if (!f.reconstruct((u-base)/(M/2),y,raw>0?1:-1,w)) {++collisions; continue;}
                    if (bound && !sharp(m,w[7])) {++over; continue;}
                    verify(m,w);
                    largest=std::max(largest,w[7]);
                    require(w[7]<=UINT32_MAX,"record width");
                    uint32_t row[9]={static_cast<uint32_t>(m)};
                    for (int j=0;j<8;++j) row[j+1]=static_cast<uint32_t>(w[j]);
                    require(std::fwrite(row,sizeof(row),1,stdout)==1,"output");
                    bucket|=bit;
                    --remaining;
                }
            }
        }
        return false;
    });
    require(!std::fflush(stdout),"flush");
    std::cerr<<remaining<<" "<<last<<" "<<entered<<" "<<skips<<" "<<points<<" "
             <<collisions<<" "<<over<<" "<<largest<<"\n";
    return remaining?2:0;
} catch(const std::exception& e) {std::cerr<<e.what()<<"\n"; return 1;}
