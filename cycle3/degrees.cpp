// Standalone all-pattern minimization under an inclusive cap.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using Word=std::array<int,8>;
struct Triple {
    uint32_t norm,product;
    uint16_t a,b;
    bool operator<(Triple t) const {
        return norm==t.norm?product<t.product:norm<t.norm;
    }
    void fill(int *dst,int sign) const {
        int c=product/a/b;
        dst[0]=sign*(a+b+c);
        dst[1]=sign*(a-b-c);
        dst[2]=sign*(b-a-c);
        dst[3]=sign*(c-a-b);
    }
};
struct Query {
    uint64_t m;
    int cap;
    uint64_t triples=0,sums=0,diffs=0;
    Word best[2]{};
    void visit(Triple x,int sx,Triple y,int sy) {
        for (int j=0;j<2;++j) {
            Word w{};
            x.fill(&w[4*j],sx);
            y.fill(&w[4*(1-j)],sy);
            int k=-*std::min_element(w.begin(),w.end());
            while ((k+w[0])%4) ++k;
            for (int i=0;i<8;i++) {
                if ((w[i]+k)%4!=2*(i/4)) throw std::runtime_error("parity");
                w[i]=(w[i]+k)/2;
            }
            std::sort(w.begin(),w.end());
            if (std::adjacent_find(w.begin(),w.end())!=w.end()) throw std::runtime_error("tie");
            Word& b=best[j];
            if (w[7]<=cap && (!b[7] || w[7]<b[7] || (w[7]==b[7] && w<b))) b=w;
        }
    }
    void run() {
        std::vector<Triple> rows;
        if (cap<0 || cap>1500 || !(m%2) || m>4000000000ULL)
            throw std::runtime_error("out of range");
        // Even 1500^3 fits uint32_t.
        uint32_t D=cap;
        for (uint32_t c=5;c+3<=D;c+=2)
            for (uint32_t b=3;b<c && b+c<=D;b+=2)
                triples+=(b-1)/2;
        rows.reserve(triples);
        for (uint32_t c=5;c+3<=D;c+=2)
            for (uint32_t b=3;b<c && b+c<=D;b+=2)
                for (uint32_t a=1;a<b;a+=2)
                    rows.push_back({a*a+b*b+c*c,a*b*c,uint16_t(a),uint16_t(b)});
        std::sort(rows.begin(),rows.end());
        uint64_t gap=2*m;
        for (size_t i=0;i<rows.size();++i) {
            Triple x=rows[i];
            uint64_t p=x.product;
            for (size_t j=i;j<rows.size() && rows[j].norm==x.norm;++j) {
                Triple y=rows[j];
                uint64_t q=y.product;
                if (q-p>gap) break;
                if (q-p==gap) {
                    ++diffs;
                    visit(x,1,y,1);
                    visit(y,-1,x,-1);
                }
                if (q+p==gap) {
                    ++sums;
                    visit(x,-1,y,1);
                    visit(y,-1,x,1);
                }
            }
        }
        std::cout<<m<<" "<<cap<<" "<<triples<<" "<<diffs<<" "<<sums;
        for (auto& s:best) {
            for (int i:s) std::cout<<" "<<i;
        }
        std::cout<<"\n";
    }
};
int main(int argc,char** argv) try {
    if (argc==3) {
        Query{std::stoull(argv[1]),std::stoi(argv[2])}.run();
        return 0;
    }
    if (argc!=1) throw std::runtime_error("degrees [magnitude degree]");
    for (auto q:{Query{257,156},Query{66049,870},Query{37,1310},Query{16673,1472}}) q.run();
} catch (const std::exception& e) {std::cerr<<e.what()<<"\n";return 1;}
