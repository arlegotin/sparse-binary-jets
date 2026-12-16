// Batched, deterministic first-hit searches with optional degree improvement.
#include "geometry.hpp"
#include <vector>
#include <chrono>
using namespace conic;
using Mask=uint64_t;
struct Table {
    int q;
    std::vector<Mask> data;
    explicit Table(int m):q(m),data(m*m*(m==128?2:m)) {
        std::vector<bool> square(q);
        for (int i=0;i<q;i++) square[i*i%q]=true;
        for (int d=0;d<q;d++) for (int n=0;n<q;n++) {
            // Bits are the candidates y,y+2,...,y+126.
            Mask* dst=data.data()+(q*d+n)*(q==128?2:q);
            if (q==128) {
                for (int y=0;y<128;++y)
                    if (square[(d*y*y+n)%q]) dst[y&1]|=Mask(1)<<(y/2);
            } else {
                Mask mask=0;
                for (int j=q+62;j>=0;--j) {
                    int y=2*j%q;
                    mask=(mask<<1)|square[(d*y*y+n)%q];
                    if (j<q) dst[y]=mask;
                }
            }
        }
    }
    const Mask* get(L D,I n) const {
        return data.data()+(q*residue(D,q)+residue(static_cast<L>(n%q),q))*(q==128?2:q);
    }
};
constexpr int mods[]={128,9,5,7,11,13,17,19,23,29,31,37,41,43};
std::vector<Table> tables;
enum Counter {FORMS,SIGNS,RAMIFIED,INERT,MASKED,YS,TESTED,ROOTS,EXACT,COLLIDE,OVER,VALID,
              ZERO_A,PRUNED,NC};
struct Result {
    L counters[NC]={};
    Word best{};
    V h{};
    L sign=0;
};
struct Pattern {
    Form f;
    int type;
    std::vector<std::pair<int,int>> tests;
    explicit Pattern(const Form& form):f(form) {
        L D=f.D;
        type=D<0?1:(I(root(D))*root(D)==D?4:2);
        // The small prime portion of the anisotropic and ramified tests.
        for (int q:{3,5,7,11,13,17,19,23,29,31,37,41,43}) {
            if (D%q==0) tests.emplace_back(q,1);
            else if (f.N%q) {
                bool sq=false;
                for (int i=1;i<=q/2;i++) if (i*i%q==residue(D,q)) sq=true;
                if (!sq) tests.emplace_back(q,2);
            }
        }
    }
    bool reject(L n,Result& r) const {
        if (!n) return false;
        if ((f.N&1) && (__builtin_ctzll(static_cast<Mask>(n))&1)) {
            ++r.counters[INERT]; return true;
        }
        for (auto [q,kind]:tests) {
            if (kind==1) {
                L t=residue(narrow((-4*I(f.N)*n)%q),q);
                int i=0;
                while (i<=q/2 && i*i%q!=t) ++i;
                if (i>q/2) {++r.counters[RAMIFIED]; return true;}
            } else if (n%q==0) {
                L v=n; bool odd=false;
                while (v%q==0) {v/=q; odd=!odd;}
                if (odd) {++r.counters[INERT]; return true;}
            }
        }
        return false;
    }
};

L degree_limit(L m) {
    L lo=0,hi=L(1)<<26;
    while (lo+1<hi) {
        L mid=(lo+hi)/2;
        if (37*I(mid)*mid*mid<=I(1310)*1310*1310*m) lo=mid;
        else hi=mid;
    }
    return lo;
}

struct Search {
    int H,scale,types,filters;
    bool bound,improve;
    std::vector<Pattern> patterns;
    bool scan(const Pattern& pat,L m,L sigma,L Dmax,Result& r) const {
        const Form& f=pat.f;
        ++r.counters[SIGNS];
        L n=sigma*m-f.N;
        if ((filters&1) && pat.reject(n,r)) return false;
        I t=4*I(f.A)*n;
        if (t<0 && f.D<0) return false;
        L lo=0,c=f.h[2];
        if (t<0) lo=1+root((-t-1)/f.D);
        L last=f.D<0?root(t/(-f.D)):scale*(1+root(absolute(n)/(c*c)));
        if (bound) {
            L cap=root(3*I(dot(f.U,f.U))*Dmax*Dmax/dot(f.h,f.h));
            if (cap<last) {++r.counters[PRUNED]; last=cap;}
        }
        lo+=(f.y0-(lo&1)+2)%2;
        if (last<lo) return false;
        Mask fixed=~Mask(0);
        const Mask* ptr[14]={};
        if (filters&2) {
            fixed=tables[0].get(f.D,t)[lo&1];
            // A nonzero lower bound starts partway through the period.
            unsigned skip=static_cast<unsigned>((lo/2)%64);
            if (skip) fixed=(fixed>>skip)|(fixed<<(64-skip));
            if (!fixed) {++r.counters[MASKED]; return false;}
            for (int i=1;i<14;i++) ptr[i]=tables[i].get(f.D,t);
        }
        for (L start=lo;start<=last;start+=128) {
            L size=std::min(L(64),(last-start)/2+1);
            r.counters[YS]+=size;
            Mask bits=size==64?fixed:fixed&((Mask(1)<<size)-1);
            if (filters&2) {
#define INTERSECT(i) bits &= ptr[i][start%mods[i]]
                INTERSECT(1); INTERSECT(2); INTERSECT(3); INTERSECT(4);
                if (!bits) continue;
                INTERSECT(5); INTERSECT(6); INTERSECT(7); INTERSECT(8);
                if (!bits) continue;
                INTERSECT(9); INTERSECT(10); INTERSECT(11); INTERSECT(12); INTERSECT(13);
#undef INTERSECT
            }
            while (bits) {
                L y=start+2*__builtin_ctzll(bits);
                bits&=bits-1; ++r.counters[TESTED];
                I rad=I(f.D)*y*y+t;
                L rt=root(rad);
                if (I(rt)*rt!=rad) continue;
                ++r.counters[ROOTS];
                for (int sign:{1,-1}) {
                    if (!rt && sign<0) break;
                    I value=sign*I(rt)-I(f.B)*y;
                    if (value%(2*f.A)) continue;
                    L x=narrow(value/(2*f.A));
                    require(residue(x,2)==f.x0,"coset");
                    ++r.counters[EXACT];
                    for (int orientation:{1,-1}) {
                        Word w;
                        if (!f.reconstruct(orientation*x,orientation*y,sigma,w)) {
                            ++r.counters[COLLIDE]; continue;
                        }
                        if (bound && !sharp(m,w[7])) {++r.counters[OVER]; continue;}
                        ++r.counters[VALID];
                        verify(m,w);
                        if (!r.sign || w[7]<r.best[7] || (w[7]==r.best[7] && w<r.best)) {
                            r.best=w; r.h=f.h; r.sign=sigma;
                        }
                        if (!improve) return true;
                    }
                }
            }
        }
        return false;
    }
    Result run(L m) const {
        require(m>0 && m%2 && m<=400000000000000LL,"target range");
        Result r;
        L Dmax=bound?degree_limit(m):0;
        for (const Pattern& pat:patterns) {
            if (!(pat.type&types)) continue;
            ++r.counters[FORMS];
            if (!pat.f.A) {++r.counters[ZERO_A]; continue;}
            if (scan(pat,m,1,Dmax,r) || scan(pat,m,-1,Dmax,r)) break;
        }
        return r;
    }
};

int main(int argc,char** argv) try {
    require(argc==7,"bounded H scale type-mask filter-mask sharp|any first|best");
    auto start=std::chrono::steady_clock::now();
    Search s{std::stoi(argv[1]),std::stoi(argv[2]),std::stoi(argv[3]),std::stoi(argv[4]),
             std::string(argv[5])=="sharp",std::string(argv[6])=="best",{}};
    require(s.scale>=1 && s.scale<=128 && s.types>=1 && s.types<=7 &&
            s.filters>=0 && s.filters<=3 && (s.bound || std::string(argv[5])=="any") &&
            (s.improve || std::string(argv[6])=="first"),"settings");
    if (s.filters&2) for (int q:mods) tables.emplace_back(q);
    forms(s.H,[&](const Form& f){s.patterns.emplace_back(f); return false;});
    std::cerr<<s.patterns.size()<<" "<<std::chrono::duration<double>(
            std::chrono::steady_clock::now()-start).count()<<"\n";
    std::ios::sync_with_stdio(false); std::cin.tie(nullptr);
    L m;
    while (std::cin>>m) {
        auto r=s.run(m);
        std::cout<<m;
        for (L v:r.h) std::cout<<" "<<v;
        std::cout<<" "<<r.sign;
        for (L k:r.best) std::cout<<" "<<k;
        for (L v:r.counters) std::cout<<" "<<v;
        std::cout<<"\n";
    }
    require(std::cin.eof(),"input");
} catch (const std::exception& e) {std::cerr<<e.what()<<"\n"; return 1;}
