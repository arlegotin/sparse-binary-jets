// Standalone exhaustion. Both signs of each product and all ties are implicit.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

int main(int argc,char** argv) {
    // At D=1309 each norm is < 2^23, each product < 2^32.
    std::vector<uint64_t> rows;
    if (argc!=1 && argc!=3) return 2;
    uint64_t cap=argc==1?1309:std::stoull(argv[2]);
    uint64_t m=argc==1?37:std::stoull(argv[1]);
    if (cap>1309 || m>4000000000ULL || !(m%2)) return 2;
    rows.reserve(11601851);
    for (uint64_t b=3;2*b<cap;b+=2)
        for (uint64_t c=b+2;b+c<=cap;c+=2)
            for (uint64_t a=1;a<b;a+=2)
                rows.push_back(((a*a+b*b+c*c)<<32) | (a*b*c));
    std::sort(rows.begin(),rows.end());
    uint64_t differences=0,sums=0,norms=0;
    for (size_t i=0;i<rows.size();) {
        size_t end=i+1;
        while (end<rows.size() && rows[end]>>32==rows[i]>>32) ++end;
        ++norms;
        for (size_t j=i;j<end;++j) {
            const uint64_t p=uint32_t(rows[j]);
            for (size_t k=j;k<end;++k) {
                uint64_t q=uint32_t(rows[k]);
                if (q-p>2*m) break;
                differences+=q-p==2*m;
                sums+=q+p==2*m;
            }
        }
        i=end;
    }
    std::cout<<rows.size()<<" "<<norms<<" "<<differences<<" "<<sums<<"\n";
    if ((argc==1 && rows.size()!=11601851) || sums || differences) return 1;
}
