// Deliberately standalone. Read 9 little-endian uint32 per ID in arbitrary order.
// Optional file of strictly increasing requested IDs selects an output substream.
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
using Wide = __int128_t;
void check(bool pass) { if (!pass) throw std::runtime_error("invalid interval stream"); }

void moments(const uint32_t* positions,uint64_t center,Wide target) {
    Wide linear=0,square=0,cubic=0;
    int odd=0;
    int64_t last=-1;
    for (int i=0;i<8;i++) {
        int64_t x=center ? int64_t(center)-positions[7-i] : positions[i];
        check(x>last);
        last=x;
        int s=x%2?1:-1;
        odd+=x%2;
        Wide v=Wide(s)*x;
        linear+=v; square+=v*x; cubic+=v*x*x;
    }
    check(odd==4 && !linear && !square && cubic==6*target);
}
int main(int argc,char** argv) try {
    check(argc>=2 && argc<=4);
    int64_t limit=std::stoll(argv[1]);
    check(limit>=1 && limit<=100000000);
    size_t count=(limit+1)/2;
    std::vector<uint8_t> states(count);
    if (argc>=3) {
        std::ifstream ids(argv[2]);
        check(ids.good());
        int64_t x,prev=0;
        while (ids>>x) {
            check(x>prev && x<=limit && x%2);
            states[x/2]=2;
            prev=x;
        }
        check(ids.eof());
    }
    bool sharp=argc<4 || std::string(argv[3])=="sharp";
    check(sharp || std::string(argv[3])=="any");
    uint32_t sample=1;
    check(*reinterpret_cast<unsigned char*>(&sample)==1);
    uint32_t row[9];
    uint64_t maxpos=0,maxneg=0,equalities=0;
    for (size_t t=0;t<count;t++) {
        check(std::fread(row,sizeof(row),1,stdin)==1);
        uint32_t m=row[0];
        check(m<=limit && (m&1) && !(states[m/2]&1));
        uint64_t d=row[8],R=d+(d&1);
        check(R && (!sharp || Wide(37)*R*R*R<=Wide(m)*1310*1310*1310));
        equalities+=Wide(37)*R*R*R==Wide(m)*1310*1310*1310;
        moments(row+1,0,m);
        moments(row+1,R,-Wide(m));
        maxpos=std::max(maxpos,d);
        maxneg=std::max(maxneg,R-row[1]);
        if (states[m/2]&2) check(std::fwrite(row,sizeof(row),1,stdout)==1);
        states[m/2]|=1;
    }
    check(std::getc(stdin)==EOF && !std::ferror(stdin) && !std::fflush(stdout));
    for (auto s:states) check(s&1);
    std::cerr<<count<<" "<<maxpos<<" "<<maxneg<<" "<<equalities<<"\n";
} catch(const std::exception& e) {std::cerr<<e.what()<<"\n"; return 1;}
