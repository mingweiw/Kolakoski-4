#pragma once
// Consecutive paired checkpoints for sorted prefix-sum queries.
#include "sum_index.hpp"
#include <cstdio>
#include <string>

namespace kola {
struct Checkpoints {
    FILE* a=nullptr;
    FILE* b=nullptr;
    const int h=30;
    u64 point=0, base=0, image=0, phase=0, ordinal=0;
    u64 next=0, nx=0, ny=0, nv=0;
    u64 previous=0, result=0;
    const Decoder& decoder;
    Jump driver;
    Checkpoints(const Decoder& d, const char* f, const char* g):
            decoder(d),driver(d.d<16?11:17) {
        if (!f) {
            phase=(4ull<<h)-2;
            nx=~u64(0);
            return;
        }
        a=std::fopen(f,"r");
        b=std::fopen(g,"r");
        char line[150];
        for (auto file:{a,b}) {
            assert(file && std::fgets(line,sizeof(line),file));
            assert(std::string(line)=="height,ordinal,position,phase\n");
        }
        advance();
        assert(!nx && !ny && !next && nv==((4ull<<h)-2));
    }
    ~Checkpoints() {
        if (a) std::fclose(a);
        if (b) std::fclose(b);
    }
    void advance() {
        int m,n;
        u64 t,key;
        assert(std::fscanf(a,"%d,%lu,%lu,%lu",&m,&next,&nx,&key)==4);
        assert(std::fscanf(b,"%d,%lu,%lu,%lu",&n,&t,&ny,&nv)==4);
        assert(m==h && n==h+1 && next==t && key==(nv&((2ull<<h)-1)));
        assert(!(nv&1) && nv<(4ull<<h) && ((nv>>1)&1)==1-(next%2));
        assert((nv>>(h+1))==1-(nx%2) && nx<=ny && ny<=2*nx);
    }
    u64 sum(u64 x) {
        assert(previous<=x);
        if (previous==x) return result;
        while (x>=nx) {
            assert(a && ordinal<=next && base<=nx && image<=ny);
            point=ordinal=next; base=nx; image=ny; phase=nv;
            advance();
            assert(point<next && next-point<=32768 && nx>base && ny>image);
        }
        result=image;
        while (x>base) {
            assert(!a || ordinal<next);
            u64 k=phase|driver.get(ordinal);
            Part p=decoder.whole(h,k);
            if (x<base+p.length) {
                result=image+decoder.rank(h,k,x-base);
                break;
            }
            ++ordinal;
            base+=p.length;
            image+=p.sum;
            phase=p.next;
            result=image;
            assert((phase>>(h+1))==1-(base%2));
        }
        assert(result>x && result<=2*x && (!a || result<ny));
        previous=x;
        return result;
    }
};

} // namespace kola
