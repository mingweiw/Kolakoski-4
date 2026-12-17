// g++ -std=c++17 -O3 -march=native alternating.cpp -o alternating
// ./alternating 20 7 > alternating.csv
//
// Integer numerators of R_2, R_4 and R_8. See mod8.md.
// For a fixed enclosing h-type, group cuts by their oriented k-type,
// parity and alternating digit sum modulo 8. The offsets of each
// k-tile all give the same contribution, hence the length factor.
#include "tile.hpp"
#include <algorithm>
#include <array>
#include <cstdio>
#include <string>
#include <vector>
#ifdef NDEBUG
#error Keep the checks enabled
#endif
using namespace kola;
using Word = std::vector<std::uint8_t>;

namespace {
Word expand(u32 key, int height) {
    Word word{std::uint8_t(key & 1)};
    for (int i=1; i<=height; ++i) {
        u32 color=(key>>i)&1;
        Word child;
        child.reserve(2*word.size());
        for (auto letter:word) {
            child.push_back(color);
            if (letter) child.push_back(color);
            color ^= 1;
        }
        word.swap(child);
    }
    return word;
}

struct Step {
    u32 next, length, alt;
};
using Bucket = std::array<int,8>;

struct Count {
    const int k;
    const u32 low;
    std::vector<Step> steps;
    std::vector<Bucket> cells;
    u64 n2=0,n4=0,n8=0,total=0;

    explicit Count(int k): k(k),low(1u<<k),steps(2*low),cells(4*low) {
        const Table t(k);
        for (u32 j=0; j<steps.size(); ++j) {
            auto a=t.lookup(j);
            auto w=expand(j,k);
            assert(a.length==w.size());
            int sum=0;
            for (unsigned i=0;i<w.size();++i) sum+=(1+w[i])*((i&1)?-1:1);
            steps[j]={a.next,a.length,u32(sum)&7};
        }
    }

    void read(const Word& upper,u32 phase) {
        u32 parity=0, residue=0;
        for (u32 letter:upper) {
            const u32 key=phase|letter;
            const auto a=steps[key];
            ++cells[2*key+parity][residue];
            residue=(residue+((parity!=0)?-a.alt:a.alt))&7u;
            parity ^= a.length&1u;
            phase=a.next;
        }
        for (unsigned j=0;j<cells.size();++j) {
            auto& t=cells[j];
            const u64 size=steps[j/2].length;
            int a=t[0]+t[4],b=t[1]+t[5],c=t[2]+t[6],d=t[3]+t[7];
            int all=a+b+c+d;
            if (!all) continue;
            n2+=size*std::abs(a+c-b-d);
            n4+=size*(std::abs(a-c)+std::abs(b-d));
            n8+=size*(std::abs(t[0]-t[4])+std::abs(t[1]-t[5])+
                      std::abs(t[2]-t[6])+std::abs(t[3]-t[7]));
            total+=size*all;
            t={};
        }
    }

    void run(int h) {
        const int r=h-k;
        // Complementing the last color permutes the oriented keys
        // and reflects all residues within a fixed parity.
        const u32 upper=(k ? 2u : 1u)<<r;
        for (u32 i=0;i<upper;++i) {
            auto word=expand(i,r);
            if (!k) read(word,0);
            else for (u32 p=0;p<low;p+=2) read(word,p);
        }
        assert(2*total==size_at(h));
        assert(n2<=total && n4<=total && n8<=total);
        std::printf("%d,%d,%lu,%lu,%lu,%lu\n",h,k,2*total,2*n2,2*n4,2*n8);
        std::fflush(stdout);
    }
};
}

int main(int argc,char** argv) {
    if (argc<3 || argc>4) return 2;
    const int last=std::stoi(argv[1]), maxk=std::stoi(argv[2]);
    const int first=argc==4 ? std::stoi(argv[3]) : 1;
    if (first<1 || last<first || last>24 || maxk<0 || maxk>12) return 2;
    std::puts("h,k,mass,mod2,mod4,mod8");
    for (int h=first;h<=last;++h)
        for (int k=0;k<=std::min(h,maxk);++k) Count(k).run(h);
}
