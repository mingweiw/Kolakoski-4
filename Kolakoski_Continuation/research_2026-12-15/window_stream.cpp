// Reconstruct an interval from a high-level raw cut, or a padded word
// from a gap with prescribed entering colors. Output ASCII digits, no LF.
// ./window_stream cut h ordinal position phase from to
// ./window_stream gap h phase
// Phases use bit 1 for the first orientation, as in first_after.cpp.
#include "reference.hpp"
#include <algorithm>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <vector>

#ifdef NDEBUG
#error Keep assertions enabled for the window comparison.
#endif

namespace {
using namespace reference;
using Digits=std::vector<unsigned char>;

// Bit j+1 is the input color at step j. Update it for the next piece.
// Work in individual raw digits, allowing this to check the table too.
void literal(Digits& a, Digits& tmp, int first, int limit, u64& phase) {
    for (int i=first;i<limit;++i) {
        int color=1+((phase>>(i+1))&1);
        phase^=u64(a.size()&1)<<(i+1);
        tmp.resize(2*a.size());
        size_t j=0;
        for (int x:a) {
            tmp[j]=tmp[j+1]=color;
            j+=x;
            color=3-color;
        }
        tmp.resize(j);
        tmp.swap(a);
    }
}

void write(const Digits& a, size_t from, size_t to) {
    assert(from<=to && to<=a.size());
    unsigned char block[32768];
    while (from<to) {
        size_t n=std::min(to-from,sizeof(block));
        for (size_t i=0;i<n;++i) block[i]='0'+a[from+i];
        if (std::fwrite(block,1,n,stdout)!=n) throw std::runtime_error("write failed");
        from+=n;
    }
}

// Generate the driver from the defining recursion in a row 16 levels
// higher. Skip complete tiles until one contains the requested index.
struct Driver {
    Blocks t{16};
    Digits row{2,2}, buf, tmp;
    u64 p=0,run=1,at=0;
    u32 state=65535;
    explicit Driver(u64 target) {
        for (;;) {
            int a=letter();
            Part b=t.get(a,state);
            if (p+b.size>target) {
                supply(a,b);
                at=target-p;
                return;
            }
            p+=b.size;
            state=b.state;
        }
    }
    u64 next=0;
    int letter() {
        while (next>=row.size()) {
            int n=row[run];
            row.insert(row.end(),n,2-(run&1));
            ++run;
        }
        return row[next++];
    }
    static u32 reverse(u64 phase) {
        u32 s=0;
        for (int i=1;i<=16;++i) s=2*s+((phase>>i)&1);
        return s;
    }
    void supply(int seed, Part b) {
        u64 phase=0;
        for (int i=0;i<16;++i) phase|=u64((state>>(15-i))&1)<<(i+1);
        buf.assign(1,seed);
        literal(buf,tmp,0,16,phase);
        assert(reverse(phase)==b.state && b.size==buf.size());
        state=b.state;
        at=0;
    }
    int read() {
        if (at==buf.size()) {
            int a=letter();
            supply(a,t.get(a,state));
        }
        return buf[at++];
    }
};

void cut(int h,u64 i,u64 pos,u64 phase,u64 from,u64 to) {
    assert(h>=16 && h<=34 && !(phase&1) && phase<(u64(2)<<h));
    assert(pos<=from && from<to && i<(u64(1)<<39));
    Driver driver(i);
    Digits a,tmp;
    u64 emitted=0;
    while (pos<to) {
        a.assign(1,driver.read());
        literal(a,tmp,0,h-16,phase);
        u32 x=Driver::reverse(phase>>(h-16));
        u64 length=0;
        for (int letter:a) {
            Part p=driver.t.get(letter,x);
            x=p.state;
            length+=p.size;
        }
        if (pos+length>from) {
            literal(a,tmp,h-16,h,phase);
            assert(a.size()==length && Driver::reverse(phase>>(h-16))==x);
            const u64 l=std::max(pos,from)-pos, r=std::min(pos+length,to)-pos;
            write(a,l,r);
            emitted+=r-l;
        } else {
            phase&=(u64(2)<<(h-16))-1;
            for (int j=0;j<16;++j) phase|=u64((x>>(15-j))&1)<<(h-15+j);
        }
        pos+=length;
        ++i;
    }
    assert(emitted==to-from);
}

// A moving internal cut splits the previous word into a left and a
// right part. Choose the color at that cut, then add the two flanks.
void gap(int h,u64 phase) {
    assert(h>=1 && h<=49 && !(phase&1) && phase<(u64(2)<<h));
    Digits a;
    size_t left=0;
    for (int i=1;i<=h;++i) {
        int c=1+(((phase>>i)&1)^(left&1));
        u64 length=2;
        for (int x:a) length+=x;
        Digits b(length);
        b[0]=3-c;
        size_t j=1, next_left=1;
        for (size_t k=0;k<a.size();++k) {
            b[j]=b[j+1]=c;
            j+=a[k];
            if (k+1==left) next_left=j;
            c=3-c;
        }
        assert(j+1==length);
        b[j]=c;
        left=next_left;
        a.swap(b);
    }
    std::fprintf(stderr,"%zu %zu\n",left,a.size()-left);
    write(a,0,a.size());
}
}

int main(int argc, char** argv) {
    if (argc==4 && std::string(argv[1])=="gap")
        gap(std::stoi(argv[2]),std::stoull(argv[3]));
    else if (argc==8 && std::string(argv[1])=="cut")
        cut(std::stoi(argv[2]),std::stoull(argv[3]),std::stoull(argv[4]),
            std::stoull(argv[5]),std::stoull(argv[6]),std::stoull(argv[7]));
    else return 2;
    return std::fflush(stdout)?1:0;
}
