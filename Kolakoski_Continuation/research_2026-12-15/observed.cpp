// A second way to visit all paired keys. Keep a dictionary for just
// the low levels and share the common prefixes of the upper outputs.
// OMP_NUM_THREADS=1 ./observed all 2 31 24 > observed.csv
// OMP_NUM_THREADS=1 ./observed all 32 33 25 --nibbles > more.csv
// Use "-" instead of "all" for the fair statistics alone.
#include "packed.hpp"
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace {
using Wide = __uint128_t;
using Byte = unsigned char;

std::string decimal(Wide x) {
    std::string s;
    do {
        s.push_back(char('0'+x%10));
        x/=10;
    } while (x);
    std::reverse(s.begin(),s.end());
    return s;
}

struct Node {
    u32 parent=0, digit=0, child[2]={}, id=~0u;
};

// Every upper word is literal. All colors start with the lowest bits.
std::vector<Node> trie(int d) {
    std::vector<Node> nodes(1);
    for (u32 z=0;z<(2u<<d);++z) {
        std::vector<Byte> word{Byte(z&1)};
        for (int i=1;i<=d;++i) {
            Byte x=(z>>i)&1;
            std::vector<Byte> other;
            for (Byte a:word) {
                other.push_back(x);
                if (a) other.push_back(x);
                x^=1;
            }
            word.swap(other);
        }
        u32 k=0;
        for (Byte x:word) {
            if (!nodes[k].child[x]) {
                nodes[k].child[x]=nodes.size();
                nodes.push_back({k,x});
            }
            k=nodes[k].child[x];
        }
        assert(nodes[k].id==~0u);
        nodes[k].id=z;
    }
    return nodes;
}

constexpr u32 lanes=16;
struct Batch {
    u32 phase[lanes], length[lanes];
    int sum[lanes];
};

struct Counts {
    u64 tiles=0, mass=0, abs_sum=0, cnt2=0, paired=0;
    i64 net=0;
    Wide len2=0,mass2=0,c_energy=0;
    u64 total=0,abs_fair=0;
    Wide energy=0,canonical=0;
    u32 longest=0,peak=0,min2=~0u;
    std::vector<u64> squares;

    void add(u64 key,u32 length,int sign,u32 x,u32 y) {
        const u64 z=x+y, a=std::abs(sign), l=length, m=l*z;
        const u64 s=a*a;
        assert(a<=l && l>0 && (l-a)%2==0);
        tiles+=z;
        mass+=m;
        abs_sum+=z*a;
        net+=(i64(x)-y)*sign;
        cnt2+=z*z;
        paired+=m*z;
        len2+=Wide(m)*l;
        mass2+=Wide(m)*m;
        c_energy+=Wide(z)*s;
        total+=l;
        energy+=s;
        abs_fair+=a;
        canonical+=l*l;
        longest=std::max(longest,length);
        peak=std::max(peak,u32(a));
        if (key&1) min2=std::min(min2,length);
        if (squares.size()<=l) squares.resize(2*l);
        assert(squares[l]<=std::numeric_limits<u64>::max()-s);
        squares[l]+=s;
    }

    void print(int n) const {
        assert(2*total==size_at(n));
        Wide rounded=0;
        for (u32 l=1;l<=longest;++l)
            rounded+=((Wide(squares[l])<<30)+l-1)/l;
        std::cout<<n<<','<<tiles<<','<<mass<<','<<cnt2<<','<<decimal(len2)
                 <<','<<paired<<','<<decimal(mass2)<<','<<net<<','<<abs_sum
                 <<','<<decimal(c_energy)<<','<<decimal(canonical)<<','<<abs_fair
                 <<','<<decimal(energy)<<','<<peak<<','<<decimal(rounded)<<','
                 <<min2<<','<<longest<<std::endl;
    }
};

void read_stripe(std::ifstream& in,std::vector<Byte>& dest,bool nibbles) {
    if (!nibbles) {
        in.read(reinterpret_cast<char*>(dest.data()),dest.size());
        return;
    }
    assert(dest.size()%2==0);
    in.read(reinterpret_cast<char*>(dest.data()),dest.size()/2);
    for (size_t i=dest.size()/2;i--;) {
        const Byte byte=dest[i];
        dest[2*i]=byte&15;
        dest[2*i+1]=byte>>4;
    }
}

void scan(const Packed& t,const std::string& stem,int n,bool nibbles) {
    const u64 half=u64(1)<<n;
    const int d=n-t.h;
    const u32 groups=2u<<d;
    const bool observed=stem!="-";
    const u32 rows=1u<<(t.h-1);
    const u32 batch=std::min(rows,lanes);
    const u32 stripe=std::min(rows,(1u<<18)/groups);
    const auto nodes=trie(d);
    std::vector<Batch> path(nodes.size());
    std::vector<Byte> x(stripe*groups),y(stripe*groups);
    std::ifstream a,b;
    u64 last=0,tail=0;
    if (observed) {
        a.exceptions(std::ios::failbit|std::ios::badbit);
        b.exceptions(std::ios::failbit|std::ios::badbit);
        const auto name=stem+std::to_string(n)+(nibbles?".nib":"");
        a.open(name,std::ios::binary);
        b.open(name,std::ios::binary);
        int level;
        a>>level>>last>>tail;
        const auto nl=a.get();
        assert(level==n && nl=='\n' && last<2*half && tail<size_at(n));
        b.seekg(a.tellg()+std::streamoff(nibbles?half/2:half));
    }
    Counts counts;
    for (u32 r=0;r<rows;r+=stripe) {
        if (observed) {
            read_stripe(a,x,nibbles);
            read_stripe(b,y,nibbles);
        }
        for (u32 s=0;s<stripe;s+=batch) {
            for (u32 j=0;j<batch;++j) path[0].phase[j]=(r+s+j)<<1;
            for (u32 k=1;k<nodes.size();++k) {
                const Node& node=nodes[k];
                const Batch& from=path[node.parent];
                Batch& to=path[k];
                for (u32 j=0;j<batch;++j) {
                    auto item=t.get(from.phase[j]|node.digit);
                    to.phase[j]=item.next;
                    to.length[j]=from.length[j]+item.length;
                    to.sum[j]=from.sum[j]+item.sum;
                }
                if (node.id==~0u) continue;
                for (u32 j=0;j<batch;++j) {
                    const u32 idx=(s+j)*groups+node.id;
                    const u64 key=u64(r)*groups+idx;
                    if (key==(last&(half-1))) assert(tail<to.length[j]);
                    counts.add(key,to.length[j],to.sum[j],x[idx],y[idx]);
                }
            }
        }
    }
    if (observed) {
        assert(b.peek()==EOF);
        assert(counts.mass+tail==size_at(n));
    }
    counts.print(n);
}
}

int main(int argc,char** argv) {
    if (argc!=5 && !(argc==6 && std::string(argv[5])=="--nibbles")) return 2;
    const int lo=std::stoi(argv[2]),hi=std::stoi(argv[3]),cut=std::stoi(argv[4]);
    if (lo<1 || hi<lo || hi>34 || cut<1 || cut>30 || hi>cut+9) return 2;
    std::cout<<"N,tiles,mass,count_squares,length_squares,paired_collisions,"
                "mass_squares,net,absolute,observed_energy,canonical_squares,"
                "fair_absolute,fair_energy,peak,rounded,minimum_seed2,maximum_length"<<std::endl;
    Packed t;
    for (int n=lo;n<=hi;++n) {
        while (t.h<std::min(cut,n)) t.grow();
        scan(t,argv[1],n,argc==6);
    }
}
