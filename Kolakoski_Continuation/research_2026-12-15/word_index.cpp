// Random access in W and K. Only the small, single-height release index is
// required. See word_index.md. Use e.g. build/word_index digits 9377242 12
// or: printf 'sum 123\ndigits 123 4\n' | build/word_index --k batch
#include "directory.hpp"

using namespace kola;
using namespace kola::directory;

namespace {
void serve(Index& index,const std::string& op,u64 x,u64 n,bool k) {
    if (op=="bounds") {
        std::cout<<"digits "<<index.cap+k<<"\nsum "<<index.rank_end+k<<"\n";
    } else if (op=="directory") {
        std::cout<<"KOLWDRV1";
        for (auto& e:index.small) for (u64 z:{e.x,e.phase,e.image})
            for (int i=0;i<8;++i) std::cout.put(char((z>>(8*i))&255));
    } else if (op=="sum") {
        std::cout<<(k && x ? index.sum(x-1)+1 : index.sum(x))<<"\n";
    } else if (op=="cut" && !k) {
        if (x>index.top) throw std::out_of_range("ordinal exceeds index");
        std::cout<<index.cut(x)<<"\n";
    } else if (op=="image") {
        if(n>u64(index.h) || x>index.top+k)
            throw std::out_of_range("image needs an indexed ordinal and supported height");
        if(k && !x) std::cout<<"0 0\n";
        else {
            auto c=index.image(x-k,int(n));
            std::cout<<c.x+k<<' '<<c.phase<<"\n";
        }
    } else if (op=="digits") {
        if (n>(1ull<<24)) throw std::out_of_range("split requests above 16777216 digits");
        std::string result;
        if (k && !x && n) result="1"+index.digits(0,n-1);
        else result=index.digits(x-(k&&x),n);
        std::cout<<result<<"\n";
    } else throw std::invalid_argument("unknown operation");
}
}
int main(int argc,char** argv) try {
    bool k=false;
    int depth=21;
    std::string file="data/word_index.bin";
    int p=1;
    while (p<argc) {
        std::string arg=argv[p];
        if (arg=="--k") {k=true;++p;}
        else if (arg=="--depth" && p+1<argc) {
            depth=std::stoi(argv[p+1]);
            if (depth<1 || depth>26) throw std::out_of_range("bad table depth");
            p+=2;
        } else if (arg=="--data" && p+1<argc) {
            file=argv[p+1];p+=2;
        } else break;
    }
    if (p==argc) {
        std::cerr<<"word_index [--k] [--data FILE] [--depth D] "
                 <<"bounds | sum N | digits START COUNT | cut T | image T HEIGHT | batch\n";
        return 2;
    }
    std::string op=argv[p++];
    Index index(file,depth);
    if (op=="batch" && p==argc) {
        while (std::cin>>op) {
            if (op=="directory") throw std::invalid_argument("directory is a single operation");
            std::string x,n;
            if (op!="bounds" && !(std::cin>>x))
                throw std::invalid_argument("missing position");
            if ((op=="digits" || op=="image") && !(std::cin>>n))
                throw std::invalid_argument("missing length");
            serve(index,op,x.empty()?0:number(x),n.empty()?0:number(n),k);
            std::cout.flush();
        }
        return 0;
    }
    const int need=(op=="digits" || op=="image"?2:op=="bounds" || op=="directory"?0:1);
    if (argc-p!=need) throw std::invalid_argument("incorrect argument count");
    serve(index,op,need?number(argv[p]):0,need==2?number(argv[p+1]):0,k);
    return 0;
} catch (const std::exception& e) {
    std::cerr<<"word_index: "<<e.what()<<"\n";
    return 1;
}
