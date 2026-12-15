// Independent CPU affine-screen verification. Run with high/high.txt on stdin.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>
using namespace std;
using u64=uint64_t;
using i128=__int128;
static uint64_t mask_at(uint64_t z){
    z^=z>>30; z*=0xbf58476d1ce4e5b9ull;
    z^=z>>27; z*=0x94d049bb133111ebull;
    return z^(z>>31);
}
int main(){
    ios::sync_with_stdio(false);
    string name;
    int n,r;
    uint64_t root[128], cnt=0, tested=0;
    for(int i=0;i<128;++i){
        u64 s=10000000000ull*i, a=sqrt((long double)s);
        assert(a*a<=s&&(a+1)*(a+1)>s);
        root[i]=a;
    }
    int idx=-1;
    while(cin>>name>>n>>r){
        ++idx;
        int f[64]={},A[64][64]={};
        for(int i=0;i<r;i++)cin>>f[i];
        for(int i=0;i<r;i++)for(int j=0;j<r;j++)cin>>A[j][i];
        if(r>24&&r<=32)continue;
        u64 size=1ull<<(r>32?22:r-1);
        // Eight-bit subsets of columns, row vector at a time.
        int sub[8][256][64]={};
        for(int j=1;j<r;j++){
            int h=(j-1)/8, bit=1<<((j-1)%8);
            for(int k=0;k<256;++k)if(k&bit)
                for(int i=0;i<r;++i)sub[h][k][i]+=A[j][i];
        }
        for(u64 v=0;v<size;++v){
            u64 m=r>32?mask_at((u64(idx)<<32)|v)&((1ull<<(r-1))-1):v;
            int x[64]={};
            for(int j=0;j*8<r-1;++j){
                const int *p=sub[j][(m>>(8*j))&255];
                for(int i=0;i<r;i++)x[i]+=p[i];
            }
            int least=*min_element(x,x+r), k=x[0];
            if(least>=-1)continue;
            // Evaluate all distinct nonzero adjacency eigenvalues passing Holder.
            int seen=0;
            for(int i=0;i<r;i++){
                int s=x[i];
                if(!s||s*s>=-least) continue;
                assert(abs(s)<=7);
                int bit=1<<(s+7);
                if(seen&bit)continue;
                seen|=bit;
                uint64_t a=0;
                for(int j=0;j<r;j++)a+=f[j]*root[abs(s-x[j])];
                if(i128(a)*a*(k-least)<i128(n)*n*(-least)*abs(s)*10000000000ll){
                    cout<<name<<" "<<m<<" "<<s<<" "<<a<<"\n";++cnt;
                }
            }
        }
        tested+=size;
    }
    cerr<<tested<<" mask trials including one control table, "<<cnt<<" hits\n";
}
