// Independent arithmetic audit of the local obstruction in Bo Chen #794.
// C++17. No inputs or external libraries. Checks stay on in release mode.
#include <algorithm>
#include <array>
#include <bitset>
#include <cstdint>
#include <iostream>
#include <map>
#include <queue>
#include <set>
#include <stdexcept>
#include <unordered_map>
#include <utility>
#include <vector>
using namespace std;
using Cube=uint64_t;
using Mask=uint32_t;
using RowMap=array<int,32>;
using Col=array<Mask,4>;
using Triple=array<Col,3>;
using Code=array<int,32>;
void require(bool test){ if(!test) throw runtime_error("check failed"); }
int weight(Mask x){return __builtin_popcount(x);}
int low(Mask x){require(x!=0);return __builtin_ctz(x);}
int value(int x,int i){return (x>>(2*i))&3;}
int dist(int x,int y){int z=x^y;return weight((z|(z>>1))&0x555);}
RowMap decode(Cube s){
    RowMap r{}; int k=0;
    for(int i=0;i<64;i++) if((s>>i)&1){require(k<32);r[k++]=i;}
    require(k==32);return r;
}
set<Cube> balanced(){
    // Enumerate all ordered layers, without symmetry reduction.
    vector<unsigned> layers;
    for(unsigned x=0;x<65536;x++){
        bool valid=true;
        for(int i=0;i<4;i++)if(weight(x&(15u<<(4*i)))!=2 ||
                                    weight(x&(0x1111u<<i))!=2)valid=false;
        if(valid)layers.push_back(x);
    }
    set<Cube> out;
    for(Cube a:layers) for(Cube b:layers) for(Cube c:layers){
        if((a&b&c) || (a|b|c)!=65535)continue;
        Cube d=(a^b^c); // parity zero at each cell
        require(binary_search(layers.begin(),layers.end(),d));
        out.insert(a|(b<<16)|(c<<32)|(d<<48));
    }
    cout<<"balanced layers "<<layers.size()<<" labelled arrays "<<out.size()<<endl;
    return out;
}
using Sub=array<int,64>;
set<RowMap> orbit(Cube seed,set<Cube>& todo){
    vector<Sub> gens(11);
    for(int i=0;i<64;i++){
        for(int j=0;j<3;j++) for(int a=0;a<3;a++){
            int x=value(i,j),y=x+(x==a)-(x==a+1);
            gens[3*j+a][i]=i^((x^y)<<(2*j));
        }
        for(int j=0;j<2;j++){
            int u=value(i,j)^value(i,j+1);
            gens[j+9][i]=i^(u<<(2*j))^(u<<(2*j+2));
        }
    }
    // BFS on labelled tables. Save the map on rows of a path to each.
    map<Cube,RowMap> path;
    queue<Cube> waiting;
    set<RowMap> aut;
    waiting.push(seed);path[seed]=decode(seed);
    while(!waiting.empty()){
        Cube u=waiting.front();waiting.pop();
        require(todo.erase(u)==1);
        for(auto &g:gens){
            RowMap v;Cube dest=0;
            for(int i=0;i<32;i++){v[i]=g[path[u][i]];dest|=Cube(1)<<v[i];}
            if(!path.count(dest)){
                path[dest]=v;waiting.push(dest);
            }else{
                // Two paths to the same cube give an explicit isometry of seed.
                array<int,64> inverse{};RowMap perm;
                for(int i=0;i<32;i++)inverse[path[dest][i]]=i;
                for(int i=0;i<32;i++)perm[i]=inverse[v[i]];
                aut.insert(perm);
            }
        }
    }
    return aut;
}
struct Completion{
    RowMap base;
    vector<Mask> all;
    Mask blocked[32]{};
    int counts[3][4]{};
    vector<vector<int>> friends;
    set<Triple> solutions;
    explicit Completion(Cube seed):base(decode(seed)){
        for(int i=0;i<32;i++)for(int j=0;j<32;j++)
            if(dist(base[i],base[j])<2)blocked[i]|=Mask(1)<<j;
        groups(0,0,0,0);
        sort(all.begin(),all.end());
        friends.resize(all.size());
        for(int i=0;i<(int)all.size();i++)for(int j=0;j<i;j++){
            Mask p=all[i]&all[j];
            if(weight(p)!=2)continue;
            int a=low(p),b=low(p&(p-1));
            if(dist(base[a],base[b])!=3)continue;
            friends[i].push_back(j);friends[j].push_back(i);
        }
        cout<<" groups "<<all.size()<<flush;
    }
    void groups(int start,int k,Mask mask,Mask forbid){
        if(k==8){all.push_back(mask);return;}
        for(int i=start;i<=32-(8-k);i++){
            Mask bit=Mask(1)<<i;
            if(forbid&bit)continue;
            bool ok=true;
            for(int s=0;s<3;s++)if(counts[s][value(base[i],s)]==2)ok=false;
            if(!ok)continue;
            for(int s=0;s<3;s++)counts[s][value(base[i],s)]++;
            groups(i+1,k+1,mask|bit,forbid|blocked[i]);
            for(int s=0;s<3;s++)counts[s][value(base[i],s)]--;
        }
    }
    static vector<int> common(const vector<int>& a,const vector<int>& b){
        vector<int> c;set_intersection(a.begin(),a.end(),b.begin(),b.end(),back_inserter(c));return c;
    }
    Triple curr{};
    using Lists=array<vector<int>,3>;
    void fill(int k,Mask covered,const Lists& opts){
        int j=k/3, col=k%3;
        if(k==12){
            Triple t=curr;
            for(auto& c:t)sort(c.begin(),c.end());
            sort(t.begin(),t.end());require(solutions.insert(t).second);return;
        }
        Mask first=Mask(1)<<low(~covered);
        for(int id:opts[col]){
            Mask cand=all[id];
            if(!(cand&first) || (cand&covered))continue;
            if(!j && col && cand<=curr[col-1][0])continue;
            int x=(col+1)%3,y=(col+2)%3;
            bool ok=true;
            for(int a=0;a<j+(x<col);a++)for(int b=0;b<j+(y<col);b++)
                if(weight(cand&curr[x][a]&curr[y][b])>=2)ok=false;
            if(!ok)continue;
            curr[col][j]=cand;
            Lists next;
            for(int q=0;q<3;q++){
                if(q==col){
                    for(int z:opts[q])if(!(all[z]&cand))next[q].push_back(z);
                }else next[q]=common(opts[q],friends[id]);
                if((int)next[q].size()<3-j+(q>col))ok=false;
            }
            if(!ok)continue;
            Mask other=0;for(int a=0;a<j+(x<col);a++)other|=curr[x][a];
            fill(k+1,other,next);
        }
    }
    void run(){
        Lists opts;for(auto& v:opts)for(int i=0;i<(int)all.size();i++)v.push_back(i);
        fill(0,0,opts);
    }
};
Triple act(Triple t,const RowMap& p){
    for(auto& c:t){
        for(auto& m:c){
            Mask dest=0;for(Mask a=m;a;a&=a-1)dest|=Mask(1)<<p[low(a)];
            m=dest;
        }
        sort(c.begin(),c.end());
    }
    sort(t.begin(),t.end());return t;
}
Code makecode(RowMap base,const Triple& t){
    Code C=base;
    for(int j=0;j<3;j++)for(int u=0;u<4;u++)
        for(Mask a=t[j][u];a;a&=a-1)C[low(a)]|=u<<(2*j+6);
    for(int x:C)for(int y:C)require(x==y||dist(x,y)>=4);
    for(int i=0;i<6;i++)for(int j=0;j<i;j++){
        int a[16]{};for(int x:C)++a[4*value(x,i)+value(x,j)];
        for(int n:a)require(n==2);
    }
    return C;
}
vector<Code> enumerate(){
    set<Cube> todo=balanced();
    int n=0,total=0;
    vector<Code> out;
    while(!todo.empty()){
        Cube seed=*todo.begin();auto aut=orbit(seed,todo);
        cout<<"seed "<<++n<<" "<<seed<<" maps "<<aut.size()<<flush;
        Completion gen(seed);gen.run();
        auto &pool=gen.solutions;total+=pool.size();int before=out.size();
        cout<<" completions "<<pool.size()<<flush;
        while(!pool.empty()){
            Triple rep=*pool.begin();
            out.push_back(makecode(gen.base,rep));
            queue<Triple> q;q.push(rep);pool.erase(rep);
            while(!q.empty()){
                auto x=q.front();q.pop();
                for(auto& g:aut){
                    Triple y=act(x,g);
                    if(pool.erase(y))q.push(y);
                }
            }
        }
        cout<<" reps "<<out.size()-before<<endl;
    }
    cout<<"total "<<total<<" representatives "<<out.size()<<endl;
    require(n==10 && total==19819 && out.size()==275);
    return out;
}
using Bits=bitset<4096>;
using Tasks=bitset<640>;
vector<int> buckets(int x){
    vector<int> v;v.reserve(20);
    for(int a=0;a<6;a++)for(int b=0;b<a;b++)for(int c=0;c<b;c++)
        v.push_back(64*int(v.size())+16*value(x,a)+4*value(x,b)+value(x,c));
    return v;
}
struct Sides{
    array<int,1280> index;
    Code C;
    vector<int> candidates;
    vector<vector<int>> cover;
    vector<Bits> conflict;
    array<vector<int>,640> rows;
    vector<vector<int>> all;
    vector<int> side;
    long long visits=0;
    Sides(const Code& c):C(c){
        index.fill(-1);
        int done=0;
        for(int x:C)for(int b:buckets(x)){require(index[b]==-1);index[b]=done++;}
        require(done==640);
        for(int x=0;x<4096;x++){
            bool ok=true;
            for(int a:C)if(dist(a,x)<3)ok=false;
            if(!ok)continue;
            int id=candidates.size();candidates.push_back(x);
            vector<int> hit;
            for(int b:buckets(x))if(index[b]>=0){
                hit.push_back(index[b]);rows[index[b]].push_back(id);
            }
            require(!hit.empty());
            cover.push_back(hit);
        }
        int n=candidates.size();
        conflict.resize(n);
        Bits allowed;
        for(int i=0;i<n;i++){
            allowed.set(i);
            for(int j=0;j<n;j++)if(dist(candidates[i],candidates[j])<3)conflict[i].set(j);
            for(int h:cover[i])for(int j:rows[h])conflict[i].set(j);
        }
        search(allowed,Tasks().set());
        for(auto& left:all)for(auto& right:all){
            bool near=false;
            for(int x:left)for(int y:right)if(dist(x,y)<=1)near=true;
            require(near);
        }
    }
    void search(const Bits& allowed,const Tasks& todo){
        ++visits;
        if(todo.none()){
            if(side.size()!=96)return;
            int check[1280]{};
            for(int x:C)for(int b:buckets(x))check[b]++;
            for(int x:side)for(int b:buckets(x))if(++check[b]>2)return;
            for(int n:check)require(n==2);
            all.push_back(side);return;
        }
        if(side.size()>=96)return;
        int best=-1,size=4097;
        for(int i=0;i<640;i++)if(todo[i]){
            int count=0;
            for(int j:rows[i])if(allowed[j] && ++count>=size)break;
            if(count<size){best=i;size=count;if(!count)return;}
        }
        require(best>=0);
        for(int j:rows[best])if(allowed[j]){
            Tasks next=todo;
            for(int i:cover[j]){require(next[i]);next.reset(i);}
            side.push_back(candidates[j]);search(allowed&~conflict[j],next);side.pop_back();
        }
    }
};
int main(){
    auto codes=enumerate();
    map<int,int> histogram;
    long long visits=0;
    for(auto& c:codes){
        Sides result(c);histogram[result.all.size()]++;visits+=result.visits;
    }
    cout<<"side search nodes "<<visits<<" histogram";
    for(auto [k,n]:histogram)cout<<" "<<k<<":"<<n;
    cout<<endl;
    require(histogram==map<int,int>{{0,90},{1,138},{2,24},{3,3},{4,8},{6,12}});
    cout<<"No compatible pair of sides."<<endl;
}
