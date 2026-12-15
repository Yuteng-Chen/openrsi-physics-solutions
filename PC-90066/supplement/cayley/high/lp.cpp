// Try to certify each coarse-screen hit by an integral theta dual vector.
// Approximate simplex proposes coordinates. Only the integer recheck rejects a hit.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstring>
#include <iostream>
#include <fstream>
#include <string>
#include <map>
using namespace std;
using ll=long long;using ull=unsigned long long;using wide=__int128;
struct Table{int r,n,f[64],P[64][64];};
map<string,Table> tables;
const ll Q=100000, H=1000000;
ll roots[128];
double D[64][193];
bool resolve(const Table &T,ull mask,int s,ll score,double& price,double& upper){
  int r=T.r,n=T.n,k=0,col[64],id[64];
  assert(mask<(1ULL<<(r-1))&&s&&abs(s)<=7);
  for(int j=1;j<r;j++)if((mask>>(j-1))&1)col[k++]=j;
  ll chk=0;
  for(int i=0;i<r;i++){
    int z=s;
    for(int j=0;j<k;j++)z-=T.P[i][col[j]];
    assert(abs(z)<128);chk+=roots[abs(z)]*T.f[i];
  }
  assert(chk==score);
  price=double(chk)*chk/(double(Q)*Q*n*abs(s));upper=n;
  int w=2*k+r-1;
  for(int i=0;i<r;i++){
    for(int j=0;j<k;j++){
      double a=T.P[i][col[j]];
      D[i][j]=i?-a:a;D[i][k+j]=-D[i][j];
    }
    fill(D[i]+2*k,D[i]+w+1,0.);
    if(i){D[i][id[i]=2*k+i-1]=1;D[i][w]=1;}
  }
  for(int it=0;it<240;it++){
    int b=-1;
    for(int j=0;j<w;j++)if(D[0][j]>1e-8 && (b<0||D[0][j]>D[0][b]))b=j;
    if(b<0)break;
    int a=-1;
    for(int i=1;i<r;i++)if(D[i][b]>1e-8&&(a<0||D[i][w]*D[a][b]<D[a][w]*D[i][b]-1e-9))a=i;
    if(a<0)break;
    double pivot=D[a][b];
    for(int j=0;j<=w;j++)D[a][j]/=pivot;
    for(int i=0;i<r;i++)if(i!=a){
      double z=D[i][b];if(z==0)continue;
      for(int j=0;j<=w;j++)D[i][j]-=z*D[a][j];
      D[i][b]=0;
    }
    id[a]=b;
    if(n>price*(1-D[0][w])+1e-5)continue;
    ll h[64]={};
    for(int i=1;i<r;i++)if(id[i]<2*k){
      if(!(abs(D[i][w])<=1024))return false;
      h[id[i]%k]+=(id[i]<k?1:-1)*llround(D[i][w]*H);
    }
    ll K=0,M=0;
    for(int i=0;i<r;i++){
      ll z=0;
      for(int j=0;j<k;j++)z+=h[j]*T.P[i][col[j]];
      if(i)M=max(M,-z);else K=z;
    }
    if(M>0&&K>0){
      upper=min(upper,double(n)*M/(K+M));
      if(wide(n)*n*M*abs(s)*Q*Q<=wide(chk)*chk*(K+M))return true;
    }
  }
  upper=min(upper,n/(1-D[0][w]));return false;
}
int main(){
  ifstream in("high.txt");string name;
  while(in>>name){
    auto &t=tables[name];in>>t.n>>t.r;
    for(int i=0;i<t.r;i++)in>>t.f[i];
    for(int i=0;i<t.r;i++)for(int j=0;j<t.r;j++)in>>t.P[i][j];
  }
  for(ll i=0;i<128;i++){
    ll a=ll(sqrt(double(i*Q*Q)));assert(a*a<=i*Q*Q&&(a+1)*(a+1)>i*Q*Q);roots[i]=a;
  }
  ull mask;int s;ll score;
  ll cnt=0,fail=0,ctrl=0,positive=0;
  cout.precision(15);
  while(cin>>name>>mask>>s>>score){
    double price,upper;
    bool proven=resolve(tables.at(name),mask,s,score,price,upper);
    if(name=="Control"){assert(!proven&&mask==1&&s==2&&abs(upper-28)<1e-7);ctrl++;continue;}
    cnt++;positive+=(s>0);
    if(!proven){fail++;cout<<name<<" "<<mask<<" "<<s<<" "<<score<<" "<<price<<" "<<upper<<"\n";}
  }
  assert(cin.eof());cerr<<cnt<<" checked "<<fail<<" unresolved "<<ctrl<<" controls "<<positive<<" positive shifts\n";
}
