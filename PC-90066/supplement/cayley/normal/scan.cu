#include <cuda_runtime.h>
#include <cstdio>
#include <vector>
#include <iostream>
#include <algorithm>
#include <string>
#include <cmath>
#include <cstdlib>
#include <chrono>
using namespace std;
using ll=long long; using ul=unsigned long long;
#define ck(c) do{auto rc=(c); if(rc!=cudaSuccess){cerr<<__LINE__<<" "<<cudaGetErrorString(rc)<<endl; exit(2);}}while(0)
const int R=18;
struct Table {int n,r,f[R],a[R*R];};
struct Stat {ul high, low; unsigned solv, psd, failed, tried, wide;};
__device__ __forceinline__ double lower(ll x){return __ll2double_rd(x);}
__device__ __forceinline__ double upper(ll x){return __ll2double_ru(x);}
__device__ __forceinline__ ul bits(double x){return (ul)__double_as_longlong(x);}
// 0 singular, 1 positive semidefinite, 2 indefinite, 3 refused (overflow or inconsistency).
template<class I, class J> __device__ __noinline__ int eval(const Table& t,int mask,int rows,int k,ul& hi,ul& lo){
 int col[R]; I v[R],B[R*R],d=1;
 for(int i=0,s=mask;s;s&=s-1) col[i++]=__ffs(s);
 for(int i=0,s=rows;s;s&=s-1){
   int p=(__ffs(s)-1)*R;
   for(int j=0;j<k;j++)B[i*R+j]=t.a[p+col[j]];
   B[i*R+k]=-1;i++;
 }
 // Small path uses 31-bit magnitudes. Wide path uses 60-bit magnitudes.
 // Products and differences fit the next wider signed type. A pivot swap only affects trailing columns.
 const ll bound=sizeof(I)==4 ? 2147483647LL : (1LL<<60);
 for(int i=0;i<k;i++){
   int h=i;
   while(h<k && B[h*R+i]==0)h++;
   if(h==k)return 0;
   if(h!=i)for(int j=i;j<=k;j++){
       I a=B[h*R+j];B[h*R+j]=B[i*R+j];B[i*R+j]=a;
   }
   I p=B[i*R+i];
   for(int a=i+1;a<k;a++){
     I w=B[a*R+i];
     for(int j=i+1;j<=k;j++){
       J num=(J)p*B[a*R+j]-(J)w*B[i*R+j];
       J l=num/d;
       if(l*d!=num || l>bound || l< -bound)return 3;
       B[a*R+j]=(I)l;
     }
   }
   d=p;
 }
 if(d<0)d=-d;
 for(int i=k-1;i>=0;i--){
   J x=(J)B[i*R+k]*d;
   for(int j=i+1;j<k;j++){
     if(sizeof(I)==4 && (x>(1LL<<62)||x< -(1LL<<62)))return 3;
     x-=(J)B[i*R+j]*v[j];
   }
   I p=B[i*R+i];J z=x/p;
   if(z>bound||z< -bound||z*p!=x)return 3;
   v[i]=I(z);
 }
 bool psd=true;ll lambda[R]; __int128 trace=0;
 for(int i=0;i<t.r;i++){
   __int128 value=d;
   for(int a=0;a<k;a++)value+=(__int128)v[a]*t.a[i*R+col[a]];
   if(value>(1LL<<62)||value< -(1LL<<62))return 3;
   if((rows>>i&1)&&value!=0)return 3;
   lambda[i]=value;trace+=value*t.f[i];psd=psd&&value>=0;
 }
 if(trace!=(__int128)t.n*d)return 3;
 if(psd){
   // Use each nonnegative vector as a primal point of the complementary edge mask.
   ul q=bits(__ddiv_ru(upper(lambda[0]),lower(d)));hi=max(hi,q);return 1;
 }
 double L=0;
 for(int i=0;i<t.r;i++){
   ll z=lambda[i]; if(z<0)z=-z;
   L=__dadd_rd(L,__dmul_rd((double)t.f[i],__dsqrt_rd(lower(z))));
 }
 ul l=bits(__ddiv_rd(__dmul_rd(L,L),__dmul_ru(upper(d),(double)t.n)));lo=min(lo,l);return 2;
}
__global__ void scan(Table t, const int *mask,const int *rows,int size,int k,Stat *stats){
 int m=mask[blockIdx.x]; Stat *st=stats+m;
 unsigned n=0,s=0,p=0,e=0,w=0;ul hi=0,lo=bits(1e100);
 for(int i=threadIdx.x;i<size;i+=blockDim.x){
  int status=eval<int,ll>(t,m,rows[i],k,hi,lo);
  if(status==3){w++;status=eval<ll,__int128>(t,m,rows[i],k,hi,lo);}
  n++;s+=(status==1||status==2);p+=status==1;e+=status==3;
 }
 atomicAdd(&st->wide,w);atomicAdd(&st->tried,n);atomicAdd(&st->solv,s);atomicAdd(&st->psd,p);atomicAdd(&st->failed,e);
 atomicMax(&st->high,hi);atomicMin(&st->low,lo);
}
double value(ul x){double d;memcpy(&d,&x,sizeof x);return d;}
int main(int argc,char**argv){
 if(argc!=6)return 2;
 int gpu=atoi(argv[1]),worker=atoi(argv[2]),workers=atoi(argv[3]),rmin=atoi(argv[4]),rmax=atoi(argv[5]);
 ck(cudaSetDevice(gpu)); cudaDeviceProp prop; ck(cudaGetDeviceProperties(&prop,gpu));
 cerr<<"device "<<gpu<<" "<<prop.name<<endl;
 Stat*o;int *m,*b;ck(cudaMalloc(&o,sizeof(Stat)*131072));ck(cudaMalloc(&m,sizeof(int)*65536));ck(cudaMalloc(&b,sizeof(int)*65536));
 string name;Table t={};int id=0,seq=0;
 auto start=chrono::steady_clock::now();
 while(cin>>name>>t.n>>t.r){
  int r=t.r;if(r<2||r>18||t.n>112)return 4;
  for(int i=0;i<r;i++)cin>>t.f[i];
  for(int i=0;i<r;i++)for(int j=0;j<r;j++){cin>>t.a[i*R+j];if(abs(t.a[i*R+j])>112)return 4;}
  if(!cin)return 4;
  if(id++ && (r<rmin||r>rmax||seq++%workers!=worker))continue;
  int M=1<<(r-1);
  vector<Stat> st(M);for(auto &x:st)x.low=0xffffffffffffffffULL;
  ck(cudaMemcpy(o,st.data(),M*sizeof(Stat),cudaMemcpyHostToDevice));
  for(int k=0;k<r;k++){
   vector<int> masks,rows;
   for(int i=0;i<2*M;i++)if(__builtin_popcount(i)==k){rows.push_back(i);if(i<M)masks.push_back(i);}
   ck(cudaMemcpy(m,masks.data(),masks.size()*sizeof(int),cudaMemcpyHostToDevice));
   ck(cudaMemcpy(b,rows.data(),rows.size()*sizeof(int),cudaMemcpyHostToDevice));
   scan<<<masks.size(),128>>>(t,m,b,rows.size(),k,o);ck(cudaGetLastError());
  }
  ck(cudaMemcpy(st.data(),o,M*sizeof(Stat),cudaMemcpyDeviceToHost));
  ul tries=0,solved=0,pos=0,fail=0,wide=0;int hits=0;double gap=1e100;int arg=-1;
  for(int i=0;i<M;i++){
   const auto z=st[i];const auto y=st[M-1-i];
   wide+=z.wide;tries+=z.tried;solved+=z.solv;pos+=z.psd;fail+=z.failed;
   double threshold=value(y.high),price=value(z.low);
   if(z.failed||y.failed||threshold<1||!(price>threshold)){
      if(hits++<8)cerr<<"FLAG "<<name<<" mask "<<i<<" failed "<<z.failed<<"/"<<y.failed<<" low "<<price<<" high "<<threshold<<endl;
   }
   if(price-threshold<gap){gap=price-threshold;arg=i;}
  }
  cout.precision(16);
  cout<<name<<" "<<t.n<<" "<<r<<" "<<M<<" "<<tries<<" "<<solved<<" "<<pos<<" "<<fail<<" "<<hits<<" "<<gap<<" "<<arg<<" "<<wide<<endl;
  if(name=="Control" && !(hits==1 && arg==1 && gap<0 && fail==0))return 5;
 }
 cerr<<"seconds "<<chrono::duration<double>(chrono::steady_clock::now()-start).count()<<endl;
}
