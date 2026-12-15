#include <cuda_runtime.h>
#include <iostream>
#include <vector>
#include <algorithm>
#include <cmath>
#include <string>
#include <cstdint>
#include <chrono>
using namespace std;
using ll=long long;
using ull=unsigned long long;
#define ck(c) do{auto a_=(c);if(a_!=cudaSuccess){cerr<<__LINE__<<" "<<cudaGetErrorString(a_)<<endl;exit(3);}}while(0)
const int Q=100000, W=65536, LIMIT=300000;
__constant__ int roots[128], mult[64];
struct Hit{ull mask;int s,score;};
__device__ ull mix(ull z){
  z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;
  z=(z^(z>>27))*0x94d049bb133111ebULL;
  return z^(z>>31);
}
template<int R> __global__ void check(const signed char *L,int r,int n,ull size,ull seed,ull *cnt,Hit *rec){
  __shared__ int root[128];if(threadIdx.x<128)root[threadIdx.x]=roots[threadIdx.x];
  __syncthreads();
  ull visited=0;
  for(ull x=blockIdx.x*blockDim.x+threadIdx.x;x<size;x+=gridDim.x*blockDim.x){
    visited++;
    ull m=x;
    if(R>32){
      m=mix(seed+x)&((1ULL<<(r-1))-1);
    }
    int y[R],mn=0;
    unsigned pos=0;
    #pragma unroll
    for(int i=0;i<R;i++){
      int v=0;
      #pragma unroll
      for(int j=0;j<R/16;j++)v+=L[((j*64+i)*W)+((m>>(16*j))&65535)];
      y[i]=v;mn=min(mn,v);
      if(v>=-7&&v<=7)pos|=1u<<(v+7);
    }
    int k=y[0],t=-mn;
    for(int a=1;a<=7&&a*a<t;a++){
      #pragma unroll
      for(int side=0;side<2;side++){
        int s=side?-a:a;
        if(!(pos&(1u<<(s+7)))||s>=k)continue;
        int sum=0;
        #pragma unroll
        for(int j=0;j<R;j++)sum+=mult[j]*root[abs(y[j]-s)];
        if((ll)sum*sum*(k+t)<(ll)n*n*t*a*Q*Q){
           ull b=atomicAdd(cnt+side,1ULL);
           if(b<LIMIT)rec[side*LIMIT+b]={m,s,sum};
        }
      }
    }
  }
  if(visited)atomicAdd(cnt+2,visited);
}
int main(int argc,char**argv){
  int gpu=atoi(argv[1]);ck(cudaSetDevice(gpu));
  int sq[128];for(ll i=0;i<128;i++){
    ll x=sqrt(i*Q*Q);if(x*x>i*Q*Q||(x+1)*(x+1)<=i*Q*Q)return 6;sq[i]=x;
  }
  ck(cudaMemcpyToSymbol(roots,sq,sizeof sq));
  ull *cnt;Hit *rec;signed char *L;
  ck(cudaMalloc(&cnt,3*sizeof(ull)));ck(cudaMalloc(&rec,2*LIMIT*sizeof(Hit)));ck(cudaMalloc(&L,4*64*W));
  int id=0,n,r;string name;
  auto start=chrono::steady_clock::now();
  while(cin>>name>>n>>r){
    int f[64]={},A[64][64]={};
    if(n>112||r>64)return 4;
    for(int i=0;i<r;i++)cin>>f[i];
    for(int i=0;i<r;i++)for(int j=0;j<r;j++)cin>>A[i][j];
    if(!cin)return 7;
    int ix=id++;
    if(ix&&(ix-1)%8!=gpu)continue;
    int slices=r>32?4:2;
    vector<signed char>B(slices*64*W);
    for(int h=0;h<slices;h++)for(int i=0;i<r;i++){
        auto p=&B[(h*64+i)*W];int bits=max(0,min(16,r-1-16*h));
        for(int v=1;v<(1<<bits);v++){
            int z=p[v&(v-1)]+A[i][1+h*16+__builtin_ctz(v)];
            if(abs(z)>112)return 8;
            p[v]=z;
        }
    }
    ck(cudaMemcpyToSymbol(mult,f,sizeof f));
    ck(cudaMemcpy(L,B.data(),B.size(),cudaMemcpyHostToDevice));
    ck(cudaMemset(cnt,0,3*sizeof(ull)));
    ull size=r<=32?(1ULL<<(r-1)):(1ULL<<22);
    int blocks=min(32768ULL,(size+127)/128);
    ull seed=(ull)ix<<32;
    if(r<=32)check<32><<<blocks,128>>>(L,r,n,size,seed,cnt,rec);
    else check<64><<<blocks,128>>>(L,r,n,size,seed,cnt,rec);
    ck(cudaGetLastError());
    ull c[3];ck(cudaMemcpy(c,cnt,sizeof c,cudaMemcpyDeviceToHost));
    if(c[2]!=size)return 11;
    cout<<name<<" "<<n<<" "<<r<<" "<<size<<" "<<c[0]<<" "<<c[1]<<" "<<seed<<endl;
    if(!ix&&c[0]<1)return 9;
    for(int j=0;j<2;j++){
       if(c[j]>LIMIT)return 10; int z=(int)c[j];
       vector<Hit> hits(z);if(z)ck(cudaMemcpy(hits.data(),rec+j*LIMIT,z*sizeof(Hit),cudaMemcpyDeviceToHost));
       for(auto a:hits)cerr<<name<<" "<<a.mask<<" "<<a.s<<" "<<a.score<<"\n";
    }
  }
}
