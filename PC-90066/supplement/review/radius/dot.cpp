// Compute C = B B^T for a lower triangular integer matrix. All sums are exact.
// For |B_ij| <= 2^21 and n <= 1566, absolute partial sums are < 2^53.
#include <cstdint>
#include <thread>
#include <vector>
#include <atomic>
extern "C" int exactGram(int n, const int32_t *B, int64_t *C) {
    if (n<1 || n>1566) return 1;
    for(int i=0;i<n;i++) for(int j=0;j<n;j++){
        int x=B[i*n+j];
        if(x < -(1<<21) || x > (1<<21) || (j>i && x!=0)) return 2;
    }
    std::atomic<int> row(n-1);
    auto work=[&](){
        for(int i; (i=row.fetch_sub(1))>=0; ){
            const int32_t *a=B+i*n;
            for(int j=0;j<=i;j++){
                const int32_t *b=B+j*n;
                int64_t s=0;
                for(int k=0;k<=j;k++) s+=int64_t(a[k])*b[k];
                C[i*n+j]=C[j*n+i]=s;
            }
        }
    };
    std::vector<std::thread> threads;
    for(int i=0;i<5;i++) threads.emplace_back(work);
    work();
    for(auto &t:threads)t.join();
    return 0;
}
