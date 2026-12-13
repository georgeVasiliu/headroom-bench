#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 650
static int b[N+1][N+1]; static long long a[N+1]; static int x[N+1],bx[N+1]; static long long g[N+1]; static long long E;
static void save(){ FILE*f=fopen("/work/solution.txt","w"); for(int p=1;p<=N;p++) fputc(bx[p]==1?'+':'-',f); fputc('\n',f); fclose(f); }
int main(){
    memset(a,0,sizeof a); memset(b,0,sizeof b);
    for(int d=1;d<=N;d++){ int L=N/d; for(int i=1;i<=L;i++) a[i*d]+=(L-i+1); for(int i=1;i<=L;i++) for(int j=i+1;j<=L;j++) b[i*d][j*d]+=L-j+1; }
    for(int p=1;p<=N;p++) for(int q=p+1;q<=N;q++) b[q][p]=b[p][q];
    FILE*f=fopen("/work/solution.txt","r"); int c,k=0; while((c=fgetc(f))!=EOF&&k<N){ if(c=='+'){k++;x[k]=1;} else if(c=='-'){k++;x[k]=-1;} } fclose(f);
    for(int p=1;p<=N;p++){ long long s=0; for(int q=1;q<=N;q++) if(q!=p) s+=(long long)b[p][q]*x[q]; g[p]=s; }
    E=0; for(int p=1;p<=N;p++){ E+=a[p]; for(int q=p+1;q<=N;q++) E+=(x[p]==x[q]?2LL:-2LL)*b[p][q]; }
    memcpy(bx,x,sizeof(int)*(N+1)); printf("start %lld\n",E); fflush(stdout);
    while(1){
        long long bd=0; int bp=0,bq=0;
        for(int p=1;p<=N;p++){ long long dp=-4LL*x[p]*g[p];
            for(int q=p+1;q<=N;q++){ long long d=dp-4LL*x[q]*g[q]+8LL*b[p][q]*x[p]*x[q]; if(d<bd){bd=d;bp=p;bq=q;} } }
        if(!bp) break;
        E+=bd; int d1=-2*x[bp]; x[bp]=-x[bp]; for(int q=1;q<=N;q++) if(q!=bp) g[q]+=(long long)b[bp][q]*d1;
        int d2=-2*x[bq]; x[bq]=-x[bq]; for(int q=1;q<=N;q++) if(q!=bq) g[q]+=(long long)b[bq][q]*d2;
        memcpy(bx,x,sizeof(int)*(N+1)); save(); printf("E %lld\n",E); fflush(stdout);
    }
    printf("final %lld\n",E);
    return 0;
}
