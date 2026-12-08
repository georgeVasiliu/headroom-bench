#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 33
#define NP 528
#define DIM 65
static int p[N], cnt[N+1][DIM], distinct;
static unsigned int used[N+1][DIM];
static int vst[40][200], vc[40];
static int bestp[N]; static const char*outp;
static unsigned long long rs;
static inline unsigned long long xr(void){unsigned long long x=rs;x^=x<<13;x^=x>>7;x^=x<<17;rs=x;return x;}
static inline int rnd(int n){return (int)(xr()%(unsigned)n);}
static inline double rndd(void){return (double)(xr()>>11)*(1.0/9007199254740992.0);}
static inline void incp(int i,int j){int dx=j-i,D=p[j]-p[i]+32;if(cnt[dx][D]++==0)distinct++;}
static inline void decp(int i,int j){int dx=j-i,D=p[j]-p[i]+32;if(--cnt[dx][D]==0)distinct--;}
static void rebuild(void){int i,j;memset(cnt,0,sizeof(cnt));distinct=0;for(i=0;i<N;i++)for(j=i+1;j<N;j++)incp(i,j);}
static void save(void){FILE*f=fopen(outp,"w");int i;for(i=0;i<N;i++)fprintf(f,"%d ",p[i]);fprintf(f,"\n");fclose(f);}
static int K,cl[40],Cis[N],fr[40],ass[40];
static int exf,bound,bviol,bestviol,curnodes,nodecap;
static int cx[40]; static int assignv[N]; static int found;
static void dfs(int d){
 if(curnodes>nodecap||bvviol>=bestviol)return;
 if(d==K){bestviol=bvviOL; return;}
}
int main(){return 0;}
