#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 650
static int L[N+1], off[N+2];
static signed char S[4400];
static int x[N+1], bx[N+1];
static int divs[N+1][32]; static int nd[N+1];
static long long E; static int total;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline unsigned int rndi(unsigned int n){ return (unsigned int)((rnd()>>33)%n); }
static inline double rnd01(){ return (rnd()>>11)*(1.0/9007199254740992.0); }
static void init_tables(){ int o=0; for(int d=1;d<=N;d++){L[d]=N/d;off[d]=o;o+=L[d];} off[N+1]=o;total=o;
 for(int p=1;p<=N;p++)nd[p]=0; for(int d=1;d<=N;d++)for(int m=d;m<=N;m+=d)divs[m][nd[m]++]=d; }
static long long fullE(){ long long e=0; for(int d=1;d<=N;d++){int s=0;for(int m=1;m<=L[d];m++){s+=x[d*m];e+=(long long)s*s;}} return e; }
static void build(){ for(int d=1;d<=N;d++){int s=0;for(int m=1;m<=L[d];m++){s+=x[d*m];S[off[d]+m-1]=s;}}
 E=0; for(int i=0;i<total;i++)E+=(long long)S[i]*S[i]; }
static inline long long delta(int p){ long long t=0,cnt=0;
 for(int k=0;k<nd[p];k++){int d=divs[p][k];int j=p/d;int b=off[d];int s=0;for(int m=j;m<=L[d];m++)s+=S[b+m-1];t+=s;cnt+=L[d]-j+1;}
 return 4*(cnt-(long long)x[p]*t); }
static inline void flip(int p){ int xp=x[p]; x[p]=-xp;
 for(int k=0;k<nd[p];k++){int d=divs[p][k];int j=p/d;int b=off[d];for(int m=j;m<=L[d];m++)S[b+m-1]-=2*xp;} }
static long long loadfile(const char*fn){ FILE*f=fopen(fn,"r"); if(!f)return -1; int c,i=1;
 while((c=fgetc(f))!=EOF){ if(c=='+'||c=='-'){x[i++]=(c=='+')?1:-1;} if(i>N)break;} fclose(f); return (i==N+1)?fullE():-1; }
static void save(const char*fn){ FILE*f=fopen(fn,"w"); for(int i=1;i<=N;i++)fputc(x[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
static long long gbest;
static void setbest(long long cur,const char*bestf){ if(cur<gbest){gbest=cur;memcpy(bx,x,sizeof(x));save(bestf);} }
static int K;
static long long blocksweep(const char*bestf,long long *cur){
  int p[16]; int used[N+1]; memset(used,0,sizeof(used)); int nk=0;
  if(rnd01()<0.5){ // multiples of random d
    int d=1+rndi(60); int Ld=L[d]; if(Ld<2) d=1,Ld=N;
    if(Ld<=K){ for(int i=0;i<K;i++) p[i]=1+rndi(N); }
    else { while(nk<K){ int k=1+rndi(Ld); int v=k*d; if(!used[v]){used[v]=1;p[nk++]=v;} } }
  } else { while(nk<K){ int v=1+rndi(N); if(!used[v]){used[v]=1;p[nk++]=v;} } }
  int orig[16]; for(int i=0;i<K;i++) orig[i]=x[p[i]];
  long long base=*cur; long long best=base; int bestmask=0; int mask=0; int n=1<<K;
  for(int t=1;t<n;t++){
    int b=__builtin_ctz(t); long long dd=delta(p[b]); flip(p[b]); mask^=(1<<b); *cur+=dd;
    if(*cur<best){ best=*cur; bestmask=mask; }
  }
  for(int i=0;i<K;i++){ int want=((bestmask>>i)&1)? -orig[i] : orig[i]; if(x[p[i]]!=want) flip(p[i]); }
  *cur=best; setbest(best,bestf);
  return bestmask!=0;
}
int main(int argc,char**argv){
 init_tables(); const char*bestf=argv[1]; rs=strtoull(argv[2],0,10); if(!rs)rs=12345;
 long long iters=atoll(argv[3]); int kmin=atoi(argv[4]), kmax=atoi(argv[5]); int patience=atoi(argv[6]);
 gbest=loadfile(bestf); if(gbest<0){ for(int i=1;i<=N;i++)x[i]=((rnd()>>33)&1)?1:-1; gbest=fullE(); }
 memcpy(bx,x,sizeof(x)); build(); long long cur=E;
 long long nonimp=0, chkctr=0;
 for(long long it=0;it<iters;it++){
   K=kmin+rndi(kmax-kmin+1);
   int imp=blocksweep(bestf,&cur);
   if(imp) nonimp=0; else nonimp++;
   if(nonimp>patience){
     memcpy(x,bx,sizeof(x)); build(); cur=gbest;
     int r=1+rndi(8); for(int i=0;i<r;i++){int p=1+rndi(N); cur+=delta(p); flip(p);}
     nonimp=0;
   }
   if((++chkctr&0xFFFFF)==0){ long long c=fullE(); if(c!=cur) cur=c; }
 }
 long long c=fullE(); printf("end %lld gb %lld\n",c,gbest); return 0; }
