#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#define N 178
#define MAXP 300
static int n=N;
static signed char a[N], b[3*N+10]; static int C[N], T[N], tabu[N];
static signed char best[N]; static int bestE=1<<30;
static signed char pop[MAXP][N]; static int popE[MAXP]; static int P;
static inline uint64_t rnd(uint64_t*s){uint64_t x=*s;x^=x<<13;x^=x>>7;x^=x<<17;*s=x;return x;}
static inline int rn(uint64_t*s,int m){return (int)((rnd(s)>>33)%(uint32_t)m);}
static void setup(){ memset(b,0,sizeof b); for(int i=0;i<n;i++) b[n+i]=a[i];
  for(int k=1;k<n;k++){int s=0;for(int i=0;i+k<n;i++)s+=a[i]*a[i+k];C[k]=s;}
  for(int j=0;j<n;j++){int s=0;for(int k=1;k<n;k++){if(j+k<n&&j-k>=0)s+=b[n+j+k]*b[n+j-k];}T[j]=s;} }
static int energy(){int E=0;for(int k=1;k<n;k++)E+=C[k]*C[k];return E;}
static void flip2(int j){int old=a[j],base=n+j;
  for(int k=1;k<n;k++){int t=b[base+k]+b[base-k];C[k]-=2*old*t;}
  a[j]=-old;b[base]=-old;
  for(int jj=0;jj<n;jj++){if(jj!=j){int o=2*jj-j;if(o>=0&&o<n)T[jj]+=-2*old*a[o];}}}
static int G[N];
/* steepest descent (first, cheap) */
static int descent(){ int E=energy();
  for(;;){ int bd=1<<30,bj=-1;
    for(int j=0;j<n;j++){int base=n+j,g=0;for(int k=1;k<n;k++)g+=C[k]*(b[base+k]+b[base-k]);
      int d=-4*a[j]*g+4*(n-1)+8*T[j]; if(d<bd){bd=d;bj=j;}}
    if(bd>=0)break; flip2(bj); E+=bd; }
  return E; }
static int tabu_run(int iters, int ttlo, int tthi, uint64_t*s, long itbase){
  int E=energy(); int bE=E; memset(tabu,0,sizeof tabu);
  for(int it=0; it<iters; it++){
    for(int j=0;j<n;j++){int base=n+j,g=0;for(int k=1;k<n;k++)g+=C[k]*(b[base+k]+b[base-k]);G[j]=g;}
    int bd=1<<30,bj=-1;
    for(int j=0;j<n;j++){int d=-4*a[j]*G[j]+4*(n-1)+8*T[j]; if(tabu[j]<=it||E+d<bE){if(d<bd){bd=d;bj=j;}}}
    if(bj<0){bd=1<<30;for(int j=0;j<n;j++){int d=-4*a[j]*G[j]+4*(n-1)+8*T[j];if(d<bd){bd=d;bj=j;}}}
    flip2(bj); E+=bd; tabu[bj]=it+ttlo+rn(s,tthi-ttlo+1);
    if(E<bE){bE=E;}
  }
  return bE;
}
static void savebest(const char*fn){FILE*f=fopen(fn,"w");if(!f)return;for(int i=0;i<n;i++)fputc(best[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
static void rotpol(){ int bE=1<<30; signed char tmp[N],bt[N];
  for(int r=0;r<n;r++){ for(int i=0;i<n;i++)tmp[i]=best[(i+r)%n];
    int E=0;for(int k=1;k<n;k++){int s=0;for(int i=0;i+k<n;i++)s+=tmp[i]*tmp[i+k];E+=s*s;}
    if(E<bE){bE=E;memcpy(bt,tmp,n);} }
  if(bE<bestE){bestE=bE;memcpy(best,bt,n);} }
static void trybest(int E){ if(E<bestE){ bestE=E; memcpy(best,a,n); rotpol(); savebest("ma_best.txt"); fprintf(stderr,"E=%d\n",bestE);} }
int main(int argc,char**argv){
  uint64_t s=argc>1?strtoull(argv[1],0,10):1; if(!s)s=1;
  double tlim=argc>2?atof(argv[2]):10.0;
  P=argc>3?atoi(argv[3]):64;
  int R=argc>4?atoi(argv[4]):500;
  int ttlo=argc>5?atoi(argv[5]):5, tthi=argc>6?atoi(argv[6]):20;
  const char*seedf=argc>7?argv[7]:"";
  clock_t t0=clock();
  for(int p=0;p<P;p++){
    for(int i=0;i<n;i++)a[i]=(rnd(&s)>>40)&1?1:-1;
    setup(); popE[p]=descent(); memcpy(pop[p],a,n);
  }
  if(seedf[0]){FILE*f=fopen(seedf,"r");if(f){int c,i=0;signed char sd[N];
    while((c=fgetc(f))!=EOF&&i<n){if(c=='+')sd[i++]=1;else if(c=='-')sd[i++]=-1;}fclose(f);
    if(i==n){ memcpy(a,sd,n); setup(); int E=descent(); trybest(E);
      int w=0;for(int p=1;p<P;p++)if(popE[p]>popE[w])w=p; if(E<popE[w]){popE[w]=E;memcpy(pop[w],a,n);} }}}
  {int w=0;for(int p=1;p<P;p++)if(popE[p]<popE[w])w=p; trybest(popE[w]);}
  long gen=0;
  while(((double)(clock()-t0))/CLOCKS_PER_SEC<tlim){
    int i1=rn(&s,P), i2=rn(&s,P);
    int t1=rn(&s,P); if(popE[t1]<popE[i1])i1=t1;
    int t2=rn(&s,P); if(popE[t2]<popE[i2])i2=t2;
    for(int i=0;i<n;i++) a[i]= (rnd(&s)&1)? pop[i1][i] : pop[i2][i];
    int nm=rn(&s,8); for(int q=0;q<nm;q++){int p=rn(&s,n); a[p]=-a[p];}
    setup(); int E=tabu_run(R,ttlo,tthi,&s,0); gen++;
    trybest(E);
    if(E<bestE||1){ int w=0;for(int p=1;p<P;p++)if(popE[p]>popE[w])w=p;
      if(E<popE[w]){popE[w]=E;memcpy(pop[w],a,n);} }
  }
  printf("BEST %d gen=%ld\n",bestE,gen);
  return 0;
}
