#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 178
static unsigned long long s[4];
static inline unsigned long long rotl(unsigned long long x,int k){return (x<<k)|(x>>(64-k));}
static inline unsigned long long nextrand(void){
  unsigned long long r=rotl(s[1]*5,7)*9; const unsigned long long t=s[1]<<17;
  s[2]^=s[0]; s[3]^=s[1]; s[1]^=s[2]; s[0]^=s[3]; s[2]^=t; s[3]=rotl(s[3],45); return r;
}
static inline double urand(void){ return (double)(nextrand()>>11)*(1.0/9007199254740992.0); }
static inline int irand(int m){ return (int)((nextrand()>>33)%(unsigned long long)m); }
static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

static int a[N+2], C[N+2];
static long long E;
static int best_a[N+2]; static long long bestE=(long long)1<<62;
static const char*outf;
static int base[N+2];   /* 4*kmax + 4*both */
static int S[N+2], R[N+2];

static void compute(void){
  long long e=0;
  for(int k=1;k<N;k++){ int c=0; for(int i=1;i+k<=N;i++) c+=a[i]*a[i+k]; C[k]=c; e+=(long long)c*c; }
  E=e;
}
static void savebest(void){
  FILE*f=fopen(outf,"w"); for(int i=1;i<=N;i++) fputc(best_a[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
}
static inline long long dE_of(int j){
  long long d=0; int aj=a[j]; int kmax=(j-1>N-j)?(j-1):(N-j);
  for(int k=1;k<=kmax;k++){ int s2=0; if(j+k<=N) s2+=a[j+k]; if(j-k>=1) s2+=a[j-k];
    int dc=-2*aj*s2; d+=2*(long long)C[k]*dc+(long long)dc*dc; }
  return d;
}
static void apply_flip(int j){
  int aj=a[j]; int kmax=(j-1>N-j)?(j-1):(N-j);
  for(int k=1;k<=kmax;k++){ int s2=0; if(j+k<=N) s2+=a[j+k]; if(j-k>=1) s2+=a[j-k]; C[k]+=-2*aj*s2; }
  a[j]=-aj;
}
static void computeR(void){
  memset(R,0,sizeof(int)*(N+2));
  for(int k=1;2*k<N;k++) for(int j=k+1;j+k<=N;j++) R[j]+=a[j-k]*a[j+k];
}
static void computeS(void){
  memset(S,0,sizeof(int)*(N+2));
  for(int k=1;k<N;k++){ int c=C[k]; int hi=N-k;
    for(int j=1;j<=hi;j++) S[j]+=c*a[j+k];
    for(int j=k+1;j<=N;j++) S[j]+=c*a[j-k]; }
}
static long long descend(void){
  for(;;){ long long bd=0; int bj=-1;
    for(int j=1;j<=N;j++){ long long d=dE_of(j); if(d<bd){bd=d;bj=j;} }
    if(bj<0) break; apply_flip(bj); E+=bd; }
  return E;
}

int main(int argc,char**argv){
  double secs=atof(argv[1]); unsigned long long seed=strtoull(argv[2],0,10);
  outf=argv[3];
  int tMin=atoi(argv[4]), tMax=atoi(argv[5]), stag=atoi(argv[6]);
  double ppert=argc>7?atof(argv[7]):0.05;
  int verify=argc>8?atoi(argv[8]):0;
  s[0]=seed*0x9E3779B97F4A7C15ULL+1; s[1]=s[0]^0x1234567ULL; s[2]=s[0]*3+7; s[3]=s[0]^0xABCDEFULL;
  for(int i=0;i<50;i++) nextrand();
  for(int j=1;j<=N;j++){ int km=(j-1>N-j)?(j-1):(N-j); int both=(j-1<N-j)?(j-1):(N-j); base[j]=4*km+4*both; }
  if(verify){
    for(int i=1;i<=N;i++) a[i]=(nextrand()&1)?1:-1;
    compute(); computeR();
    for(int t=0;t<3;t++){
      computeS();
      int bad=0;
      for(int j=1;j<=N;j++){ long long d1=dE_of(j); long long d2=-4LL*a[j]*S[j]+base[j]+8*R[j];
        if(d1!=d2){printf("MISMATCH j=%d %lld vs %lld\n",j,d1,d2);bad=1;} }
      printf("verify %d bad=%d\n",t,bad);
      int j=1+irand(N); apply_flip(j); E+=dE_of(j); compute(); computeR();
    }
    return 0;
  }
  double tstart=now(); long long iters=0, it=0;
  static int tabu[N+2];
  for(int j=1;j<=N;j++) a[j]=(nextrand()&1)?1:-1;
  compute(); computeR();
  long long curbest=E; int sinceImp=0;
  while(now()-tstart<secs){
    for(int blk=0;blk<100;blk++){
      it++; iters++;
      computeS();
      int bj=-1; long long bd=(long long)1<<62;
      for(int j=1;j<=N;j++){
        long long d=-4LL*a[j]*S[j]+base[j]+8*R[j];
        if(d<bd){ if(tabu[j]>it && !(E+d<bestE)) continue; bd=d; bj=j; }
      }
      if(bj<0){ bj=1+irand(N); bd=-4LL*a[bj]*S[bj]+base[bj]+8*R[bj]; }
      /* update R incrementally: flipping bj */
      { int m=bj, am=a[m];
        for(int i=(m+2)/2; 2*i-m<=N && i<=N; i++){ int p=2*i-m; if(p!=m && p>=1) R[i]-=2*am*a[p]; }
      }
      apply_flip(bj); E+=bd;
      tabu[bj]=it+tMin+irand(tMax-tMin+1);
      if(E<curbest){ curbest=E; sinceImp=0;
        if(E<bestE){ bestE=E; memcpy(best_a,a,sizeof a); savebest();
          fprintf(stderr,"E=%lld F=%.4f score=%lld t=%.1f it=%lld\n",bestE,(double)N*N/(2.0*bestE),15842000000LL/bestE,now()-tstart,iters); }
      } else sinceImp++;
      if(sinceImp>stag){
        descend();
        if(E<bestE){ bestE=E; memcpy(best_a,a,sizeof a); savebest();
          fprintf(stderr,"E=%lld F=%.4f score=%lld t=%.1f it=%lld (desc)\n",bestE,(double)N*N/(2.0*bestE),15842000000LL/bestE,now()-tstart,iters); }
        memcpy(a,best_a,sizeof a);
        int fl=1+irand((int)(ppert*N)+1);
        for(int t=0;t<fl;t++){ int j=1+irand(N); a[j]=-a[j]; }
        compute(); computeR(); curbest=E; sinceImp=0; memset(tabu,0,sizeof tabu);
      }
    }
    if(now()-tstart>secs) break;
  }
  fprintf(stderr,"iters=%lld bestE=%lld\n",iters,bestE);
  return 0;
}
