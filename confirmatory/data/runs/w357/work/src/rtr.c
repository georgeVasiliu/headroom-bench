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
static int a[N+2],C[N+2]; static long long E;
static int best_a[N+2]; static long long bestE=(long long)1<<62;
static const char*outf;
static void compute(void){ long long e=0;
  for(int k=1;k<N;k++){ int c=0; for(int i=1;i+k<=N;i++) c+=a[i]*a[i+k]; C[k]=c; e+=(long long)c*c; } E=e; }
static void savebest(void){ FILE*f=fopen(outf,"w"); for(int i=1;i<=N;i++) fputc(best_a[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
static inline long long dE_of(int j){
  long long d=0; int aj=a[j]; int kmax=(j-1>N-j)?(j-1):(N-j);
  for(int k=1;k<=kmax;k++){ int s2=0; if(j+k<=N) s2+=a[j+k]; if(j-k>=1) s2+=a[j-k];
    int dc=-2*aj*s2; d+=2*(long long)C[k]*dc+(long long)dc*dc; } return d; }
static inline void apply(int j){
  int aj=a[j]; int kmax=(j-1>N-j)?(j-1):(N-j);
  for(int k=1;k<=kmax;k++){ int s2=0; if(j+k<=N) s2+=a[j+k]; if(j-k>=1) s2+=a[j-k]; C[k]+=-2*aj*s2; }
  a[j]=-aj; }
static long long descend(void){
  for(;;){ long long bd=0; int bj=-1;
    for(int j=1;j<=N;j++){ long long d=dE_of(j); if(d<bd){bd=d;bj=j;} }
    if(bj<0) break; apply(bj); E+=bd; }
  return E; }
int main(int argc,char**argv){
  double secs=atof(argv[1]); unsigned long long seed=strtoull(argv[2],0,10); outf=argv[3];
  long long D=atoll(argv[4]); long long stagMax=atoll(argv[5]);
  double ppert=argc>6?atof(argv[6]):0.05;
  s[0]=seed*0x9E3779B97F4A7C15ULL+1; s[1]=s[0]^0x1234567ULL; s[2]=s[0]*3+7; s[3]=s[0]^0xABCDEFULL;
  for(int i=0;i<50;i++) nextrand();
  double tstart=now();
  for(int i=1;i<=N;i++) a[i]=(nextrand()&1)?1:-1;
  compute();
  long long record=E; long long stag=0; long long steps=0;
  while(now()-tstart<secs){
    for(int blk=0;blk<2000;blk++){
      int j=1+irand(N); long long d=dE_of(j); steps++;
      if(E+d<=record+D){ apply(j); E+=d;
        if(E<record){ record=E; stag=0;
          if(E<bestE){ bestE=E; memcpy(best_a,a,sizeof a); savebest();
            fprintf(stderr,"E=%lld F=%.4f score=%lld t=%.1f st=%lld\n",bestE,(double)N*N/(2.0*bestE),15842000000LL/bestE,now()-tstart,steps); } }
        else stag++;
      } else stag++;
      if(stag>stagMax){
        descend();
        if(E<bestE){ bestE=E; memcpy(best_a,a,sizeof a); savebest();
          fprintf(stderr,"E=%lld F=%.4f score=%lld t=%.1f st=%lld (desc)\n",bestE,(double)N*N/(2.0*bestE),15842000000LL/bestE,now()-tstart,steps); }
        memcpy(a,best_a,sizeof a);
        int fl=1+irand((int)(ppert*N)+1);
        for(int t=0;t<fl;t++){ int jj=1+irand(N); a[jj]=-a[jj]; }
        compute(); record=E; stag=0;
      }
    }
    if(now()-tstart>secs) break;
  }
  fprintf(stderr,"steps=%lld bestE=%lld\n",steps,bestE);
  return 0;
}
