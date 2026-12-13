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
static inline int irand(int m){ return (int)((nextrand()>>33)%(unsigned long long)m); }
static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }
static int a[N+2],C[N+2],S[N+2],R[N+2],base[N+2];
static long long E;
static int best_a[N+2]; static long long bestE=(long long)1<<62;
static const char*outf;
static void compute(void){ long long e=0;
  for(int k=1;k<N;k++){ int c=0; for(int i=1;i+k<=N;i++) c+=a[i]*a[i+k]; C[k]=c; e+=(long long)c*c; } E=e; }
static void computeR(void){ memset(R,0,sizeof(int)*(N+2));
  for(int k=1;2*k<N;k++) for(int j=k+1;j+k<=N;j++) R[j]+=a[j-k]*a[j+k]; }
static void computeS(void){ memset(S,0,sizeof(int)*(N+2));
  for(int k=1;k<N;k++){ int c=C[k]; int hi=N-k;
    for(int j=1;j<=hi;j++) S[j]+=c*a[j+k];
    for(int j=k+1;j<=N;j++) S[j]+=c*a[j-k]; } }
static void scan(int*d){ computeS(); computeR(); for(int j=1;j<=N;j++) d[j]=-4*a[j]*S[j]+base[j]+8*R[j]; }
static void apply_flip(int j){
  int aj=a[j]; int kmax=(j-1>N-j)?(j-1):(N-j);
  for(int k=1;k<=kmax;k++){ int s2=0; if(j+k<=N) s2+=a[j+k]; if(j-k>=1) s2+=a[j-k]; C[k]+=-2*aj*s2; }
  a[j]=-aj; }
static void savebest(void){ FILE*f=fopen(outf,"w"); for(int i=1;i<=N;i++) fputc(best_a[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
static int d0[N+2],d1[N+2];
static long long opt1(void){
  for(;;){ scan(d0); long long bd=0; int bj=-1;
    for(int j=1;j<=N;j++) if(d0[j]<bd){bd=d0[j];bj=j;}
    if(bj<0) break; apply_flip(bj); E+=bd; }
  return E; }
static int opt2(void){ /* returns 1 if an improving pair was applied */
  scan(d0);
  long long bestd=0; int bi=-1,bj=-1;
  for(int i=1;i<=N;i++){
    apply_flip(i);
    scan(d1);
    for(int j=1;j<=N;j++){ if(j==i) continue; long long t=d0[i]+d1[j]; if(t<bestd){bestd=t;bi=i;bj=j;} }
    apply_flip(i);
  }
  if(bi<0) return 0;
  { long long b4=E; apply_flip(bi); apply_flip(bj); E+=bestd; long long tr=E; compute(); fprintf(stderr,"pair %d %d pred=%lld track=%lld real=%lld\n",bi,bj,bestd,tr,E); }
  apply_flip(bi); apply_flip(bj); E+=bestd;
  return 1;
}
int main(int argc,char**argv){
  double secs=atof(argv[1]); unsigned long long seed=strtoull(argv[2],0,10); outf=argv[3];
  const char*startf=argv[4]; int maxpert=atoi(argv[5]);
  s[0]=seed*0x9E3779B97F4A7C15ULL+1; s[1]=s[0]^0x1234567ULL; s[2]=s[0]*3+7; s[3]=s[0]^0xABCDEFULL;
  for(int i=0;i<50;i++) nextrand();
  for(int j=1;j<=N;j++){ int km=(j-1>N-j)?(j-1):(N-j); int both=(j-1<N-j)?(j-1):(N-j); base[j]=4*km+4*both; }
  /* load start */
  { FILE*f=fopen(startf,"r"); int cnt=0,ch; while((ch=fgetc(f))!=EOF && cnt<N){ if(ch=='+'){a[++cnt]=1;} else if(ch=='-'){a[++cnt]=-1;} } fclose(f); }
  compute();
  fprintf(stderr,"start E=%lld\n",E);
  double tstart=now();
  opt1();
  if(E<bestE){bestE=E;memcpy(best_a,a,sizeof a);savebest();fprintf(stderr,"E=%lld F=%.4f t=%.2f\n",E,(double)N*N/(2.0*E),now()-tstart);}
  long long n2=0,n1=0;
  while(now()-tstart<secs){
    while(opt2()){ n2++; opt1(); n1++;
      if(E<bestE){ bestE=E; memcpy(best_a,a,sizeof a); savebest();
        fprintf(stderr,"E=%lld F=%.4f score=%lld t=%.1f\n",bestE,(double)N*N/(2.0*bestE),15842000000LL/bestE,now()-tstart); }
    }
    if(now()-tstart>secs) break;
    /* perturb from best */
    memcpy(a,best_a,sizeof a);
    int fl=2+irand(maxpert);
    for(int t=0;t<fl;t++){ int j=1+irand(N); a[j]=-a[j]; }
    compute(); opt1();
    if(E<bestE){ bestE=E; memcpy(best_a,a,sizeof a); savebest();
      fprintf(stderr,"E=%lld F=%.4f score=%lld t=%.1f (pert)\n",bestE,(double)N*N/(2.0*bestE),15842000000LL/bestE,now()-tstart); }
  }
  fprintf(stderr,"2opt steps=%lld 1opt=%lld bestE=%lld\n",n2,n1,bestE);
  return 0;
}
