#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#ifndef N
#define N 178
#endif
#ifndef P
#define P 20
#endif
static int a[N], b[3*N], C[N], dkbuf[N];
static int E;
static uint64_t rs;
static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int ri(int n){ return (int)(rnd()%(uint64_t)n); }
static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec + 1e-9*ts.tv_nsec; }
static void sync_b(void){ for(int i=0;i<3*N;i++) b[i]=0; for(int i=0;i<N;i++) b[N+i]=a[i]; }
static void compute(void){ int e=0; for(int k=1;k<N;k++){int c=0,lim=N-k; for(int i=0;i<lim;i++) c+=a[i]*a[i+k]; C[k]=c; e+=c*c;} E=e; }
static inline int delta_only(int j){ int aj=a[j]; const int *p=b+N+j; int acc=0;
  for(int k=1;k<N;k++){ int t=aj*(p[k]+p[-k]); acc += t*(C[k]-t); } return -4*acc; }
static inline int delta_store(int j){ int aj=a[j]; const int *p=b+N+j; int acc=0;
  for(int k=1;k<N;k++){ int t=aj*(p[k]+p[-k]); dkbuf[k]=-2*t; acc += t*(C[k]-t); } return -4*acc; }
static inline void applyflip(int j,int d){ a[j]=-a[j]; b[N+j]=a[j]; for(int k=1;k<N;k++) C[k]+=dkbuf[k]; E+=d; }
static int pop[P][N], popE[P];
static int bestE, besta[N];
static void save(const char *out,int *s){
  FILE *f=fopen(out,"w"); if(!f) return;
  for(int i=0;i<N;i++) fputc(s[i]>0?'+':'-', f);
  fputc('\n',f); fclose(f);
}
/* first-improvement descent: passes over positions until no improvement */
static void descend(void){
  int improved=1;
  while(improved){
    improved=0;
    for(int j=0;j<N;j++){
      int d=delta_only(j);
      if(d<0){ int dd=delta_store(j); applyflip(j,dd); improved=1; }
    }
  }
}
static void tabulocal(long R,int tb,int tr){
  int tabu[N]; memset(tabu,0,sizeof tabu);
  for(long it=1; it<=R; it++){
    int bd=1<<30, bj=-1;
    for(int j=0;j<N;j++){ int d=delta_only(j); int ne=E+d;
      if(tabu[j]>it && ne>=E) continue;
      if(ne<bd || (ne==bd && (rnd()&1))){ bd=ne; bj=j; } }
    if(bj<0){ memset(tabu,0,sizeof tabu); continue; }
    int d=delta_store(bj); applyflip(bj,d);
    tabu[bj]=it+tb+ri(tr);
  }
  descend();
}
int main(int argc,char**argv){
  /* seed ms out Rinit mut tb tr useinc stagn logf */
  unsigned long seed=strtoul(argv[1],0,10); long ms=atol(argv[2]); const char*out=argv[3];
  long Rinit=atol(argv[4]); int mut=atoi(argv[5]); int tb=atoi(argv[6]), tr=atoi(argv[7]);
  int useinc=atoi(argv[8]); long stagn=atol(argv[9]); const char*logf=(argc>10)?argv[10]:0;
  rs=(uint64_t)seed*0x9E3779B97F4A7C15ULL+0x1234567ULL; if(!rs) rs=12345;
  for(int i=0;i<20;i++) rnd();
  double t0=now(), tlog=t0;
  bestE=1<<30;
  FILE *lf=logf?fopen(logf,"w"):0;
  long children=0, lastimp=0;
  int inc[N]; int haveinc=0;
  if(useinc){ FILE*f=fopen("/work/incumbent.txt","r"); if(f){ int c,cnt=0; while((c=fgetc(f))!=EOF&&cnt<N){ if(c=='+')inc[cnt++]=1; else if(c=='-')inc[cnt++]=-1;} fclose(f); if(cnt==N) haveinc=1; } }
  for(int i=0;i<P;i++){
    if(haveinc && i==0){ memcpy(a,inc,sizeof a); }
    else if(haveinc && i<P/2){ memcpy(a,inc,sizeof a); int k=4+ri(16); for(int t=0;t<k;t++){int p=ri(N); a[p]=-a[p];} }
    else { for(int j=0;j<N;j++) a[j]=(rnd()&1)?1:-1; }
    sync_b(); compute();
    if(Rinit>0) tabulocal(Rinit,tb,tr); else descend();
    memcpy(pop[i],a,sizeof a); popE[i]=E;
    if(E<bestE){ bestE=E; memcpy(besta,a,sizeof a); save(out,besta); }
  }
  while(now()-t0 < ms/1000.0){
    int i1=ri(P), i2=ri(P); int A = popE[i1]<popE[i2]?i1:i2;
    i1=ri(P); i2=ri(P); int B = popE[i1]<popE[i2]?i1:i2;
    int mode=ri(3);
    if(mode==0){ int c=ri(N); for(int j=0;j<N;j++) a[j]= (j<c)? pop[A][j] : pop[B][j]; }
    else if(mode==1){ int c=ri(N), s=ri(N); for(int j=0;j<N;j++) a[j]= (j<c)? pop[A][j] : pop[B][(j+s)%N]; }
    else { for(int j=0;j<N;j++) a[j]= (rnd()&1)? pop[A][j] : pop[B][j]; }
    int m=mut? 1+ri(mut) : 0;
    for(int t=0;t<m;t++){ int p=ri(N); a[p]=-a[p]; }
    sync_b(); compute();
    descend();
    children++;
    if(E<bestE){ bestE=E; memcpy(besta,a,sizeof a); save(out,besta); lastimp=children; }
    int worsti=0; for(int i=1;i<P;i++) if(popE[i]>popE[worsti]) worsti=i;
    if(E<popE[worsti]){ memcpy(pop[worsti],a,sizeof a); popE[worsti]=E; }
    if(stagn>0 && children-lastimp>stagn){
      /* re-randomize worst third */
      lastimp=children;
      for(int i=0;i<P;i++) if(i%3==0){
        if(haveinc && (rnd()&1)){ memcpy(a,inc,sizeof a); int k=8+ri(40); for(int t=0;t<k;t++){int p=ri(N); a[p]=-a[p];} }
        else if(rnd()&1){ memcpy(a,besta,sizeof a); int k=5+ri(20); for(int t=0;t<k;t++){int p=ri(N); a[p]=-a[p];} }
        else { for(int j=0;j<N;j++) a[j]=(rnd()&1)?1:-1; }
        sync_b(); compute(); descend();
        memcpy(pop[i],a,sizeof a); popE[i]=E;
        if(E<bestE){ bestE=E; memcpy(besta,a,sizeof a); save(out,besta); }
      }
    }
    if(lf && now()-tlog>0.5){ tlog=now(); fprintf(lf,"%.2f %d %ld\n", now()-t0, bestE, children); fflush(lf);} 
  }
  printf("N=%d seed %lu Rinit %ld mut %d useinc %d bestE %d children %ld\n",N,seed,Rinit,mut,useinc,bestE,children);
  if(lf){ fprintf(lf,"%.2f %d %ld END\n", now()-t0, bestE, children); fclose(lf);} 
  return 0;
}
