#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#define N 178
static int a[N], b[3*N], C[N], dkbuf[N], E;
static uint64_t rs;
static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int ri(int n){ return (int)(rnd()%(uint64_t)n); }
static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }
static void sync_b(void){ for(int i=0;i<3*N;i++) b[i]=0; for(int i=0;i<N;i++) b[N+i]=a[i]; }
static void compute(void){ int e=0; for(int k=1;k<N;k++){int c=0,lim=N-k; for(int i=0;i<lim;i++) c+=a[i]*a[i+k]; C[k]=c; e+=c*c;} E=e; }
static inline int delta_only(int j){ int aj=a[j]; const int *p=b+N+j; int acc=0;
  for(int k=1;k<N;k++){ int t=aj*(p[k]+p[-k]); acc += t*(C[k]-t); } return -4*acc; }
static inline int delta_store(int j){ int aj=a[j]; const int *p=b+N+j; int acc=0;
  for(int k=1;k<N;k++){ int t=aj*(p[k]+p[-k]); dkbuf[k]=-2*t; acc += t*(C[k]-t); } return -4*acc; }
static inline void applyflip(int j,int d){ a[j]=-a[j]; b[N+j]=a[j]; for(int k=1;k<N;k++) C[k]+=dkbuf[k]; E+=d; }
static void descend(void){ int imp=1; while(imp){ imp=0; for(int j=0;j<N;j++){ int d=delta_only(j); if(d<0){ int dd=delta_store(j); applyflip(j,dd); imp=1; } } } }
static int bestE, besta[N]; static const char*OUT;
static void save(void){ FILE*f=fopen(OUT,"w"); if(!f) return; for(int i=0;i<N;i++) fputc(besta[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
static void note(void){ if(E<bestE){ bestE=E; memcpy(besta,a,sizeof a); save(); } }
static void applyk(int*pos,int k){ for(int i=0;i<k;i++){ int d=delta_store(pos[i]); applyflip(pos[i],d);} }
static void revk(int*pos,int k){ for(int i=k-1;i>=0;i--){ int d=delta_store(pos[i]); applyflip(pos[i],d);} }
int main(int argc,char**argv){
  unsigned long seed=strtoul(argv[1],0,10); long ms=atol(argv[2]); OUT=argv[3]; int kmax=atoi(argv[4]);
  rs=(uint64_t)seed*0x9E3779B97F4A7C15ULL+0x1234567ULL; if(!rs) rs=12345; for(int i=0;i<20;i++) rnd();
  { FILE*f=fopen("/work/incumbent.txt","r"); int c,cnt=0; while((c=fgetc(f))!=EOF&&cnt<N){ if(c=='+')a[cnt++]=1; else if(c=='-')a[cnt++]=-1;} fclose(f); }
  sync_b(); compute(); bestE=1<<30; note();
  double t0=now(); long impr=0;
  descend(); note();
  while(now()-t0 < ms/1000.0){
    /* random k-flip sampling phase */
    int found=0;
    for(long t=0;t<20000;t++){
      int k=2+ri(kmax-1); int pos[16]; int cnt=0;
      while(cnt<k){ int p=ri(N); int dup=0; for(int i=0;i<cnt;i++) if(pos[i]==p){dup=1;break;} if(!dup) pos[cnt++]=p; }
      int oldE=E; applyk(pos,k);
      if(E<oldE){ found=1; descend(); note(); impr++; break; }
      revk(pos,k);
    }
    if(!found){
      /* best 2-flip descent */
      int bd=0,bj=-1,bl=-1;
      for(int j=0;j<N && !found;j++){
        int dj=delta_store(j); applyflip(j,dj);
        for(int l=j+1;l<N;l++){ int dl=delta_only(l); if(dj+dl<bd){ bd=dj+dl; bj=j; bl=l; } }
        int d2=delta_store(j); applyflip(j,d2);
      }
      if(bj>=0){ int pos[2]={bj,bl}; applyk(pos,2); descend(); note(); found=1; }
    }
    if(!found) break;
  }
  printf("seed %lu kmax %d bestE %d impr %ld\n",seed,kmax,bestE,impr);
  return 0;
}
