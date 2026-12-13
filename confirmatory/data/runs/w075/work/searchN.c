#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#ifndef N
#define N 178
#endif
static int a[N], b[3*N], C[N], dkbuf[N];
static int E;
static uint64_t rs;
static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int ri(int n){ return (int)(rnd()%(uint64_t)n); }
static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec + 1e-9*ts.tv_nsec; }

static void sync_b(void){ for(int i=0;i<3*N;i++) b[i]=0; for(int i=0;i<N;i++) b[N+i]=a[i]; }
static void compute(void){ int e=0; for(int k=1;k<N;k++){int c=0,lim=N-k; for(int i=0;i<lim;i++) c+=a[i]*a[i+k]; C[k]=c; e+=c*c;} E=e; }
static inline int delta_only(int j){
  int aj=a[j]; const int *p=b+N+j; int acc=0;
  for(int k=1;k<N;k++){ int t=aj*(p[k]+p[-k]); acc += t*(C[k]-t); }
  return -4*acc;
}
static inline int delta_store(int j){
  int aj=a[j]; const int *p=b+N+j; int acc=0;
  for(int k=1;k<N;k++){ int t=aj*(p[k]+p[-k]); dkbuf[k]=-2*t; acc += t*(C[k]-t); }
  return -4*acc;
}
static inline void applyflip(int j,int d){
  a[j]=-a[j]; b[N+j]=a[j];
  for(int k=1;k<N;k++) C[k]+=dkbuf[k];
  E+=d;
}
static void save(const char *out,int *s){
  FILE *f=fopen(out,"w"); if(!f) return;
  for(int i=0;i<N;i++) fputc(s[i]>0?'+':'-', f);
  fputc('\n',f); fclose(f);
}
static int load(const char*fn,int*s){
  FILE*f=fopen(fn,"r"); if(!f) return 0;
  int c,cnt=0; while((c=fgetc(f))!=EOF){ if(c=='+'){s[cnt++]=1;} else if(c=='-'){s[cnt++]=-1;} if(cnt==N) break;}
  fclose(f); return cnt==N;
}

int main(int argc,char**argv){
  /* seed ms out tenure_base tenure_range R kick_max random_period initfile|"-" log */
  unsigned long seed=strtoul(argv[1],0,10); long ms=atol(argv[2]); const char*out=argv[3];
  int tb=atoi(argv[4]), tr=atoi(argv[5]); long R=atol(argv[6]); int kmax=atoi(argv[7]); int rper=atoi(argv[8]);
  const char*initf=argv[9]; const char*logf=(argc>10)?argv[10]:0;
  rs=(uint64_t)seed*0x9E3779B97F4A7C15ULL+0x1234567ULL; if(!rs) rs=12345;
  for(int i=0;i<20;i++) rnd();
  double t0=now(), tlog=t0;
  int bestE=1<<30, besta[N]; int haveinit=0;
  if(initf && strcmp(initf,"-")!=0) haveinit=load(initf,besta);
  long rounds=0, iters=0, sinceimp=0;
  FILE *lf=logf?fopen(logf,"w"):0;
  if(haveinit){ /* evaluate init */
     memcpy(a,besta,sizeof a); sync_b(); compute(); bestE=E;
     for(int i=0;i<N;i++) besta[i]=a[i];
  }
  while(now()-t0 < ms/1000.0){
     if(rounds==0 && haveinit){ memcpy(a,besta,sizeof a); int k=1+ri(kmax); for(int t=0;t<k;t++){int p=ri(N); a[p]=-a[p];} }
     else if(rounds==0 || (rper>0 && (rounds%rper)==0)){ for(int i=0;i<N;i++) a[i]=(rnd()&1)?1:-1; }
     else { memcpy(a,besta,sizeof a); int k=1+ri(kmax); for(int t=0;t<k;t++){ int p=ri(N); a[p]=-a[p]; } }
     sync_b(); compute();
     if(E<bestE){ bestE=E; memcpy(besta,a,sizeof a); save(out,besta); sinceimp=0; }
     int tabu[N]; memset(tabu,0,sizeof tabu);
     for(long it=1; it<=R; it++){
        int bd=1<<30, bj=-1;
        for(int j=0;j<N;j++){
           int d=delta_only(j); int ne=E+d;
           if(tabu[j]>it && ne>=bestE) continue;
           if(ne<bd || (ne==bd && (rnd()&1))){ bd=ne; bj=j; }
        }
        if(bj<0){ memset(tabu,0,sizeof tabu); continue; }
        int d=delta_store(bj); applyflip(bj,d); iters++;
        tabu[bj]=it + tb + ri(tr);
        if(E<bestE){ bestE=E; memcpy(besta,a,sizeof a); save(out,besta); sinceimp=0; }
     }
     rounds++; sinceimp++;
     if(lf && now()-tlog>0.5){ tlog=now(); fprintf(lf,"%.2f %d %ld %ld\n", now()-t0, bestE, iters, rounds); fflush(lf);} 
  }
  printf("seed %lu tb %d tr %d R %ld kmax %d rper %d bestE %d iters %ld rounds %ld\n",seed,tb,tr,R,kmax,rper,bestE,iters,rounds);
  if(lf){ fprintf(lf,"%.2f %d %ld %ld END\n", now()-t0, bestE, iters, rounds); fclose(lf);} 
  return 0;
}
