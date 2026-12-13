#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define MAXN 40
static int N;
static int L[MAXN][MAXN];
static int kk[MAXN][MAXN];
static int total;
static int pos2[MAXN];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double ur(void){ return (xr()>>11)*(1.0/9007199254740992.0); }
static inline int ir(int m){ return (int)(xr()%(unsigned long long)m); }
static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

static int pairk(int i,int j){
  static int pos[MAXN];
  int c,cnt=0;
  for(c=0;c<N;c++) pos[L[i][c]]=c;
  for(c=0;c<N;c++){
    int a=L[i][c], b=L[j][c];
    if(a<b && L[j][pos[b]]==a) cnt++;
  }
  return cnt;
}
static void recompute_all(void){
  int i,j; total=0;
  for(i=0;i<N;i++)for(j=i+1;j<N;j++){ kk[i][j]=pairk(i,j); total+=kk[i][j]; }
}
static void write_sol(const char*fn){
  FILE*f=fopen(fn,"w"); int i,j;
  for(i=0;i<N;i++){ for(j=0;j<N;j++){ fprintf(f,"%d%c",L[i][j], j==N-1?'\n':' '); } }
  fclose(f);
}
static void read_sol(const char*fn){
  FILE*f=fopen(fn,"r"); int i,j; char buf[4096];
  if(!f){ fprintf(stderr,"no file %s\n",fn); exit(1);}
  N=0;
  while(fgets(buf,sizeof(buf),f)){ if(strlen(buf)<2) continue; if(N>=MAXN) break; 
    char*p=buf; for(j=0;j<MAXN;j++){ while(*p==' '||*p=='\t')p++; if(*p<'0'||*p>'9')break; L[N][j]=strtol(p,&p,10);} 
    N++; }
  fclose(f);
}

static int cyc[MAXN][MAXN], cycLen[MAXN], vis[MAXN];
static int old1[MAXN], old2[MAXN], oth[MAXN], nv1[MAXN], nv2[MAXN];

static int do_move(int r1,int r2,double T,int apply){
  int c,i,ncyc=0;
  for(c=0;c<N;c++) pos2[L[r2][c]]=c;
  memset(vis,0,sizeof(int)*N);
  for(c=0;c<N;c++){
    if(!vis[c]){
      int len=0,x=c;
      while(!vis[x]){ vis[x]=1; cyc[ncyc][len++]=x; x=pos2[L[r1][x]]; }
      cycLen[ncyc]=len; ncyc++;
    }
  }
  int cand[MAXN], nc=0;
  for(i=0;i<ncyc;i++) if(cycLen[i]>=2) cand[nc++]=i;
  if(nc==0) return 0;
  int ci = cand[ir(nc)];
  int len = cycLen[ci];
  for(i=0;i<len;i++){ int cc=cyc[ci][i]; int t=L[r1][cc]; L[r1][cc]=L[r2][cc]; L[r2][cc]=t; }
  int m=0;
  for(c=0;c<N;c++) if(c!=r1 && c!=r2){
    oth[m]=c;
    int lo = r1<c?r1:c, hi = r1<c?c:r1; old1[m]=kk[lo][hi];
    lo = r2<c?r2:c; hi = r2<c?c:r2; old2[m]=kk[lo][hi];
    m++;
  }
  int lo12 = r1<r2?r1:r2, hi12 = r1<r2?r2:r1;
  int n12 = pairk(lo12,hi12);
  int otot = kk[lo12][hi12], ntot = n12;
  for(c=0;c<m;c++){
    int cc=oth[c];
    nv1[c] = pairk(r1<cc?r1:cc, r1<cc?cc:r1);
    nv2[c] = pairk(r2<cc?r2:cc, r2<cc?cc:r2);
    otot += old1[c]+old2[c]; ntot += nv1[c]+nv2[c];
  }
  int delta = ntot - otot;
  int accept = (delta>=0) || (ur() < exp((double)delta/T));
  if(accept){
    if(apply){
      kk[lo12][hi12]=n12;
      for(c=0;c<m;c++){
        int cc=oth[c];
        kk[r1<cc?r1:cc][r1<cc?cc:r1]=nv1[c];
        kk[r2<cc?r2:cc][r2<cc?cc:r2]=nv2[c];
      }
      total += delta;
    } else {
      for(i=0;i<len;i++){ int cc=cyc[ci][i]; int t=L[r1][cc]; L[r1][cc]=L[r2][cc]; L[r2][cc]=t; }
    }
    return delta;
  } else {
    for(i=0;i<len;i++){ int cc=cyc[ci][i]; int t=L[r1][cc]; L[r1][cc]=L[r2][cc]; L[r2][cc]=t; }
    return 0;
  }
}

static void build_cyclic(void){ int i,j; for(i=0;i<N;i++)for(j=0;j<N;j++) L[i][j]=(i+j)%N; }

int main(int argc,char**argv){
  /* usage: gen out seed time Tmax Tmin [initfile] */
  const char* out = argv[1];
  rs = (unsigned long long)atoll(argv[2])*2654435761ULL+12345ULL;
  double tlimit = atof(argv[3]);
  double Tmax = atof(argv[4]);
  double Tmin = atof(argv[5]);
  if(argc>6 && argv[6][0]) read_sol(argv[6]); else { N=atoi(argv[7]); build_cyclic(); }
  recompute_all();
  printf("N=%d init %d\n",N,total); fflush(stdout);
  int best=total; static int Lbest[MAXN][MAXN];
  memcpy(Lbest,L,sizeof(int)*MAXN*MAXN);
  write_sol(out);
  double t0=now(); long iters=0,sinceimp=0;
  while(1){
    double el=now()-t0; if(el>tlimit) break;
    int r1=ir(N), r2=ir(N); if(r1==r2) continue;
    double T = Tmin + (Tmax-Tmin)*exp(-el/(tlimit*0.3));
    do_move(r1,r2,T,1); iters++; sinceimp++;
    if(total>best){ best=total; memcpy(Lbest,L,sizeof(int)*MAXN*MAXN); write_sol(out); sinceimp=0;
      printf("t=%.1f it=%ld score %d\n",el,iters,best); fflush(stdout); }
    if(sinceimp>2000000L){
      memcpy(L,Lbest,sizeof(int)*MAXN*MAXN); recompute_all();
      int k=3+ir(8); for(int q=0;q<k;q++){ int a=ir(N),b=ir(N); if(a!=b) do_move(a<b?a:b,a<b?b:a,1e9,1);} 
      sinceimp=0;
    }
  }
  printf("final N=%d best %d iters %ld\n",N,best,iters);
  return 0;
}
