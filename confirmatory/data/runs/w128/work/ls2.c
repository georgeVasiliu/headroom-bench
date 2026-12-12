#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 20
static int L[N][N];
static int kk[N][N];
static int total;
static int pos2[N];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double ur(void){ return (xr()>>11)*(1.0/9007199254740992.0); }
static inline int ir(int m){ return (int)(xr()%(unsigned long long)m); }

static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

static int pairk(int i,int j){
  static int pos[N];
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
  FILE*f=fopen(fn,"r"); int i,j;
  if(!f){ fprintf(stderr,"no file %s\n",fn); exit(1);}
  for(i=0;i<N;i++)for(j=0;j<N;j++) if(fscanf(f,"%d",&L[i][j])!=1){ fprintf(stderr,"read err\n"); exit(1);}
  fclose(f);
}

static int cyc[N][N], cycLen[N], vis[N];
static int old1[N], old2[N], oth[N];

/* apply a cycle-swap on rows r1,r2 ; return delta ; if !apply, revert */
static int do_move(int r1,int r2,double T,int apply){
  int c,i,ncyc=0;
  for(c=0;c<N;c++) pos2[L[r2][c]]=c;
  memset(vis,0,sizeof(vis));
  for(c=0;c<N;c++){
    if(!vis[c]){
      int len=0,x=c;
      while(!vis[x]){ vis[x]=1; cyc[ncyc][len++]=x; x=pos2[L[r1][x]]; }
      cycLen[ncyc]=len; ncyc++;
    }
  }
  int cand[N], nc=0;
  for(i=0;i<ncyc;i++) if(cycLen[i]>=2) cand[nc++]=i;
  if(nc==0) return 0;
  int ci = cand[ir(nc)];
  int len = cycLen[ci];
  for(i=0;i<len;i++){ int cc=cyc[ci][i]; int t=L[r1][cc]; L[r1][cc]=L[r2][cc]; L[r2][cc]=t; }
  int delta=0, m=0;
  for(c=0;c<N;c++) if(c!=r1 && c!=r2){
    oth[m]=c;
    int lo = r1<c?r1:c, hi = r1<c?c:r1; old1[m]=kk[lo][hi];
    lo = r2<c?r2:c; hi = r2<c?c:r2; old2[m]=kk[lo][hi];
    m++;
  }
  int lo12 = r1<r2?r1:r2, hi12 = r1<r2?r2:r1;
  int n12 = pairk(lo12,hi12);
  int otot = kk[lo12][hi12], ntot = n12;
  int nv1[N], nv2[N];
  for(c=0;c<m;c++){
    int cc=oth[c];
    nv1[c] = pairk(r1<cc?r1:cc, r1<cc?cc:r1);
    nv2[c] = pairk(r2<cc?r2:cc, r2<cc?cc:r2);
    otot += old1[c]+old2[c]; ntot += nv1[c]+nv2[c];
  }
  delta = ntot - otot;
  int accept = (delta>=0) || (ur() < exp((double)delta/T));
  if(accept && apply){
    kk[lo12][hi12]=n12;
    for(c=0;c<m;c++){
      int cc=oth[c];
      kk[r1<cc?r1:cc][r1<cc?cc:r1]=nv1[c];
      kk[r2<cc?r2:cc][r2<cc?cc:r2]=nv2[c];
    }
    total += delta;
    return delta;
  } else if(!accept){
    for(i=0;i<len;i++){ int cc=cyc[ci][i]; int t=L[r1][cc]; L[r1][cc]=L[r2][cc]; L[r2][cc]=t; }
    return 0;
  } else {
    /* apply==0 and accepted: just revert square, report delta */
    for(i=0;i<len;i++){ int cc=cyc[ci][i]; int t=L[r1][cc]; L[r1][cc]=L[r2][cc]; L[r2][cc]=t; }
    return delta;
  }
}

int main(int argc,char**argv){
  const char* out = argc>1?argv[1]:"/work/best.txt";
  rs = (unsigned long long)(argc>2?atoll(argv[2]):1)*2654435761ULL+12345ULL;
  double tlimit = argc>3?atof(argv[3]):30.0;
  double Tmax = argc>4?atof(argv[4]):2.0;
  double Tmin = argc>5?atof(argv[5]):0.05;
  const char* initf = argc>6?argv[6]:"";
  if(initf[0]) read_sol(initf); else {
    int I,a,J,b,i=0,j;
    for(I=0;I<5;I++)for(a=0;a<4;a++){ j=0; for(J=0;J<5;J++)for(b=0;b<4;b++){ L[i][j]=((I+J)%5)*4+(a^b); j++; } i++; }
  }
  recompute_all();
  printf("init %d\n",total); fflush(stdout);
  int best=total;
  static int Lbest[N][N];
  memcpy(Lbest,L,sizeof(L));
  write_sol(out);
  double t0=now();
  long iters=0, sinceimp=0;
  double T=Tmax;
  long stag_limit = 400000;
  while(1){
    double el = now()-t0;
    if(el>tlimit) break;
    int r1=ir(N), r2=ir(N);
    if(r1==r2) continue;
    do_move(r1,r2,T,1);
    iters++; sinceimp++;
    if(total>best){ best=total; memcpy(Lbest,L,sizeof(L)); write_sol(out); sinceimp=0;
      printf("t=%.1f it=%ld score %d\n",el,iters,best); fflush(stdout); }
    if(sinceimp>stag_limit){
      /* restart from best with kick */
      memcpy(L,Lbest,sizeof(L)); recompute_all();
      int k=5+ir(20);
      for(int q=0;q<k;q++){ int a=ir(N),b=ir(N); if(a!=b) do_move(a<b?a:b,a<b?b:a,1e9,1); }
      sinceimp=0;
      T=Tmax;
    } else {
      T = Tmin + (Tmax-Tmin)*exp(-el/(tlimit*0.25));
    }
  }
  printf("final best %d iters %ld\n",best,iters);
  return 0;
}
