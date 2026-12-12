#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static int x[N+1];
static int A[N+1][N+1];
static long long g[N+1];
static long long E, bestE;
static unsigned long long rs;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double urand(){ return (rnd()>>11)*(1.0/9007199254740992.0); }
static char bestx[N+2];
static void savebest(){
  if(E<bestE){bestE=E; for(int i=1;i<=N;i++) bestx[i]= x[i]>0?'+':'-';
    FILE*f=fopen("/work/best.txt","w"); fwrite(bestx+1,1,N,f); fputc('\n',f); fclose(f);}
}
static void buildA(){
  memset(A,0,sizeof(A));
  for(int d=1;d<=N;d++){ int L=N/d;
    for(int i=1;i<=L;i++) for(int k=i;k<=L;k++){ A[i*d][k*d] += L-k+1; }
  }
}
static void initg(){
  for(int j=1;j<=N;j++){ long long s=0; int*r=A[j]; for(int k=1;k<=N;k++) s+=(long long)r[k]*x[k]; g[j]=s; }
  E=0; for(int j=1;j<=N;j++) E+=(long long)x[j]*g[j];
}
static inline void flip(int j){ long long d = -4LL*x[j]*g[j] + 4LL*A[j][j]; int*xj=A[j]?NULL:NULL; (void)xj;
  E+=d; x[j]=-x[j]; int*row=A[j]; for(int k=1;k<=N;k++) if(row[k]) g[k]+=2LL*x[j]*row[k];
  /* careful: x[j] already flipped; delta_x = -2*old = +2*new -> g_k += A_kj*delta_x = -2*x_old*A = +2*x_new*A */
}
static void onedescent(){ /* steepest 1-opt */
  while(1){ long long bd=0; int bj=-1;
    for(int j=1;j<=N;j++){ long long d=-4LL*x[j]*g[j]+4LL*A[j][j]; if(d<bd){bd=d;bj=j;} }
    if(bj<0) break; flip(bj); savebest();
  }
}
static int twoopt(){ /* best 2-flip; returns 1 if applied */
  long long bd=0; int bj=-1,bk=-1;
  long long *dl=malloc(sizeof(long long)*(N+1));
  for(int j=1;j<=N;j++) dl[j]=-4LL*x[j]*g[j]+4LL*A[j][j];
  for(int j=1;j<=N;j++){ long long dj=dl[j]; int*r=A[j]; int xj=x[j];
    for(int k=j+1;k<=N;k++){ long long d=dj+dl[k]+8LL*xj*x[k]*r[k]; if(d<bd){bd=d;bj=j;bk=k;} } }
  free(dl);
  if(bj<0) return 0;
  flip(bj); flip(bk); savebest(); return 1;
}
static int blockopt(int s){ /* exact optimize on random block of size s */
  int S[32]; int used[N+1]; memset(used,0,sizeof(used));
  for(int i=0;i<s;i++){ int j; do{ j=1+(int)(rnd()%N);}while(used[j]); used[j]=1; S[i]=j; }
  /* local matrix and field */
  int B[32][32]; long long h[32];
  for(int i=0;i<s;i++){ for(int k=0;k<s;k++) B[i][k]=A[S[i]][S[k]];
    h[i]= g[S[i]] - (long long)A[S[i]][S[i]]*x[S[i]]; /* sum over k not in S */
    /* but g includes all; subtract self and in-block contributions */
    for(int k=0;k<s;k++) if(k!=i) h[i]-= (long long)A[S[i]][S[k]]*x[S[k]];
  }
  long long bestv=0; int bestmask=0; int first=1;
  int total=1<<s;
  int cur[32]; for(int i=0;i<s;i++) cur[i]=x[S[i]];
  for(int mask=0;mask<total;mask++){
    long long f=0;
    for(int i=0;i<s;i++){ int xi= ((mask>>i)&1)? -cur[i] : cur[i];
      f+=2LL*h[i]*xi; for(int k=i;k<s;k++){ int xk=((mask>>k)&1)? -cur[k]:cur[k]; if(k==i) f+= (long long)B[i][i]; else f+= 2LL*B[i][k]*xi*xk; } }
    if(first){bestv=f;first=0;} else if(f<bestv){ bestv=f; bestmask=mask; }
  }
  { /* recompute f at mask 0 to compare */ }
  if(bestmask==0) return 0;
  for(int i=0;i<s;i++) if((bestmask>>i)&1) flip(S[i]);
  savebest(); return 1;
}
int main(int argc,char**argv){
  double secs=atof(argv[1]); rs=strtoull(argv[2],0,10)*2654435761ULL+7; if(!rs)rs=88172645463325252ULL;
  int blk=atoi(argv[3]); /* block size */
  buildA();
  /* init */
  if(argc>4){ FILE*f=fopen(argv[4],"r"); int c,k=1; while((c=fgetc(f))!=EOF&&k<=N){ if(c=='+'){x[k++]=1;} else if(c=='-'){x[k++]=-1;} } fclose(f); }
  else { for(int i=1;i<=N;i++){int t=i,s2=0; while(t){s2^=t&1;t>>=1;} x[i]=s2?-1:1;} }
  initg(); bestE=E; for(int i=1;i<=N;i++) bestx[i]=x[i]>0?'+':'-';
  FILE*f=fopen("/work/best.txt","w"); fwrite(bestx+1,1,N,f); fputc('\n',f); fclose(f);
  clock_t t0=clock(); double el=0;
  while(el<secs){
    onedescent();
    while(twoopt()) onedescent();
    for(int it=0;it<40;it++){ if(blockopt(blk)) onedescent(); }
    /* perturb: random flips */
    int kfl=2+(int)(rnd()%6);
    for(int i=0;i<kfl;i++) flip(1+(int)(rnd()%N));
    el=(double)(clock()-t0)/CLOCKS_PER_SEC;
  }
  fprintf(stderr,"best=%lld\n",bestE); return 0;
}
