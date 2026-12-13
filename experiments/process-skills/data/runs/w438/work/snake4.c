#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 504
static unsigned long long st;
static inline unsigned long long rnd(){ st^=st<<13; st^=st>>7; st^=st<<17; return st; }
static inline int ri(int n){ return (int)(rnd()%(unsigned)n); }
static inline double rd(){ return (rnd()>>11)*(1.0/9007199254740992.0); }

static int nb[N][6];
static char inS[N];
static int cnt[N];
int K=20; double T=0.35;
int arr[2*N+8];
int best[N]; int bestm=0;
static int H,M;

static int check(void){
  static char seen[N]; memset(seen,0,N);
  for(int i=0;i<M;i++){ if(seen[arr[H+i]]) return 0; seen[arr[H+i]]=1; }
  for(int v=0;v<N;v++) if((int)inS[v]!=seen[v]) return 0;
  for(int v=0;v<N;v++){int c=0; for(int i=0;i<6;i++) if(inS[nb[v][i]]) c++; if(c!=cnt[v]) return 0;}
  for(int i=0;i<M;i++){int v=arr[H+i],d=0; for(int j=0;j<6;j++) if(inS[nb[v][j]]) d++; if(d!=2 && !(M>1 && d==1)) return 0;}
  return 1;
}

static int chk(const char*stg){
  static char seen[N]; memset(seen,0,N);
  for(int i=0;i<M;i++){ if(seen[arr[H+i]]) {fprintf(stderr,"STAGE %s dup %d\n",stg,i); return 0;} seen[arr[H+i]]=1; }
  for(int v=0;v<N;v++) if((int)inS[v]!=seen[v]) {fprintf(stderr,"STAGE %s inS v=%d\n",stg,v); return 0;}
  return 1;
}
static void savebest(void){
  FILE*f=fopen("best.txt","w");
  for(int i=0;i<bestm;i++){int v=best[i];fprintf(f,"%d %d %d\n",v/72,(v%72)/9,v%9);}
  fclose(f);
}
static inline void addv(int v){ inS[v]=1; for(int i=0;i<6;i++) cnt[nb[v][i]]++; }
static inline void delv(int v){ inS[v]=0; for(int i=0;i<6;i++) cnt[nb[v][i]]--; }

static void grow(void){
  while(1){
    int e=ri(2);
    for(int tr=0;tr<2;tr++){
      int v = (e^tr)==0 ? arr[H] : arr[H+M-1];
      int cand[6],nc=0;
      for(int i=0;i<6;i++){int w=nb[v][i]; if(!inS[w]&&cnt[w]==1) cand[nc++]=w;}
      if(nc){ int w=cand[ri(nc)];
        if((e^tr)==0){ H--; arr[H]=w; } else { arr[H+M]=w; }
        M++; addv(w); goto next;
      }
    }
    return;
    next:;
  }
}
static void reset(void){
  for(int i=0;i<M;i++) delv(arr[H+i]);
  int s=ri(N); H=N+4; arr[H]=s; M=1; addv(s); grow();
}
int main(int argc,char**argv){
  st=12345;
  if(argc>1) st=atoll(argv[1]);
  if(argc>2) K=atoi(argv[2]);
  if(argc>3) T=atof(argv[3]);
  double TL=argc>4?atof(argv[4]):20.0;
  for(int x=0;x<7;x++)for(int y=0;y<8;y++)for(int z=0;z<9;z++){
    int v=x*72+y*9+z,c=0;
    int nx[6][3]={{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
    for(int i=0;i<6;i++){int a=(x+nx[i][0]+7)%7,b=(y+nx[i][1]+8)%8,cc=(z+nx[i][2]+9)%9; nb[v][c++]=a*72+b*9+cc;}
  }
  clock_t t0=clock();
  long long iters=0;
  memset(inS,0,sizeof inS); memset(cnt,0,sizeof cnt);
  reset();
  int tail[512];
  while((double)(clock()-t0)/CLOCKS_PER_SEC < TL){
    iters++;
    if(!check()){ fprintf(stderr,"BADSTART it=%lld M=%d\n",iters,M);
      static char seen[N]; memset(seen,0,N);
      for(int i=0;i<M;i++){ if(seen[arr[H+i]]) fprintf(stderr,"dup pos %d and %d\n",seen[arr[H+i]]-1,i); seen[arr[H+i]]=i+1; }
      for(int v=0;v<N;v++) if((int)inS[v]!=(seen[v]!=0)) fprintf(stderr,"inS mismatch v=%d inS=%d seen=%d\n",v,inS[v],seen[v]!=0);
      for(int v=0;v<N;v++){int c=0; for(int i=0;i<6;i++) if(inS[nb[v][i]]) c++; if(c!=cnt[v]) fprintf(stderr,"cnt mismatch v=%d cnt=%d real=%d\n",v,cnt[v],c);}
      for(int i=0;i<M;i++){int v=arr[H+i],d=0; for(int j=0;j<6;j++) if(inS[nb[v][j]]) d++; if(d!=2&&!(M>1&&d==1)) fprintf(stderr,"deg bad pos %d v=%d d=%d\n",i,v,d);}
      return 1; }
    if(M>bestm){ bestm=M; memcpy(best,arr+H,M*sizeof(int)); savebest(); fprintf(stderr,"best %d it %lld\n",bestm,iters); }
    if(rd()<0.5) for(int i=0;i<M/2;i++){int t=arr[H+i];arr[H+i]=arr[H+M-1-i];arr[H+M-1-i]=t;}
    int t=1+ri(K);
    fprintf(stderr,"it=%lld H=%d M=%d t=%d\n",iters,H,M,t);
    int h0=H, m0=M;
    if(t>=M){ reset(); continue; }
    for(int i=0;i<t;i++) tail[i]=arr[H+M-t+i];
    for(int i=0;i<t;i++) delv(arr[H+M-1-i]);
    M-=t;
    if(!chk("pre-grow")){fprintf(stderr,"H=%d M=%d t=%d h0=%d m0=%d\n",H,M,t,h0,m0); return 1;}
    grow();
    if(!chk("post-grow")) return 1;
    if(M>=m0) continue;
    if(rd()<exp(-(double)(m0-M)/T)) continue;
    while(H<h0){ delv(arr[H]); H++; M--; }
    while(M>m0-t){ delv(arr[H+M-1]); M--; }
    if(!chk("pre-restore")) return 1;
    for(int i=0;i<t;i++){ arr[H+M]=tail[i]; M++; addv(tail[i]); }
    if(!chk("post-restore")) return 1;
  }
  if(M>bestm){ bestm=M; memcpy(best,arr+H,M*sizeof(int)); savebest(); }
  fprintf(stderr,"final best %d iters %lld\n",bestm,iters);
  printf("%d\n",bestm);
  return 0;
}
