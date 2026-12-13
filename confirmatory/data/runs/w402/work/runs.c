#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N 504
static const int dy[4]={1,7,0,0}, dz[4]={0,0,1,8}; /* +1,-1 mod 8 ; +1,-1 mod 9 */

static int U[NY][NZ];       /* bitmask of used x in line (y,z) */
static int vpath[N];        /* path vertices in order */
static int L;
static int bestlen; static int bestv[N];
static unsigned long long rs;
static double tlimit; static struct timespec t0;
static long long nodes, budget;
static int greedyw; /* weight for lookahead in greedy */
static int mode;

static inline unsigned rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>16); }
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return (t.tv_sec-t0.tv_sec)+1e-9*(t.tv_nsec-t0.tv_nsec); }
static inline int vidx(int x,int y,int z){ return (x*NY+y)*NZ+z; }

static void savebest(void){
  FILE*f=fopen("/work/best.txt","w");
  for(int i=0;i<bestlen;i++){ int v=bestv[i]; int x=v/(NY*NZ), r=v%(NY*NZ), y=r/NZ, z=r%NZ; fprintf(f,"%d %d %d\n",x,y,z); }
  fclose(f);
}

/* check vertex x in line (ny,nz); prev line (py,pz) with share x=xe; prevx = previous vertex of current run in this line (or -1) */
static inline int valid(int ny,int nz,int x,int py,int pz,int xe,int prevx){
  int u=U[ny][nz];
  if(u>>x &1) return 0;
  int xm=(x+6)%7, xp=(x+1)%7;
  if(((u>>xm)&1) && xm!=prevx) return 0;
  if(((u>>xp)&1) && xp!=prevx) return 0;
  for(int t=0;t<4;t++){
    int my=(ny+dy[t])%8, mz=(nz+dz[t])%9;
    if((U[my][mz]>>x)&1){
      if(!(my==py && mz==pz && x==xe)) return 0;
    }
  }
  return 1;
}

static void dfs(int py,int pz,int xe,int depth){
  if(L>bestlen){ bestlen=L; memcpy(bestv,vpath,sizeof(int)*L); savebest(); }
  if(nodes>budget) return;
  if(depth>200) return;
  for(int t=0;t<4;t++){
    int ny=(py+dy[t])%8, nz=(pz+dz[t])%9;
    for(int di=0;di<2;di++){
      int d = di? 6:1;
      int prevx=-1;
      for(int j=1;j<=6;j++){
        int x=(xe + d*j)%7;
        if(!valid(ny,nz,x,py,pz,xe,prevx)) break;
        U[ny][nz] |= 1<<x; vpath[L++]=vidx(x,ny,nz); nodes++;
        dfs(ny,nz,x,depth+1);
        U[ny][nz] &= ~(1<<x); L--;
        prevx=x;
        if(nodes>budget) return;
      }
    }
  }
}

/* ---------- greedy ---------- */
/* enumerate all possible runs from (py,pz,xe); choose best by score; place; repeat */
static int bestrun[4]; /* ny,nz,d,k */
static int greedy_one(int py,int pz,int xe){
  int bny=0,bnz=0,bd=0,bk=0; double bs=-1e18; int found=0;
  for(int t=0;t<4;t++){
    int ny=(py+dy[t])%8, nz=(pz+dz[t])%9;
    for(int di=0;di<2;di++){
      int d = di? 6:1;
      int prevx=-1; int cnt=0;
      for(int j=1;j<=6;j++){
        int x=(xe+d*j)%7;
        if(!valid(ny,nz,x,py,pz,xe,prevx)) break;
        U[ny][nz] |= 1<<x; cnt++; prevx=x;
        double s = j*greedyw;
        int free=0;
        for(int q=0;q<4;q++){
          int my=(ny+dy[q])%8, mz=(nz+dz[q])%9;
          if(my==py&&mz==pz) continue;
          int mask=U[my][mz];
          for(int xx=0;xx<7;xx++) if(!((mask>>xx)&1)) free++;
        }
        s += free;
        s += (double)(rnd()%1000)/1000.0;
        if(!found || s>bs){ bs=s; found=1; bny=ny; bnz=nz; bd=d; bk=j; }
      }
      for(int j=1;j<=cnt;j++){ int x=(xe+d*j)%7; U[ny][nz] &= ~(1<<x); }
    }
  }
  if(!found) return 0;
  for(int j=1;j<=bk;j++){ int x=(xe+bd*j)%7; U[bny][bnz] |= 1<<x; vpath[L++]=vidx(x,bny,bnz); }
  bestrun[0]=bny; bestrun[1]=bnz; bestrun[2]=bd; bestrun[3]=bk;
  return 1;
}

int main(int argc,char**argv){
  unsigned seed=argc>1?(unsigned)strtoul(argv[1],0,10):1;
  tlimit=argc>2?atof(argv[2]):5.0;
  mode=argc>3?atoi(argv[3]):0;      /* 0 greedy restarts, 1 dfs */
  budget=argc>4?atoll(argv[4]):200000;
  greedyw=argc>5?atoi(argv[5]):1000;
  rs=seed*2654435761ULL+88172645463325252ULL; if(!rs) rs=1;
  bestlen=0;
  clock_gettime(CLOCK_MONOTONIC,&t0);
  long long it=0;
  while(now()<tlimit){
    memset(U,0,sizeof(U)); L=0;
    /* random start: pick random vertex, random direction run length */
    int sy=rnd()%NY, sz=rnd()%NZ, sx=rnd()%7;
    int d = (rnd()&1)?1:6;
    int k = 1 + (int)(rnd()%6);
    /* place initial run */
    int ok=1;
    for(int j=1;j<=k;j++){ int x=(sx+d*j)%7; U[sy][sz]|=1<<x; vpath[L++]=vidx(x,sy,sz); }
    (void)ok;
    if(mode==0){
      int cy=sy,cz=sz,cx=(sx+d*k)%7;
      while(now()<tlimit){
        int placed=greedy_one(cy,cz,cx);
        if(!placed) break;
        cy=bestrun[0]; cz=bestrun[1]; cx=(cx+bestrun[2]*bestrun[3])%7;
      }
      if(L>bestlen){ bestlen=L; memcpy(bestv,vpath,sizeof(int)*L); savebest(); }
    } else {
      nodes=0;
      dfs(sy,sz,(sx+d*k)%7,0);
      if(L>bestlen){ bestlen=L; memcpy(bestv,vpath,sizeof(int)*L); savebest(); }
    }
    it++;
    if(mode==0 && now()<tlimit){ /* also count */ }
  }
  fprintf(stderr,"best %d iters %lld\n",bestlen,it);
  savebest();
  return 0;
}
