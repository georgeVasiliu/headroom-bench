#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N 504
#define MAXRUN 400
static const int dy[4]={1,7,0,0}, dz[4]={0,0,1,8};

static int U[NY][NZ];
static int vpath[N];
static int L;
static int bestlen; static int bestv[N];
static int curline[MAXRUN], curx0[MAXRUN], curdir[MAXRUN], curlen[MAXRUN]; static int nruns;
static int bline[MAXRUN], bx0[MAXRUN], bdir[MAXRUN], blen[MAXRUN]; static int bnruns;
static unsigned long long rs;
static double tlimit; static struct timespec t0;
static long long nodes, budget;
static int greedyw=1000, unusedbonus=0, rndamp=1000, mw=0, fw=1;

static inline unsigned rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>16); }
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return (t.tv_sec-t0.tv_sec)+1e-9*(t.tv_nsec-t0.tv_nsec); }
static inline int vidx(int x,int y,int z){ return (x*NY+y)*NZ+z; }

static void savebest(void){
  FILE*f=fopen("/work/best.txt","w");
  for(int i=0;i<bestlen;i++){ int v=bestv[i]; int x=v/(NY*NZ), r=v%(NY*NZ), y=r/NZ, z=r%NZ; fprintf(f,"%d %d %d\n",x,y,z); }
  fclose(f);
}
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
static void commitbest(void){
  bestlen=L; memcpy(bestv,vpath,sizeof(int)*L); bnruns=nruns;
  memcpy(bline,curline,sizeof(int)*nruns); memcpy(bx0,curx0,sizeof(int)*nruns);
  memcpy(bdir,curdir,sizeof(int)*nruns); memcpy(blen,curlen,sizeof(int)*nruns);
  savebest();
}
static void dfs(int py,int pz,int xe){
  if(L>bestlen) commitbest();
  if(nodes>budget) return;
  for(int t=0;t<4;t++){
    int ny=(py+dy[t])%8, nz=(pz+dz[t])%9;
    for(int di=0;di<2;di++){
      int d = di? 6:1;
      int prevx=-1;
      for(int j=0;j<6;j++){
        int x=(xe+d*j)%7;
        if(!valid(ny,nz,x,py,pz,xe,prevx)) break;
        U[ny][nz] |= 1<<x; vpath[L++]=vidx(x,ny,nz); nodes++;
        if(j==0){ curline[nruns]=ny*NZ+nz; curx0[nruns]=xe; curdir[nruns]=d; curlen[nruns]=1; nruns++; }
        else curlen[nruns-1]=j+1;
        dfs(ny,nz,x);
        if(j==0) nruns--; else curlen[nruns-1]=j;
        U[ny][nz] &= ~(1<<x); L--;
        prevx=x;
        if(nodes>budget) return;
      }
    }
  }
}
static void replay(void){
  memset(U,0,sizeof(U)); L=0; nruns=bnruns;
  memcpy(curline,bline,sizeof(int)*bnruns); memcpy(curx0,bx0,sizeof(int)*bnruns);
  memcpy(curdir,bdir,sizeof(int)*bnruns); memcpy(curlen,blen,sizeof(int)*bnruns);
  for(int i=0;i<bnruns;i++){
    int y=curline[i]/NZ, z=curline[i]%NZ, x=curx0[i], d=curdir[i];
    for(int j=0;j<curlen[i];j++){ U[y][z]|=1<<x; vpath[L++]=vidx(x,y,z); x=(x+d)%7; }
  }
}
/* greedy from current state (py,pz,xe) */
static int greedy_step(int py,int pz,int xe){
  int bny=0,bnz=0,bd=0,bk=0; double bs=-1e18; int found=0;
  for(int t=0;t<4;t++){
    int ny=(py+dy[t])%8, nz=(pz+dz[t])%9;
    for(int di=0;di<2;di++){
      int d=di?6:1; int prevx=-1; int cnt=0; int wasempty=(U[ny][nz]==0);
      for(int j=0;j<6;j++){
        int x=(xe+d*j)%7;
        if(!valid(ny,nz,x,py,pz,xe,prevx)) break;
        U[ny][nz]|=1<<x; cnt++; prevx=x;
        double s=j*greedyw;
        int free=0;
        for(int q=0;q<4;q++){
          int my=(ny+dy[q])%8, mz=(nz+dz[q])%9;
          if(my==py&&mz==pz) continue;
          int mask=U[my][mz];
          for(int xx=0;xx<7;xx++) if(!((mask>>xx)&1)) free++;
        }
        s+=fw*free;
        if(unusedbonus && wasempty) s+=unusedbonus;
        if(mw){ int dd=j-3; if(dd<0) dd=-dd; s-=mw*dd; }
        s+=(double)(rnd()%1000)/1000.0*rndamp;
        if(!found||s>bs){ bs=s; found=1; bny=ny; bnz=nz; bd=d; bk=j+1; }
      }
      for(int j=0;j<cnt;j++){ int x=(xe+d*j)%7; U[ny][nz]&=~(1<<x); }
    }
  }
  if(!found) return 0;
  for(int j=0;j<bk;j++){ int x=(xe+bd*j)%7; U[bny][bnz]|=1<<x; vpath[L++]=vidx(x,bny,bnz); }
  curline[nruns]=bny*NZ+bnz; curx0[nruns]=xe; curdir[nruns]=bd; curlen[nruns]=bk; nruns++;
  return 1;
}
int main(int argc,char**argv){
  unsigned seed=argc>1?(unsigned)strtoul(argv[1],0,10):1;
  tlimit=argc>2?atof(argv[2]):5.0;
  budget=argc>3?atoll(argv[3]):20000;
  greedyw=argc>4?atoi(argv[4]):1000;
  rndamp=argc>5?atoi(argv[5]):1000;
  mw=argc>6?atoi(argv[6]):0;
  fw=argc>7?atoi(argv[7]):1;
  unusedbonus=argc>8?atoi(argv[8]):0;
  rs=seed*2654435761ULL+88172645463325252ULL; if(!rs) rs=1;
  bestlen=0; bnruns=0;
  clock_gettime(CLOCK_MONOTONIC,&t0);
  /* phase 1: greedy restarts */
  long long it=0;
  double ph1=tlimit*0.15;
  while(now()<ph1){
    memset(U,0,sizeof(U)); L=0; nruns=0;
    int sy=rnd()%NY, sz=rnd()%NZ, sx=rnd()%7, d=(rnd()&1)?1:6, k=1+(int)(rnd()%6);
    curline[0]=sy*NZ+sz; curx0[0]=(sx+d)%7; curdir[0]=d; curlen[0]=k; nruns=1;
    for(int j=1;j<=k;j++){ int x=(sx+d*j)%7; U[sy][sz]|=1<<x; vpath[L++]=vidx(x,sy,sz); }
    int cy=sy,cz=sz,cx=(sx+d*k)%7;
    while(greedy_step(cy,cz,cx)){ cy=curline[nruns-1]/NZ; cz=curline[nruns-1]%NZ; cx=((curx0[nruns-1]+curdir[nruns-1]*(curlen[nruns-1]-1))%7+7)%7; }
    if(L>bestlen) commitbest();
    it++;
  }
  fprintf(stderr,"phase1 best %d iters %lld (%.2fs)\n",bestlen,it,now());
  /* phase 2: LNS with dfs from prefixes of best */
  long long lns=0;
  while(now()<tlimit){
    int r;
    unsigned q=rnd()%100;
    if(q<60) r=1+(int)(rnd()%8);
    else if(q<90) r=1+(int)(rnd()%(unsigned)(bnruns/2>1?bnruns/2:2));
    else r=1+(int)(rnd()%(unsigned)bnruns);
    if(r>bnruns) r=bnruns;
    /* random orientation: use best or reversed best */
    if(rnd()&1){ /* reverse run list */
      int tl[MAXRUN],tx[MAXRUN],td[MAXRUN],tn[MAXRUN];
      for(int i=0;i<bnruns;i++){
        int j=bnruns-1-i;
        tl[i]=bline[j]; int x0=bx0[j], d=bdir[j], ln=blen[j];
        tx[i]=((x0 + d*(ln-1))%7+7)%7; td[i]=(d==1)?6:1; tn[i]=ln;
      }
      memcpy(bline,tl,sizeof(int)*bnruns); memcpy(bx0,tx,sizeof(int)*bnruns);
      memcpy(bdir,td,sizeof(int)*bnruns); memcpy(blen,tn,sizeof(int)*bnruns);
    }
    replay();
    /* truncate r runs */
    int keep=bnruns-r;
    if(keep<1) keep=1;
    /* rebuild state with keep runs */
    bnruns=keep; replay();
    /* current end */
    int ly=curline[nruns-1]/NZ, lz=curline[nruns-1]%NZ;
    int xe=((curx0[nruns-1]+curdir[nruns-1]*(curlen[nruns-1]-1))%7+7)%7;
    nodes=0;
    dfs(ly,lz,xe);
    lns++;
  }
  fprintf(stderr,"final best %d lns %lld\n",bestlen,lns);
  savebest();
  return 0;
}
