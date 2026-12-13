#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)
#define MAXB (2*N+16)

int nbr[N][6];
int pos[N];
int cnt[N];
int buf[MAXB];
int h,t,L;

/* backup */
int posB[N]; int cntB[N]; int bufB[MAXB]; int hB,tB,LB;
int bestPath[N]; int bestL=0;

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd64(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int n){return (int)(rnd64()%(unsigned long long)n);}

static double now_s(){struct timespec ts;clock_gettime(CLOCK_MONOTONIC,&ts);return ts.tv_sec+1e-9*ts.tv_nsec;}

void build(){
  int id=0;
  int dims[3]={NX,NY,NZ};
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=(x*NY+y)*NZ+z;
    int c[3]={x,y,z};
    int k=0;
    for(int d=0;d<3;d++)for(int s=-1;s<=1;s+=2){
      int w[3]={c[0],c[1],c[2]};
      w[d]=(w[d]+s+dims[d])%dims[d];
      nbr[v][k++]=(w[0]*NY+w[1])*NZ+w[2];
    }
  }
  (void)id;
}

static inline void addv(int side,int v){
  if(side==0){ h--; buf[h]=v; }
  else { t++; buf[t]=v; }
  pos[v]= (side==0)? h : t;
  L++;
  for(int j=0;j<6;j++) cnt[nbr[v][j]]++;
}
static inline void remv(int side){
  int v = side? buf[t] : buf[h];
  pos[v]=-1; L--;
  for(int j=0;j<6;j++) cnt[nbr[v][j]]--;
  if(side) t--; else h++;
}

int candbuf[6];
static inline int getcand(int side){
  int u = side? buf[t]:buf[h];
  int nc=0;
  for(int i=0;i<6;i++){int v=nbr[u][i]; if(pos[v]<0 && cnt[v]==1) candbuf[nc++]=v;}
  return nc;
}

/* extend one vertex on given side; mode 0 random, 1 warnsdorff */
static inline int ext1(int side,int mode){
  int nc=getcand(side);
  if(!nc) return 0;
  int pick;
  if(mode==0){ pick=candbuf[rndi(nc)]; }
  else{
    int best=99,bc=0,ba[6];
    for(int i=0;i<nc;i++){
      int v=candbuf[i]; int c=0;
      for(int j=0;j<6;j++){int w=nbr[v][j]; if(pos[w]<0&&cnt[w]==0) c++;}
      if(c<best){best=c;bc=0;ba[bc++]=v;} else if(c==best) ba[bc++]=v;
    }
    pick=ba[rndi(bc)];
  }
  addv(side,pick);
  return 1;
}

void grow(int mode){
  while(1){
    int n0 = getcand(0);
    int nc0=n0;
    int c0[6]; memcpy(c0,candbuf,sizeof(int)*nc0);
    int n1 = getcand(1);
    int nc1=n1;
    int c1[6]; memcpy(c1,candbuf,sizeof(int)*nc1);
    if(!nc0 && !nc1) break;
    int side;
    if(!nc0) side=1; else if(!nc1) side=0;
    else side = (rndi(2))?1:0;
    int nc = side? nc1:nc0;
    int *cand = side? c1:c0;
    int pick;
    if(mode==0){ pick=cand[rndi(nc)]; }
    else{
      int best=99,bc=0,ba[6];
      for(int i=0;i<nc;i++){
        int v=cand[i]; int c=0;
        for(int j=0;j<6;j++){int w=nbr[v][j]; if(pos[w]<0&&cnt[w]==0) c++;}
        if(c<best){best=c;bc=0;ba[bc++]=v;} else if(c==best) ba[bc++]=v;
      }
      pick=ba[rndi(bc)];
    }
    addv(side,pick);
  }
}

void reset(){
  for(int i=0;i<N;i++){pos[i]=-1;cnt[i]=0;}
  h=N; t=N-1; L=0;
}

void savestate(){ memcpy(posB,pos,sizeof(pos)); memcpy(cntB,cnt,sizeof(cnt)); memcpy(bufB,buf,sizeof(buf)); hB=h;tB=t;LB=L; }
void loadstate(){ memcpy(pos,posB,sizeof(pos)); memcpy(cnt,cntB,sizeof(cnt)); memcpy(buf,bufB,sizeof(buf)); h=hB;t=tB;L=LB; }

void savebest(){ bestL=L; for(int i=0;i<L;i++) bestPath[i]=buf[h+i]; }

void writebest(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<bestL;i++){
    int v=bestPath[i]; int z=v%NZ; int r=v/NZ; int y=r%NY; int x=r/NY;
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
}

int main(int argc,char**argv){
  double tlim = argc>1? atof(argv[1]) : 10.0;
  const char*outf = argc>2? argv[2] : "best.txt";
  rs = argc>3? strtoull(argv[3],0,10) : 88172645463325252ULL;
  build();
  double t0=now_s();
  int iter=0;
  while(1){
    double el=now_s()-t0;
    if(el>tlim) break;
    /* restart */
    reset();
    int start=rndi(N);
    addv(1,start);
    grow( (iter&1)?1:0 );
    if(L>bestL){ savebest(); }
    int stall=0;
    int maxstall= 200 + rndi(400);
    while(stall<maxstall){
      iter++;
      el=now_s()-t0; if(el>tlim) break;
      savestate();
      int oldL=L;
      int side=rndi(2);
      int maxr = L/2; if(maxr<1) maxr=1;
      int r = 1 + rndi(maxr);
      if(r>L) r=L;
      for(int i=0;i<r;i++) remv(side);
      grow( (rndi(3)==0)?0:1 );
      if(L>bestL){ savebest(); }
      if(L>=oldL){ if(L>oldL) stall=0; else stall++; }
      else { loadstate(); stall++; }
    }
  }
  writebest(outf);
  printf("best %d\n",bestL);
  return 0;
}
