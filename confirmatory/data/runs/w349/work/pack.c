#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#define N 47
#define MAXP 400
int W=N,H=N;
int PL[8][7][2], NO;
typedef struct { int x,y,o; int ny; uint64_t rm[4]; int c[7]; } Pc;
Pc *pc; int npc=0;
int *start, *cntp;
uint64_t row[N];
int curx[MAXP], cury[MAXP], curo[MAXP];
int bestx[MAXP], besty[MAXP], besto[MAXP]; int bestn=0;
long long nodes=0, nodebudget=0;
int stopflag=0;
int RNGstate=12345;
static inline int rnd(){ RNGstate = RNGstate*1103515245+12345; return (RNGstate>>16)&0x7fff; }
int maxnodes=2000000000;
void dfs(int pieces){
  if(stopflag) return;
  if(++nodes>maxnodes){stopflag=1;return;}
  int r=-1;
  for(int y=0;y<H;y++){ if(row[y]!=((1ULL<<W)-1)){r=y;break;} }
  if(r<0){ if(pieces>bestn){ bestn=pieces; memcpy(bestx,curx,4*pieces);memcpy(besty,cury,4*pieces);memcpy(besto,curo,4*pieces);} return; }
  uint64_t full=(1ULL<<W)-1;
  int c=__builtin_ctzll((~row[r])&full);
  int idx=r*W+c;
  int s=start[idx], e=start[idx]+cntp[idx];
  int cnt=e-s;
  // random order
  static int buf[64];
  for(int i=0;i<cnt;i++) buf[i]=s+i;
  for(int i=cnt-1;i>0;i--){int j=rnd()%(i+1); int t=buf[i];buf[i]=buf[j];buf[j]=t;}
  for(int ii=0;ii<cnt;ii++){
    Pc*p=&pc[buf[ii]];
    int ok=1;
    for(int k=0;k<p->ny;k++) if(row[r+k]&p->rm[k]){ok=0;break;}
    if(!ok)continue;
    for(int k=0;k<p->ny;k++) row[r+k]|=p->rm[k];
    curx[pieces]=p->x;cury[pieces]=p->y;curo[pieces]=p->o;
    dfs(pieces+1);
    for(int k=0;k<p->ny;k++) row[r+k]&=~p->rm[k];
    if(stopflag) return;
  }
  if(pieces>bestn){ bestn=pieces; memcpy(bestx,curx,4*pieces);memcpy(besty,cury,4*pieces);memcpy(besto,curo,4*pieces);}
}
void genOrient(){
  int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int cur[7][2]; for(int i=0;i<7;i++){cur[i][0]=base[i][0];cur[i][1]=base[i][1];}
  int seen[8][7][2]; NO=0;
  for(int r=0;r<4;r++){
    if(r>0) for(int i=0;i<7;i++){int x=cur[i][0],y=cur[i][1];cur[i][0]=y;cur[i][1]=-x;}
    for(int f=0;f<2;f++){
      int t[7][2];
      for(int i=0;i<7;i++){t[i][0]= f? -cur[i][0]:cur[i][0]; t[i][1]=cur[i][1];}
      int mx=100,my=100;
      for(int i=0;i<7;i++){if(t[i][0]<mx)mx=t[i][0]; if(t[i][1]<my)my=t[i][1];}
      for(int i=0;i<7;i++){t[i][0]-=mx;t[i][1]-=my;}
      int dup=0;
      for(int s=0;s<NO&&!dup;s++){int same=1;
        for(int i=0;i<7&&same;i++){int fnd=0;for(int j=0;j<7;j++) if(t[i][1]*8+t[i][0]==seen[s][j][1]*8+seen[s][j][0]) fnd=1; if(!fnd)same=0;}
        if(same)dup=1;}
      if(!dup){for(int i=0;i<7;i++){seen[NO][i][0]=t[i][0];seen[NO][i][1]=t[i][1];}NO++;}
    }
  }
  memcpy(PL,seen,sizeof(PL));
}
void buildPlacements(){
  genOrient();
  int cap = 8*N*N;
  pc=malloc(sizeof(Pc)*cap); start=malloc(4*N*N); cntp=malloc(4*N*N);
  npc=0;
  for(int o=0;o<NO;o++){
    int mw=0,mh=0;
    for(int i=0;i<7;i++){if(PL[o][i][0]>mw)mw=PL[o][i][0]; if(PL[o][i][1]>mh)mh=PL[o][i][1];}
    for(int oy=0;oy+mh<H;oy++)for(int ox=0;ox+mw<W;ox++){
      Pc*p=&pc[npc]; p->x=ox;p->y=oy;p->o=o;p->ny=mh+1;
      for(int k=0;k<4;k++)p->rm[k]=0;
      for(int i=0;i<7;i++){int x=ox+PL[o][i][0],y=oy+PL[o][i][1]; p->rm[y-oy]|=1ULL<<x; p->c[i]=y*W+x;}
      npc++;
    }
  }
  // bucket by min cell
  for(int i=0;i<W*H;i++)cntp[i]=0;
  int*bidx=malloc(4*npc);
  for(int i=0;i<npc;i++){int m=1<<30;for(int k=0;k<pc[i].ny;k++){int cc=__builtin_ctzll(pc[i].rm[k]); if((pc[i].y+k)*W+cc<m)m=(pc[i].y+k)*W+cc;} bidx[i]=m;cntp[m]++;}
  int acc=0;for(int i=0;i<W*H;i++){start[i]=acc;acc+=cntp[i];}
  Pc*tmp=malloc(sizeof(Pc)*npc); int*pos=malloc(4*W*H);
  acc=0;for(int i=0;i<W*H;i++){pos[i]=acc;acc+=cntp[i];}
  for(int i=0;i<npc;i++)tmp[pos[bidx[i]]++]=pc[i];
  for(int i=0;i<npc;i++)pc[i]=tmp[i];
  free(tmp);free(bidx);free(pos);
}
int main(int argc,char**argv){
  int restarts = argc>1?atoi(argv[1]):1000;
  int nb = argc>2?atoi(argv[2]):5000;
  int seed = argc>3?atoi(argv[3]):12345;
  RNGstate=seed;
  buildPlacements();
  fprintf(stderr,"npc=%d NO=%d\n",npc,NO);
  for(int it=0;it<restarts;it++){
    for(int y=0;y<H;y++)row[y]=0;
    stopflag=0; nodes=0; maxnodes=nb;
    dfs(0);
    if(bestn>=315){break;}
  }
  printf("best=%d\n",bestn);
  // output solution
  FILE*f=fopen("/work/best_sol.txt","w");
  for(int i=0;i<bestn;i++){
    int o=besto[i];
    for(int j=0;j<7;j++) fprintf(f,"%d %d ",bestx[i]+PL[o][j][0],besty[i]+PL[o][j][1]);
    fprintf(f,"\n");
  }
  fclose(f);
  return 0;
}
