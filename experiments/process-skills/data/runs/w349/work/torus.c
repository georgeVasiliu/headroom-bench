#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
int W,H,NC;
int PL[8][7][2], NO;
typedef struct { uint64_t m; int x,y,o; } Pc;
Pc pc[40000]; int npc=0;
int start[80], cntp[80];
long long nodes=0, sols=0; long long nodelim=200000000LL;
int solx[100],soly[100],solo[100];
int found=0; int limit=1;
void dfs(uint64_t occ, int pieces){
  if(found) return;
  if(++nodes>nodelim) return;
  uint64_t full = (NC==64)?~0ULL:((1ULL<<NC)-1);
  if(occ==full){ sols++; if(sols>=limit) found=1; return; }
  int c = __builtin_ctzll((~occ)&full);
  for(int k=start[c];k<start[c]+cntp[c];k++){
    if(occ & pc[k].m) continue;
    solx[pieces]=pc[k].x; soly[pieces]=pc[k].y; solo[pieces]=pc[k].o;
    dfs(occ|pc[k].m, pieces+1);
    if(found) return;
  }
}
int main(int argc,char**argv){
  W=atoi(argv[1]); H=atoi(argv[2]); NC=W*H; limit=argc>3?atoi(argv[3]):1;
  if(argc>4) nodelim=atoll(argv[4]);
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
      for(int s=0;s<NO && !dup;s++){ int same=1; 
        for(int i=0;i<7&&same;i++){int fnd=0; for(int j=0;j<7;j++) if(t[i][1]*8+t[i][0]==seen[s][j][1]*8+seen[s][j][0]) fnd=1; if(!fnd)same=0;}
        if(same)dup=1; }
      if(!dup){ for(int i=0;i<7;i++){seen[NO][i][0]=t[i][0];seen[NO][i][1]=t[i][1];} NO++;}
    }
  }
  for(int o=0;o<NO;o++){
    int mw=0,mh=0;
    for(int i=0;i<7;i++){if(seen[o][i][0]>mw)mw=seen[o][i][0]; if(seen[o][i][1]>mh)mh=seen[o][i][1];}
    if(mw>=W||mh>=H) continue;
    for(int oy=0;oy<H;oy++) for(int ox=0;ox<W;ox++){
      uint64_t m=0; int bad=0;
      for(int i=0;i<7;i++){int x=(ox+seen[o][i][0])%W,y=(oy+seen[o][i][1])%H; int id=y*W+x; if(m>>id&1)bad=1; m|=1ULL<<id;}
      if(bad) continue;
      pc[npc].m=m; pc[npc].x=ox; pc[npc].y=oy; pc[npc].o=o; npc++;
    }
  }
  for(int i=0;i<NC;i++) cntp[i]=0;
  int *bidx=malloc(4*npc);
  for(int i=0;i<npc;i++) bidx[i]=__builtin_ctzll(pc[i].m);
  for(int i=0;i<npc;i++) cntp[bidx[i]]++;
  int acc=0; for(int i=0;i<NC;i++){start[i]=acc;acc+=cntp[i];}
  Pc*tmp=malloc(sizeof(Pc)*npc); int pos[80]; acc=0; for(int i=0;i<NC;i++){pos[i]=acc;acc+=cntp[i];}
  for(int i=0;i<npc;i++) tmp[pos[bidx[i]]++]=pc[i];
  for(int i=0;i<npc;i++) pc[i]=tmp[i];
  dfs(0ULL,0);
  printf("%s %dx%d torus: sols=%lld nodes=%lld npc=%d\n", sols>=limit?"TILED":"NO", W,H,sols,nodes,npc);
  if(found){ int np2=NC/7; printf("pieces %d\n",np2); for(int i=0;i<np2;i++) printf("%d %d %d\n",solx[i],soly[i],solo[i]); }
  return 0;
}
