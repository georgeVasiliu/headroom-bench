#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
int W,H;
int PL[8][7][2], NO;
// placements
typedef struct { uint64_t m; int x,y,o; } Pc;
Pc pc[200000]; int npc=0;
int start[2500], cntp[2500];
long long nodes=0, sols=0;
int limit=1;
int solx[400],soly[400],solo[400], nsol=0;
int found=0;
int maxpieces;
void dfs(uint64_t *row, int pieces){
  nodes++;
  if(nodes>200000000LL) return;
  // find first empty
  int r=-1;
  for(int y=0;y<H;y++){ uint64_t full = (W==64)?~0ULL:((1ULL<<W)-1); if(row[y]!=full){r=y;break;} }
  if(r<0){ sols++; if(sols>=limit) found=1; return; }
  uint64_t full = (W==64)?~0ULL:((1ULL<<W)-1);
  uint64_t free_ = (~row[r]) & full;
  int c = __builtin_ctzll(free_);
  int idx=r*W+c;
  for(int k=start[idx];k<start[idx]+cntp[idx];k++){
    Pc p=pc[k];
    int ok=1;
    // check each row overlap
    for(int dy=0;dy<8 && ok;dy++){
      uint64_t rm = (p.m>>(dy*8))&0xFF;
      if(rm && (row[r+dy]&rm)) ok=0;
    }
    if(!ok) continue;
    for(int dy=0;dy<8;dy++){ uint64_t rm=(p.m>>(dy*8))&0xFF; row[r+dy]|=rm; }
    solx[pieces]=p.x; soly[pieces]=p.y; solo[pieces]=p.o;
    dfs(row,pieces+1);
    for(int dy=0;dy<8;dy++){ uint64_t rm=(p.m>>(dy*8))&0xFF; row[r+dy]&=~rm; }
    if(found) return;
  }
}
int main(int argc,char**argv){
  W=atoi(argv[1]); H=atoi(argv[2]); limit=argc>3?atoi(argv[3]):1;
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
        int a[7]; for(int i=0;i<7;i++)a[i]=t[i][1]*8+t[i][0];
        for(int i=0;i<7&&same;i++){int fnd=0; for(int j=0;j<7;j++) if(a[i]==seen[s][j][1]*8+seen[s][j][0]) fnd=1; if(!fnd)same=0;}
        if(same)dup=1; }
      if(!dup){ for(int i=0;i<7;i++){seen[NO][i][0]=t[i][0];seen[NO][i][1]=t[i][1];} NO++;}
    }
  }
  fprintf(stderr,"orientations %d\n",NO);
  for(int o=0;o<NO;o++){
    int mw=0,mh=0;
    for(int i=0;i<7;i++){if(seen[o][i][0]>mw)mw=seen[o][i][0]; if(seen[o][i][1]>mh)mh=seen[o][i][1];}
    for(int oy=0;oy+mh<H;oy++) for(int ox=0;ox+mw<W;ox++){
      uint64_t m=0; int mn=100000;
      for(int i=0;i<7;i++){int x=ox+seen[o][i][0],y=oy+seen[o][i][1]; int id=y*W+x; m|=1ULL<<(y*8+x); if(id<mn)mn=id;}
      pc[npc].m=m; pc[npc].x=ox; pc[npc].y=oy; pc[npc].o=o; npc++;
    }
  }
  for(int i=0;i<W*H;i++) cntp[i]=0;
  // bucket by lowest cell
  int *bidx=malloc(sizeof(int)*npc);
  for(int i=0;i<npc;i++){ int m=100000; uint64_t mm=pc[i].m; for(int y=0;y<8;y++){uint64_t rm=(mm>>(y*8))&0xFF; if(rm){int c=__builtin_ctzll(rm); if(y*W+c<m)m=y*W+c;}} bidx[i]=m; cntp[m]++; }
  int acc=0; for(int i=0;i<W*H;i++){start[i]=acc;acc+=cntp[i];}
  Pc *tmp=malloc(sizeof(Pc)*npc); int *pos=malloc(sizeof(int)*W*H);
  acc=0; for(int i=0;i<W*H;i++){pos[i]=acc;acc+=cntp[i];}
  for(int i=0;i<npc;i++){ tmp[pos[bidx[i]]++]=pc[i]; }
  for(int i=0;i<npc;i++) pc[i]=tmp[i];
  uint64_t *row=calloc(64,sizeof(uint64_t));
  dfs(row,0);
  fprintf(stderr,"nodes %lld sols %lld\n",nodes,sols);
  printf("%s %dx%d : sols=%lld nodes=%lld\n", sols>=limit?"TILABLE":"NO", W,H,sols,nodes);
  return 0;
}
