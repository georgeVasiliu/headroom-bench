#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
int W,H;
int PL[8][7][2], NO;
int start[1024], *cpl=NULL;
int plx[40000],ply[40000],plo[40000],plc[40000][7];
int npl=0, acc_end=0;
long long nodes=0, nodelim=200000000LL;
int holes_allowed=0, holes_used=0;
uint64_t row[64], fullmask;
int found=0;
int solx[500],soly[500],solo[500];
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
void build(){
  genOrient();
  npl=0;
  for(int o=0;o<NO;o++){
    int mw=0,mh=0;
    for(int i=0;i<7;i++){if(PL[o][i][0]>mw)mw=PL[o][i][0]; if(PL[o][i][1]>mh)mh=PL[o][i][1];}
    for(int oy=0;oy+mh<H;oy++)for(int ox=0;ox+mw<W;ox++){
      plx[npl]=ox;ply[npl]=oy;plo[npl]=o;
      for(int i=0;i<7;i++)plc[npl][i]=(oy+PL[o][i][1])*W+ox+PL[o][i][0];
      npl++;
    }
  }
  int *cc=calloc(W*H,sizeof(int));
  for(int p=0;p<npl;p++)for(int i=0;i<7;i++)cc[plc[p][i]]++;
  int a=0; for(int c=0;c<W*H;c++){start[c]=a;a+=cc[c];} acc_end=a;
  cpl=malloc(sizeof(int)*a);
  int *pos=malloc(sizeof(int)*W*H);
  for(int c=0;c<W*H;c++)pos[c]=start[c];
  for(int p=0;p<npl;p++)for(int i=0;i<7;i++)cpl[pos[plc[p][i]]++]=p;
  free(cc);free(pos);
}
void dfs(int pieces){
  if(found) return;
  if(++nodes>nodelim) return;
  int r=-1,c=-1;
  for(int y=0;y<H;y++){ if(row[y]!=fullmask){r=y;c=__builtin_ctzll((~row[y])&fullmask);break;} }
  if(r<0){ found=1; printf("SOLVED pieces=%d holes=%d nodes=%lld\n",pieces,holes_used,nodes);
    FILE*f=fopen("/work/small_sol.txt","w");
    for(int i=0;i<pieces;i++){int o=solo[i];for(int j=0;j<7;j++)fprintf(f,"%d %d ",solx[i]+PL[o][j][0],soly[i]+PL[o][j][1]);fprintf(f,"\n");}
    fclose(f); return; }
  int idx=r*W+c;
  int s=start[idx]; int e=(idx+1<W*H)?start[idx+1]:acc_end;
  for(int k=s;k<e;k++){
    int p=cpl[k];
    int ok=1;
    for(int i=0;i<7;i++){int cell=plc[p][i]; if(row[cell/W]>>(cell%W)&1){ok=0;break;}}
    if(!ok)continue;
    for(int i=0;i<7;i++){int cell=plc[p][i]; row[cell/W]|=1ULL<<(cell%W);}
    solx[pieces]=plx[p];soly[pieces]=ply[p];solo[pieces]=plo[p];
    dfs(pieces+1);
    for(int i=0;i<7;i++){int cell=plc[p][i]; row[cell/W]&=~(1ULL<<(cell%W));}
    if(found)return;
  }
  if(holes_used<holes_allowed){
    holes_used++; row[r]|=1ULL<<c;
    dfs(pieces);
    row[r]&=~(1ULL<<c); holes_used--;
  }
}
int main(int argc,char**argv){
  W=atoi(argv[1]);H=atoi(argv[2]);holes_allowed=atoi(argv[3]);
  if(argc>4)nodelim=atoll(argv[4]);
  fullmask=(1ULL<<W)-1;
  build();
  for(int y=0;y<H;y++)row[y]=0;
  dfs(0);
  if(!found) printf("NO pieces with holes<=%d (nodes=%lld)\n",holes_allowed,nodes);
  return 0;
}
