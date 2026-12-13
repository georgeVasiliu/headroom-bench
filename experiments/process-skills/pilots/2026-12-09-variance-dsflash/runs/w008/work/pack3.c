#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 47
#define NC (N*N)
int shapes[8][7][2]; int ns=0;
int pl[20000][10]; int np=0;
int pcov[NC][400]; int ncov[NC];
int grid[NC];
/* piece store */
int por[3000],pox[3000],poy[3000],palive[3000];
int freeids[3000],nfree=0,nPieces=0,nAlive=0;
int removed[3000],nrem=0, added[3000],nadd=0;
int rdat[3000][3];
unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static inline int rndint(int n){ return (int)(rnd()%(unsigned)n);}
void buildshapes(){
 int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
 int c[7][2]; memcpy(c,P,sizeof(P));
 for(int r=0;r<4;r++){
  for(int i=0;i<7;i++){int x=c[i][0],y=c[i][1];c[i][0]=y;c[i][1]=-x;}
  for(int m=0;m<2;m++){
   int t[7][2]; int mx=99,my=99;
   for(int i=0;i<7;i++){t[i][0]=m?-c[i][0]:c[i][0];t[i][1]=c[i][1];if(t[i][0]<mx)mx=t[i][0];if(t[i][1]<my)my=t[i][1];}
   for(int i=0;i<7;i++){t[i][0]-=mx;t[i][1]-=my;}
   int dup=0;
   for(int k=0;k<ns&&!dup;k++){int same=1;for(int i=0;i<7;i++){int f=0;for(int j=0;j<7;j++)if(shapes[k][j][0]==t[i][0]&&shapes[k][j][1]==t[i][1]){f=1;break;}if(!f){same=0;break;}}if(same)dup=1;}
   if(!dup){for(int i=0;i<7;i++){shapes[ns][i][0]=t[i][0];shapes[ns][i][1]=t[i][1];}ns++;}
  }
 }
}
void buildplacements(){
 for(int s=0;s<ns;s++){
  int w=0,h=0; for(int i=0;i<7;i++){if(shapes[s][i][0]>w)w=shapes[s][i][0];if(shapes[s][i][1]>h)h=shapes[s][i][1];}
  for(int ox=0;ox+w<N;ox++)for(int oy=0;oy+h<N;oy++){
   int cells[7];
   for(int i=0;i<7;i++){int x=ox+shapes[s][i][0],y=oy+shapes[s][i][1];cells[i]=y*N+x;}
   pl[np][0]=s;pl[np][1]=ox;pl[np][2]=oy;
   for(int i=0;i<7;i++)pl[np][3+i]=cells[i];
   for(int i=0;i<7;i++)pcov[cells[i]][ncov[cells[i]]++]=np;
   np++;
  }
 }
}
static inline int addPiece(int s,int ox,int oy){
 int id; if(nfree) id=freeids[--nfree]; else id=nPieces++;
 por[id]=s;pox[id]=ox;poy[id]=oy;palive[id]=1;
 int w=0,h=0; for(int i=0;i<7;i++){if(shapes[s][i][0]>w)w=shapes[s][i][0];if(shapes[s][i][1]>h)h=shapes[s][i][1];}
 (void)w;(void)h;
 for(int i=0;i<7;i++){int x=ox+shapes[s][i][0],y=oy+shapes[s][i][1];grid[y*N+x]=id+1;}
 nAlive++; return id;
}
static inline void removePiece(int id){
 int s=por[id],ox=pox[id],oy=poy[id];
 for(int i=0;i<7;i++){int x=ox+shapes[s][i][0],y=oy+shapes[s][i][1];grid[y*N+x]=0;}
 palive[id]=0; freeids[nfree++]=id; nAlive--;
}
int ordbuf[NC];
int bestSol[400][3]; int nBestSol=0;
int main(int argc,char**argv){
 double tl=atof(argv[1]);
 rs = argc>2? strtoull(argv[2],0,10):88172645463325252ULL;
 buildshapes(); buildplacements();
 fprintf(stderr,"ns=%d np=%d\n",ns,np);
 memset(grid,0,sizeof(grid));
 /* initial greedy random */
 for(int i=0;i<NC;i++)ordbuf[i]=i;
 for(int i=NC-1;i>0;i--){int j=rndint(i+1);int t=ordbuf[i];ordbuf[i]=ordbuf[j];ordbuf[j]=t;}
 for(int k=0;k<NC;k++){int c=ordbuf[k];if(grid[c])continue;int nc=ncov[c];int st=rndint(nc);
  for(int z=0;z<nc;z++){int p=pcov[c][(st+z)%nc];int ok=1;for(int i=3;i<10;i++)if(grid[pl[p][i]]){ok=0;break;}
   if(ok){addPiece(pl[p][0],pl[p][1],pl[p][2]);break;}}}
 int best=nAlive;
 fprintf(stderr,"init %d\n",nAlive);
 clock_t t0=clock(); long long it=0;
 int winlo=6,winhi=14; long long lastimp=0;
 while(1){
  it++;
  if((it&31)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>tl)break;
  /* pick random cell */
  int cx=rndint(N),cy=rndint(N);
  int wh=winlo+rndint(winhi-winlo+1);
  int x0=cx-rndint(wh), y0=cy-rndint(wh);
  int x1=x0+wh, y1=y0+wh;
  if(x0<0)x0=0; if(y0<0)y0=0; if(x1>N)x1=N; if(y1>N)y1=N;
  nrem=0;nadd=0;
  for(int y=y0;y<y1;y++)for(int x=x0;x<x1;x++){int id=grid[y*N+x];
   if(id){id--; if(palive[id]){rdat[nrem][0]=por[id];rdat[nrem][1]=pox[id];rdat[nrem][2]=poy[id];removed[nrem++]=id; removePiece(id);}}}
  /* refill: gather empty cells in window, random order */
  int m=0;
  for(int y=y0;y<y1;y++)for(int x=x0;x<x1;x++) if(!grid[y*N+x]) ordbuf[m++]=y*N+x;
  for(int i=m-1;i>0;i--){int j=rndint(i+1);int t=ordbuf[i];ordbuf[i]=ordbuf[j];ordbuf[j]=t;}
  for(int k=0;k<m;k++){int c=ordbuf[k];if(grid[c])continue;int nc=ncov[c];int st=rndint(nc);
   for(int z=0;z<nc;z++){int p=pcov[c][(st+z)%nc];int ok=1;for(int i=3;i<10;i++)if(grid[pl[p][i]]){ok=0;break;}
    if(ok){added[nadd++]=addPiece(pl[p][0],pl[p][1],pl[p][2]);break;}}}
  if(it-lastimp>200000 && nBestSol>0){
    /* restore best and kick */
    memset(grid,0,sizeof(grid)); nfree=0;nPieces=0;nAlive=0;
    for(int i=0;i<nBestSol;i++) addPiece(bestSol[i][0],bestSol[i][1],bestSol[i][2]);
    int kx=rndint(N),ky=rndint(N); int kwh=10+rndint(10);
    int a0=kx-rndint(kwh),b0=ky-rndint(kwh); if(a0<0)a0=0;if(b0<0)b0=0;
    int a1=a0+kwh,b1=b0+kwh; if(a1>N)a1=N;if(b1>N)b1=N;
    for(int y=b0;y<b1;y++)for(int x=a0;x<a1;x++){int id=grid[y*N+x];if(id){id--;if(palive[id])removePiece(id);}}
    int m2=0;
    for(int y=b0;y<b1;y++)for(int x=a0;x<a1;x++) if(!grid[y*N+x]) ordbuf[m2++]=y*N+x;
    for(int i=m2-1;i>0;i--){int j=rndint(i+1);int t=ordbuf[i];ordbuf[i]=ordbuf[j];ordbuf[j]=t;}
    for(int k=0;k<m2;k++){int c=ordbuf[k];if(grid[c])continue;int nc=ncov[c];int st=rndint(nc);
     for(int z=0;z<nc;z++){int p=pcov[c][(st+z)%nc];int ok=1;for(int i=3;i<10;i++)if(grid[pl[p][i]]){ok=0;break;}
      if(ok){addPiece(pl[p][0],pl[p][1],pl[p][2]);break;}}}
    lastimp=it; nrem=0;nadd=0;
    continue;
  }
  int newn=nAlive;
  int oldn=newn-nadd+nrem;
  if(newn>=oldn){
   if(newn>best){lastimp=it;best=newn;fprintf(stderr,"it %lld best %d\n",it,best);
    nBestSol=0;
    for(int i=0;i<nPieces;i++) if(palive[i]){bestSol[nBestSol][0]=por[i];bestSol[nBestSol][1]=pox[i];bestSol[nBestSol][2]=poy[i];nBestSol++;}
    FILE*f=fopen("best.txt","w");
    for(int i=0;i<nPieces;i++) if(palive[i]) fprintf(f,"%d %d %d\n",por[i],pox[i],poy[i]);
    fclose(f);}
  } else {
   /* revert */
   for(int i=0;i<nadd;i++) removePiece(added[i]);
   for(int i=0;i<nrem;i++) addPiece(rdat[i][0],rdat[i][1],rdat[i][2]);
  }
 }
 fprintf(stderr,"done it=%lld best=%d alive=%d\n",it,best,nAlive);
 if(argc>3){
  FILE*f=fopen(argv[3],"w");
  for(int i=0;i<nBestSol;i++){int s0=bestSol[i][0],ox=bestSol[i][1],oy=bestSol[i][2];
   for(int j=0;j<7;j++){int x=ox+shapes[s0][j][0],y=oy+shapes[s0][j][1];fprintf(f,"%d %d%c",x,y,j==6?'\n':' ');}}
  fclose(f);
 }
 return 0;
}
