#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <time.h>
#define NB 47
#define NC (NB*NB)
#define MAXP 500
int W=NB,H=NB;
int shapes[8][7][2]; int ns;
int *pcells; int npl;
int plstart[NC+1]; int *plist;
int occ[NC];
int piececell[MAXP][7];
int freeslot[MAXP]; int nfree=0; int nslots=0;
unsigned long long rng;
static inline unsigned long long rnd(){ rng^=rng<<13; rng^=rng>>7; rng^=rng<<17; return rng; }
void build(void){
  int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int seen[8][7][2]; ns=0;
  for(int r=0;r<4;r++)for(int refl=0;refl<2;refl++){
    int cur[7][2];
    for(int i=0;i<7;i++){int x=base[i][0],y=base[i][1];
      for(int k=0;k<r;k++){int t=x;x=y;y=-t;}
      if(refl)x=-x;cur[i][0]=x;cur[i][1]=y;}
    int mx=100,mn=100;for(int i=0;i<7;i++){if(cur[i][0]<mx)mx=cur[i][0];if(cur[i][1]<mn)mn=cur[i][1];}
    int n2[7][2];for(int i=0;i<7;i++){n2[i][0]=cur[i][0]-mx;n2[i][1]=cur[i][1]-mn;}
    for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)if(n2[j][0]<n2[i][0]||(n2[j][0]==n2[i][0]&&n2[j][1]<n2[i][1])){int a=n2[i][0],b=n2[i][1];n2[i][0]=n2[j][0];n2[i][1]=n2[j][1];n2[j][0]=a;n2[j][1]=b;}
    int dup=0;for(int s=0;s<ns;s++){int same=1;for(int i=0;i<7;i++)if(seen[s][i][0]!=n2[i][0]||seen[s][i][1]!=n2[i][1]){same=0;break;}if(same){dup=1;break;}}
    if(!dup){memcpy(seen[ns],n2,sizeof(n2));ns++;}
  }
  for(int s=0;s<ns;s++)for(int i=0;i<7;i++){shapes[s][i][0]=seen[s][i][0];shapes[s][i][1]=seen[s][i][1];}
}
int cntcell[NC];
void genplacements(void){
  pcells=malloc(sizeof(int)*7*20000);
  memset(cntcell,0,sizeof(cntcell));
  static int tmp[20000*7]; npl=0;
  for(int s=0;s<ns;s++){
    int bw=0,bh=0;for(int i=0;i<7;i++){if(shapes[s][i][0]>bw)bw=shapes[s][i][0];if(shapes[s][i][1]>bh)bh=shapes[s][i][1];}
    for(int oy=0;oy+bh<H;oy++)for(int ox=0;ox+bw<W;ox++){
      for(int i=0;i<7;i++)tmp[npl*7+i]=(oy+shapes[s][i][1])*W+(ox+shapes[s][i][0]);
      for(int i=0;i<7;i++)cntcell[tmp[npl*7+i]]++;
      npl++;
    }
  }
  memcpy(pcells,tmp,sizeof(int)*7*npl);
  plstart[0]=0;for(int c=0;c<NC;c++)plstart[c+1]=plstart[c]+cntcell[c];
  plist=malloc(sizeof(int)*plstart[NC]);
  int *fill=malloc(sizeof(int)*NC);memset(fill,0,sizeof(int)*NC);
  for(int p=0;p<npl;p++)for(int i=0;i<7;i++){int c=pcells[p*7+i];plist[plstart[c]+fill[c]++]=p;}
  free(fill);
}
int stamp[NC]; int curstamp=0;
int rlist[400]; int nr;
int usedR[NC];
int freeR; int curR; int bestR; long long nodesR; long long nodeLim;
int bestAssign[60][7]; int curAssign[60][7];
int *greedyOrder;
void dfsR(int i){
  if(++nodesR>nodeLim) return;
  if(curR + freeR/7 <= bestR) return;
  if(i>=nr){ if(curR>bestR){bestR=curR;memcpy(bestAssign,curAssign,sizeof(int)*7*curR);} return; }
  int c=rlist[i];
  if(usedR[c]){ dfsR(i+1); return; }
  for(int k=plstart[c];k<plstart[c+1];k++){
    int p=plist[k]; int ok=1;
    for(int j=0;j<7;j++){int cc=pcells[p*7+j]; if(stamp[cc]!=curstamp||usedR[cc]){ok=0;break;}}
    if(!ok)continue;
    for(int j=0;j<7;j++)usedR[pcells[p*7+j]]=1;
    for(int j=0;j<7;j++)curAssign[curR][j]=pcells[p*7+j];
    curR++; freeR-=7;
    dfsR(i+1);
    curR--; freeR+=7;
    for(int j=0;j<7;j++)usedR[pcells[p*7+j]]=0;
    if(nodesR>nodeLim) return;
  }
  usedR[c]=1; freeR--; dfsR(i+1); freeR++; usedR[c]=0;
}
void greedyR(void){
  int n=nr;
  for(int i=0;i<n;i++)usedR[rlist[i]]=0;
  int order[400]; memcpy(order,rlist,sizeof(int)*n);
  for(int i=n-1;i>0;i--){int j=rnd()%(i+1);int t=order[i];order[i]=order[j];order[j]=t;}
  int cnt=0;
  for(int t=0;t<n;t++){
    int c=order[t]; if(usedR[c])continue;
    int s=plstart[c],e=plstart[c+1]; int ch=-1,nt=0;
    for(int k=s;k<e;k++){int p=plist[k];int ok=1;
      for(int j=0;j<7;j++){int cc=pcells[p*7+j]; if(stamp[cc]!=curstamp||usedR[cc]){ok=0;break;}}
      if(ok){nt++; if((rnd()%nt)==0)ch=p;}}
    if(ch<0)continue;
    for(int j=0;j<7;j++)usedR[pcells[ch*7+j]]=1;
    for(int j=0;j<7;j++)curAssign[cnt][j]=pcells[ch*7+j];
    cnt++;
  }
  if(cnt>bestR){bestR=cnt;memcpy(bestAssign,curAssign,sizeof(int)*7*cnt);}
  for(int i=0;i<n;i++)usedR[rlist[i]]=0;
}
int bestGlobalN=0; int bestGlobalPcs[MAXP][7];
void saveBest(void){
  FILE*f=fopen("/work/solution.txt","w");
  for(int i=0;i<bestGlobalN;i++){for(int j=0;j<7;j++)fprintf(f,"%d %d ",bestGlobalPcs[i][j]%W,bestGlobalPcs[i][j]/W);fprintf(f,"\n");}
  fclose(f);
}
int countPieces(void){int n=0;for(int c=0;c<NC;c++)if(occ[c]>=0&&piececell[occ[c]][0]==c)n++;return n;}
void addPiece(int *cells,int *slot){
  int s; if(nfree>0) s=freeslot[--nfree]; else s=nslots++;
  memcpy(piececell[s],cells,sizeof(int)*7);
  for(int j=0;j<7;j++)occ[cells[j]]=s;
  *slot=s;
}
int holesArr[NC];
int doMove(int winK,long long lim){
  int nh=0; for(int c=0;c<NC;c++)if(occ[c]<0)holesArr[nh++]=c;
  if(nh==0)return 0;
  int h=holesArr[rnd()%nh];
  int hx=h%W,hy=h/W;
  int x0=hx-(int)(rnd()%winK), y0=hy-(int)(rnd()%winK);
  if(x0<0)x0=0; if(y0<0)y0=0;
  if(x0+winK>W)x0=W-winK; if(y0+winK>H)y0=H-winK;
  if(x0<0)x0=0; if(y0<0)y0=0;
  int rem[60]; int nrem=0;
  for(int y=y0;y<y0+winK&&y<H;y++)for(int x=x0;x<x0+winK&&x<W;x++){
    int c=y*W+x; if(occ[c]>=0){int pid=occ[c];int seen=0;for(int i=0;i<nrem;i++)if(rem[i]==pid){seen=1;break;}if(!seen)rem[nrem++]=pid;}
  }
  if(nrem==0)return 0;
  if(nrem>40)return 0;
  curstamp++; nr=0;
  /* holes inside window */
  for(int y=y0;y<y0+winK&&y<H;y++)for(int x=x0;x<x0+winK&&x<W;x++){
    int c=y*W+x; if(occ[c]<0 && stamp[c]!=curstamp){stamp[c]=curstamp;rlist[nr++]=c;}
  }
  for(int i=0;i<nrem;i++){int pid=rem[i];
    for(int j=0;j<7;j++){int c=piececell[pid][j]; if(occ[c]==pid)occ[c]=-1; if(stamp[c]!=curstamp){stamp[c]=curstamp;rlist[nr++]=c;}}}
  int oldN=nrem;
  freeR=nr; curR=0; bestR=-1;
  for(int t=0;t<4;t++) greedyR();
  nodesR=0; nodeLim=lim;
  for(int i=0;i<nr;i++)usedR[rlist[i]]=0;
  dfsR(0);
  if(bestR<0)bestR=0;
  if(bestR>=oldN){
    for(int i=0;i<nrem;i++)freeslot[nfree++]=rem[i];
    for(int i=0;i<bestR;i++){int s;addPiece(bestAssign[i],&s);}
    return bestR-oldN;
  } else {
    for(int i=0;i<nrem;i++){int pid=rem[i];for(int j=0;j<7;j++)occ[piececell[pid][j]]=pid;}
    return 0;
  }
}
int main(int argc,char**argv){
  build();genplacements();
  int secs=argc>1?atoi(argv[1]):30;
  int winK=argc>2?atoi(argv[2]):8;
  long long lim=argc>3?atoll(argv[3]):4000;
  rng=88172645463325252ULL;
  memset(occ,-1,sizeof(occ));
  FILE*f=fopen("/work/seedpcs.txt","r");
  int cnt=0;
  if(f){ if(fscanf(f,"%d",&cnt)!=1)cnt=0;
    for(int i=0;i<cnt;i++){for(int j=0;j<7;j++){int x,y;if(fscanf(f,"%d %d",&x,&y)!=2)break;piececell[i][j]=y*W+x;} }
    fclose(f);
    nslots=cnt;
    for(int i=0;i<cnt;i++)for(int j=0;j<7;j++)occ[piececell[i][j]]=i;
  }
  bestGlobalN=countPieces();memcpy(bestGlobalPcs,piececell,sizeof(int)*7*nslots);
  printf("seed pieces=%d\n",bestGlobalN);
  saveBest();
  time_t t0=time(NULL); long iters=0; long acc=0;
  while(time(NULL)-t0<secs){
    for(int k=0;k<500;k++){ int d=doMove(winK,lim); iters++; if(d>0)acc++; }
    int n=countPieces();
    if(n>bestGlobalN){
      bestGlobalN=n; memcpy(bestGlobalPcs,piececell,sizeof(int)*7*nslots);
      printf("iter=%ld pieces=%d holes=%d\n",iters,n,NC-7*n);fflush(stdout);
      saveBest();
    }
  }
  int n=countPieces();
  if(n>bestGlobalN){bestGlobalN=n;memcpy(bestGlobalPcs,piececell,sizeof(int)*7*nslots);saveBest();}
  printf("FINAL pieces=%d holes=%d iters=%ld gains=%ld best=%d\n",n,NC-7*n,iters,acc,bestGlobalN);
  return 0;
}
