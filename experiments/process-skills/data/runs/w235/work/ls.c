#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define MAXC 3000
#define MAXP 40000
#define MAXS 4000
int W,H,nc;
int PX[7]={0,0,0,0,1,2,2};
int PY[7]={0,1,2,3,1,0,1};
int ors[8][7][2]; int nors=0;
void addor(int pts[7][2]){
  int mx=99,my=99,i,j;
  for(i=0;i<7;i++){if(pts[i][0]<mx)mx=pts[i][0];if(pts[i][1]<my)my=pts[i][1];}
  int t[7][2];
  for(i=0;i<7;i++){t[i][0]=pts[i][0]-mx;t[i][1]=pts[i][1]-my;}
  int idx[7];for(i=0;i<7;i++)idx[i]=i;
  for(i=0;i<7;i++)for(j=i+1;j<7;j++)
    if(t[idx[j]][0]<t[idx[i]][0]||(t[idx[j]][0]==t[idx[i]][0]&&t[idx[j]][1]<t[idx[i]][1])){int tmp=idx[i];idx[i]=idx[j];idx[j]=tmp;}
  for(int k=0;k<nors;k++){
    int id2[7];for(i=0;i<7;i++)id2[i]=i;
    for(i=0;i<7;i++)for(j=i+1;j<7;j++)
      if(ors[k][id2[j]][0]<ors[k][id2[i]][0]||(ors[k][id2[j]][0]==ors[k][id2[i]][0]&&ors[k][id2[j]][1]<ors[k][id2[i]][1])){int tmp=id2[i];id2[i]=id2[j];id2[j]=tmp;}
    int same=1;
    for(i=0;i<7;i++) if(t[idx[i]][0]!=ors[k][id2[i]][0]||t[idx[i]][1]!=ors[k][id2[i]][1]){same=0;break;}
    if(same)return;
  }
  for(i=0;i<7;i++){ors[nors][i][0]=t[i][0];ors[nors][i][1]=t[i][1];}
  nors++;
}
int pcells[MAXP][7]; int pn=0;
int chead[MAXC], cnext[MAXP*7];
int cov[MAXC]; /* 0 free, else pieceid+1 */
int cur[MAXS]; int ncur=0;  /* current packing: placement indices */
int bestArr[MAXS]; int bestN=0;
unsigned long long rngs=88172645463325252ULL;
static inline unsigned long long xr(){rngs^=rngs<<13;rngs^=rngs>>7;rngs^=rngs<<17;return rngs;}
static inline int rnd(int n){return (int)(xr()%(unsigned)n);}
int avail(int p){for(int i=0;i<7;i++) if(cov[pcells[p][i]]) return 0;return 1;}
void placePiece(int p){for(int i=0;i<7;i++) cov[pcells[p][i]]=p+1;}
void unplacePiece(int p){for(int i=0;i<7;i++) cov[pcells[p][i]]=0;}
int cntAvail(int c){int n=0;for(int e=chead[c];e!=-1;e=cnext[e]) if(avail(e/7)) n++;return n;}
int win[64*64];
int inlist[MAXC]; int listv[MAXC];
void saveBest(const char*path){
  FILE*f=fopen(path,"w");
  for(int i=0;i<bestN;i++){int p=bestArr[i];for(int j=0;j<7;j++){int c=pcells[p][j];fprintf(f,"%d %d ",c%W,c/W);}fprintf(f,"\n");}
  fclose(f);
}
int main(int argc,char**argv){
  W=atoi(argv[1]);H=atoi(argv[2]);
  double tlimit=argc>3?atof(argv[3]):5.0;
  const char*init=argc>4?argv[4]:NULL;
  const char*outp=argc>5?argv[5]:"/work/best_ls.txt";
  if(argc>6) rngs=strtoull(argv[6],0,10);
  int winr=argc>7?atoi(argv[7]):7;
  nc=W*H;
  int base[7][2];
  for(int i=0;i<7;i++){base[i][0]=PX[i];base[i][1]=PY[i];}
  for(int r=0;r<4;r++){
    int t[7][2];
    for(int i=0;i<7;i++){t[i][0]=base[i][1];t[i][1]=-base[i][0];}
    memcpy(base,t,sizeof(t));
    addor(t);
    int m[7][2];
    for(int i=0;i<7;i++){m[i][0]=-t[i][0];m[i][1]=t[i][1];}
    addor(m);
  }
  for(int o=0;o<nors;o++){
    int mx=0,my=0;
    for(int i=0;i<7;i++){if(ors[o][i][0]>mx)mx=ors[o][i][0];if(ors[o][i][1]>my)my=ors[o][i][1];}
    for(int dx=0;dx+mx<W;dx++)for(int dy=0;dy+my<H;dy++){
      int ok=1;
      for(int i=0;i<7;i++){
        int x=dx+ors[o][i][0],y=dy+ors[o][i][1];
        if(x<0||x>=W||y<0||y>=H){ok=0;break;}
        pcells[pn][i]=y*W+x;
      }
      if(!ok)continue;
      pn++;
    }
  }
  for(int i=0;i<nc;i++)chead[i]=-1;
  for(int p=pn-1;p>=0;p--)for(int i=0;i<7;i++){int c=pcells[p][i];cnext[p*7+i]=chead[c];chead[c]=p*7+i;}
  memset(cov,0,sizeof(int)*nc);
  /* load initial */
  if(init){
    FILE*f=fopen(init,"r");
    if(f){
      int v[14];
      while(1){
        int k=0;
        while(k<14){int r=fscanf(f,"%d",&v[k]); if(r!=1)break; k++;}
        if(k<14)break;
        int cells[7];
        for(int i=0;i<7;i++) cells[i]=v[2*i+1]*W+v[2*i];
        /* find placement matching */
        int found=-1;
        for(int e=chead[cells[0]];e!=-1;e=cnext[e]){
          int p=e/7,ok=1;
          for(int i=0;i<7;i++){int hit=0;for(int j=0;j<7;j++) if(pcells[p][j]==cells[i]){hit=1;break;} if(!hit){ok=0;break;}}
          if(ok){found=p;break;}
        }
        if(found<0){fprintf(stderr,"bad init piece\n");exit(1);}
        placePiece(found); cur[ncur++]=found;
      }
      fclose(f);
    }
  }
  bestN=ncur; memcpy(bestArr,cur,sizeof(int)*ncur);
  fprintf(stderr,"init %d\n",ncur);
  double t0=(double)clock()/CLOCKS_PER_SEC;
  long long iters=0;
  while(1){
    iters++;
    if((iters&255)==0){ double el=(double)clock()/CLOCKS_PER_SEC-t0; if(el>tlimit)break;
      if((iters&65535)==0) fprintf(stderr,"it=%lld best=%d el=%.1f\n",iters,bestN,el); }
    /* choose random window */
    int wx=rnd(W), wy=rnd(H);
    int x0=wx-winr, x1=wx+winr, y0=wy-winr, y1=wy+winr;
    if(x0<0)x0=0; if(y0<0)y0=0; if(x1>=W)x1=W-1; if(y1>=H)y1=H-1;
    /* collect pieces intersecting window */
    int remIdx[512]; int nrem=0;
    for(int i=0;i<ncur;i++){
      int p=cur[i];
      for(int j=0;j<7;j++){
        int c=pcells[p][j]; int x=c%W,y=c/W;
        if(x>=x0&&x<=x1&&y>=y0&&y<=y1){remIdx[nrem++]=i;break;}
      }
      if(nrem>=500)break;
    }
    if(nrem==0) continue;
    /* save and remove them */
    int remPieces[512];
    for(int i=0;i<nrem;i++) remPieces[i]=cur[remIdx[i]];
    for(int i=0;i<nrem;i++) unplacePiece(remPieces[i]);
    int w=0;
    for(int i=0;i<ncur;i++){
      int keep=1;
      for(int j=0;j<nrem;j++) if(remIdx[j]==i){keep=0;break;}
      if(keep) cur[w++]=cur[i];
    }
    ncur=w;
    int base_n=ncur;
    /* greedy refill within window (pieces may extend outside window if free) */
    while(1){
      int bestc=-1,bestv=1<<30; int ties[256]; int nt=0;
      for(int y=y0;y<=y1;y++)for(int x=x0;x<=x1;x++){
        int c=y*W+x;
        if(cov[c])continue;
        int v=cntAvail(c);
        if(v==0)continue;
        if(v<bestv){bestv=v;bestc=c;nt=0;ties[nt++]=c;}
        else if(v==bestv&&nt<256)ties[nt++]=c;
      }
      if(bestc<0)break;
      int c=ties[rnd(nt)];
      int cand[64];int ncan=0;
      for(int e=chead[c];e!=-1;e=cnext[e]){int p=e/7;if(avail(p)&&ncan<64)cand[ncan++]=p;}
      int p=cand[rnd(ncan)];
      placePiece(p); cur[ncur++]=p;
    }
    int newn=ncur;
    int accept = (newn>=base_n) || (rnd(1000)<15);
    if(accept){
      if(newn>bestN){bestN=newn;memcpy(bestArr,cur,sizeof(int)*newn);saveBest(outp);
        fprintf(stderr,"BEST %d el=%.1f\n",bestN,(double)clock()/CLOCKS_PER_SEC-t0);}
    } else {
      for(int i=ncur-1;i>=base_n;i--) unplacePiece(cur[i]);
      ncur=base_n;
      for(int i=0;i<nrem;i++){placePiece(remPieces[i]); cur[ncur++]=remPieces[i];}
    }
  }
  saveBest(outp);
  fprintf(stderr,"final best=%d iters=%lld\n",bestN,iters);
  return 0;
}
