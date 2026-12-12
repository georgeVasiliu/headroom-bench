#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define NC (N*N)
#define PIECEN 7

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rnd(int m){return (int)(xr()%(unsigned)m);}

static int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static int shapes[8][7][2]; static int nsh=0;

static void norm7(int c[7][2]){
  int mx=1000,my=1000;
  for(int i=0;i<7;i++){if(c[i][0]<mx)mx=c[i][0];if(c[i][1]<my)my=c[i][1];}
  for(int i=0;i<7;i++){c[i][0]-=mx;c[i][1]-=my;}
  // sort
  for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)
    if(c[j][0]<c[i][0]||(c[j][0]==c[i][0]&&c[j][1]<c[i][1])){
      int a=c[i][0],b=c[i][1];c[i][0]=c[j][0];c[i][1]=c[j][1];c[j][0]=a;c[j][1]=b;}
}
static int same7(int a[7][2],int b[7][2]){for(int i=0;i<7;i++)if(a[i][0]!=b[i][0]||a[i][1]!=b[i][1])return 0;return 1;}
static void addshape(int c[7][2]){
  int t[7][2]; memcpy(t,c,sizeof t); norm7(t);
  for(int i=0;i<nsh;i++) if(same7(shapes[i],t)) return;
  memcpy(shapes[nsh++],t,sizeof t);
}

static int NP=0;
static int pcells[20000][7];
static int pbox[20000][4];
static int start[NC+1], items[200000];

static unsigned char occ[NC], occB[NC];
static int owner[NC], ownerB[NC];
static int totalPieces=0;

static int cand[64];

static int fillwin(int x0,int y0,int w,int h){
  int placed=0;
  for(int y=y0;y<y0+h;y++)for(int x=x0;x<x0+w;x++){
    int c=y*N+x;
    if(occ[c]) continue;
    int cnt=0;
    for(int i=start[c];i<start[c+1];i++){
      int p=items[i];
      if(pbox[p][0]<x0||pbox[p][1]<y0||pbox[p][2]>=x0+w||pbox[p][3]>=y0+h) continue;
      int ok=1;
      for(int k=0;k<7;k++) if(occ[pcells[p][k]]){ok=0;break;}
      if(ok){ if(cnt<64) cand[cnt]=p; cnt++; }
    }
    if(cnt==0) continue;
    int p=cand[rnd(cnt<64?cnt:64)];
    for(int k=0;k<7;k++){occ[pcells[p][k]]=1;owner[pcells[p][k]]=p;}
    placed++;
  }
  return placed;
}

static int stamp[20000], stampv=0;
static int remlist[2000];

int main(int argc,char**argv){
  double tlimit = argc>1?atof(argv[1]):10.0;
  unsigned long long seed = argc>2?strtoull(argv[2],0,10):12345;
  const char*outf = argc>3?argv[3]:"best.txt";
  rs ^= seed*0x9E3779B97F4A7C15ULL; if(!rs)rs=12345;
  // generate shapes
  int cur[7][2]; memcpy(cur,base,sizeof cur);
  for(int r=0;r<4;r++){
    int nxt[7][2];
    for(int i=0;i<7;i++){nxt[i][0]=cur[i][1];nxt[i][1]=-cur[i][0];}
    memcpy(cur,nxt,sizeof cur);
    addshape(cur);
    int mir[7][2];
    for(int i=0;i<7;i++){mir[i][0]=-cur[i][0];mir[i][1]=cur[i][1];}
    addshape(mir);
  }
  // placements
  for(int s=0;s<nsh;s++){
    int w=0,h=0;
    for(int i=0;i<7;i++){if(shapes[s][i][0]+1>w)w=shapes[s][i][0]+1;if(shapes[s][i][1]+1>h)h=shapes[s][i][1]+1;}
    for(int ox=0;ox+w<=N;ox++)for(int oy=0;oy+h<=N;oy++){
      int mnx=99,mny=99,mxx=-1,mxy=-1;
      for(int i=0;i<7;i++){
        int x=ox+shapes[s][i][0],y=oy+shapes[s][i][1];
        pcells[NP][i]=y*N+x;
        if(x<mnx)mnx=x; if(x>mxx)mxx=x; if(y<mny)mny=y; if(y>mxy)mxy=y;
      }
      pbox[NP][0]=mnx;pbox[NP][1]=mny;pbox[NP][2]=mxx;pbox[NP][3]=mxy;
      NP++;
    }
  }
  // CSR
  int cntc[NC]; memset(cntc,0,sizeof cntc);
  for(int p=0;p<NP;p++)for(int k=0;k<7;k++)cntc[pcells[p][k]]++;
  start[0]=0; for(int c=0;c<NC;c++)start[c+1]=start[c]+cntc[c];
  int pos[NC]; memcpy(pos,start,sizeof(int)*NC);
  for(int p=0;p<NP;p++)for(int k=0;k<7;k++){int c=pcells[p][k];items[pos[c]++]=p;}
  memset(stamp,0,sizeof stamp);
  memset(occ,0,sizeof occ); memset(owner,0,sizeof owner);
  // initial greedy
  totalPieces=fillwin(0,0,N,N);
  int best=totalPieces;
  fprintf(stderr,"NP=%d init=%d\n",NP,totalPieces);
  // write initial
  clock_t t0=clock();
  long long iters=0;
  double tl=tlimit;
  while(1){
    if((iters&255)==0){
      double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
      if(el>tl) break;
    }
    iters++;
    int w=5+rnd(10), h=5+rnd(10);
    if(w>N)w=N; if(h>N)h=N;
    int x0=rnd(N-w+1), y0=rnd(N-h+1);
    memcpy(occB,occ,sizeof occ); memcpy(ownerB,owner,sizeof owner);
    // remove pieces intersecting window
    stampv++;
    int nrem=0;
    for(int y=y0;y<y0+h;y++)for(int x=x0;x<x0+w;x++){
      int c=y*N+x;
      if(!occ[c])continue;
      int p=owner[c];
      if(stamp[p]!=stampv){stamp[p]=stampv;remlist[nrem++]=p;}
    }
    for(int i=0;i<nrem;i++){int p=remlist[i];for(int k=0;k<7;k++)occ[pcells[p][k]]=0;}
    int placed=fillwin(x0,y0,w,h);
    if(placed>=nrem){
      totalPieces+=placed-nrem;
      if(totalPieces>best){
        best=totalPieces;
        // save
        FILE*f=fopen(outf,"w");
        int cnt=0;
        for(int y=0;y<N;y++)for(int x=0;x<N;x++){
          int c=y*N+x;
          if(occ[c]&&owner[c]>=0){ /* print if this is the first cell of piece */ }
        }
        // collect unique pieces
        stampv++;
        for(int c2=0;c2<NC;c2++){
          if(!occ[c2])continue;
          int p=owner[c2];
          if(stamp[p]==stampv)continue;
          stamp[p]=stampv;
          for(int k=0;k<7;k++){int cc=pcells[p][k];fprintf(f,"%d %d ",cc%N,cc/N);}
          fprintf(f,"\n"); cnt++;
        }
        fclose(f);
        fprintf(stderr,"iter %lld best=%d uncovered=%d\n",iters,best,NC-7*best);
      }
    } else {
      memcpy(occ,occB,sizeof occ); memcpy(owner,ownerB,sizeof owner);
    }
  }
  fprintf(stderr,"done iters=%lld best=%d\n",iters,best);
  return 0;
}
