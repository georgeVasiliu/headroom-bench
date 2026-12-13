#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#ifndef NVAL
#define N 47
#else
#define N NVAL
#endif
#define NC (N*N)
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rnd(int m){return m<=0?0:(int)(xr()%(unsigned)m);}
static int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static int shapes[8][7][2]; static int nsh=0;
static void norm7(int c[7][2]){int mx=1000,my=1000;for(int i=0;i<7;i++){if(c[i][0]<mx)mx=c[i][0];if(c[i][1]<my)my=c[i][1];}
 for(int i=0;i<7;i++){c[i][0]-=mx;c[i][1]-=my;}
 for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)if(c[j][0]<c[i][0]||(c[j][0]==c[i][0]&&c[j][1]<c[i][1])){int a=c[i][0],b=c[i][1];c[i][0]=c[j][0];c[i][1]=c[j][1];c[j][0]=a;c[j][1]=b;}}
static int same7(int a[7][2],int b[7][2]){for(int i=0;i<7;i++)if(a[i][0]!=b[i][0]||a[i][1]!=b[i][1])return 0;return 1;}
static void addshape(int c[7][2]){int t[7][2];memcpy(t,c,sizeof t);norm7(t);for(int i=0;i<nsh;i++)if(same7(shapes[i],t))return;memcpy(shapes[nsh++],t,sizeof t);}
static int NP=0;
static int pcells[17000][7];
static int start[NC+1], items[130000];
static unsigned char occ[NC], occB[NC];
static int owner[NC], ownerB[NC];
static int nplaced=0;
static int dead[NC], dsv=0;
static int fstamp[NC], fsv=0;
static int freelist[6000];
static int qseen[17000], qsv=0;
// exact local fill
static int nodeLimit=20000, nodes=0;
static int curSol[600], bestSol[600], bestN=0, curN=0;
static int freeCnt=0;
static int localCells[6000], nLocal=0;
static int chooseCell(int *pbc){
  int bc=-1,bv=1<<28,free=0;
  for(int i=0;i<nLocal;i++){
    int c=localCells[i];
    if(occ[c]||dead[c]==dsv)continue;
    free++;
    int k=0;
    for(int t=start[c];t<start[c+1];t++){
      int p=items[t];int ok=1;
      for(int j=0;j<7;j++) if(occ[pcells[p][j]]){ok=0;break;}
      if(ok)k++;
    }
    if(k<bv){bv=k;bc=c;if(k==0)break;}
  }
  *pbc=bc; return free;
}
static void dfsFill(int placed){
  nodes++;
  if(nodes>nodeLimit) return;
  int bc;
  int free=chooseCell(&bc);
  if(bc<0){ if(placed>bestN){bestN=placed;memcpy(bestSol,curSol,sizeof(int)*placed);} return;}
  if(placed+(free)/7<=bestN) return;
  if(free==0) return;
  int bv=0;
  for(int t=start[bc];t<start[bc+1];t++){
    int p=items[t];int ok=1;
    for(int j=0;j<7;j++) if(occ[pcells[p][j]]){ok=0;break;}
    if(ok)bv++;
  }
  if(bv==0){ dead[bc]=dsv; dfsFill(placed); dead[bc]=0; return; }
  int cand[80],cc=0;
  for(int t=start[bc];t<start[bc+1];t++){
    int p=items[t];int ok=1;
    for(int j=0;j<7;j++) if(occ[pcells[p][j]]){ok=0;break;}
    if(ok&&cc<80)cand[cc++]=p;
  }
  for(int i=cc-1;i>0;i--){int j=rnd(i+1);int t=cand[i];cand[i]=cand[j];cand[j]=t;}
  for(int i=0;i<cc;i++){
    int p=cand[i];
    for(int j=0;j<7;j++)occ[pcells[p][j]]=1;
    curSol[curN++]=p;
    dfsFill(placed+1);
    curN--;
    for(int j=0;j<7;j++)occ[pcells[p][j]]=0;
    if(nodes>nodeLimit)return;
  }
  dead[bc]=dsv; dfsFill(placed); dead[bc]=0;
}
static void saveSol(const char*fn){
  FILE*f=fopen(fn,"w");
  static int st[17000]; memset(st,0,sizeof st);
  for(int c=0;c<NC;c++){
    if(!occ[c])continue;
    int p=owner[c]; if(st[p])continue; st[p]=1;
    for(int k=0;k<7;k++){int cc=pcells[p][k];fprintf(f,"%d %d ",cc%N,cc/N);}
    fprintf(f,"\n");
  }
  fclose(f);
}
static int pstamp[17000], psv=0;
int main(int argc,char**argv){
  double tl=argc>1?atof(argv[1]):10.0;
  unsigned long long seed=argc>2?strtoull(argv[2],0,10):1;
  const char*outf=argc>3?argv[3]:"best4.txt";
  const char*inf=argc>4?argv[4]:"";
  rs^=seed*0x9E3779B97F4A7C15ULL; if(!rs)rs=999;
  int cur[7][2];memcpy(cur,base,sizeof cur);
  for(int r=0;r<4;r++){int nxt[7][2];for(int i=0;i<7;i++){nxt[i][0]=cur[i][1];nxt[i][1]=-cur[i][0];}memcpy(cur,nxt,sizeof cur);addshape(cur);
   int mir[7][2];for(int i=0;i<7;i++){mir[i][0]=-cur[i][0];mir[i][1]=cur[i][1];}addshape(mir);}
  for(int s=0;s<nsh;s++){int w=0,h=0;for(int i=0;i<7;i++){if(shapes[s][i][0]+1>w)w=shapes[s][i][0]+1;if(shapes[s][i][1]+1>h)h=shapes[s][i][1]+1;}
   for(int ox=0;ox+w<=N;ox++)for(int oy=0;oy+h<=N;oy++){
     for(int i=0;i<7;i++)pcells[NP][i]=(oy+shapes[s][i][1])*N+ox+shapes[s][i][0];
     NP++;}}
  int cntc[NC];memset(cntc,0,sizeof cntc);
  for(int p=0;p<NP;p++)for(int k=0;k<7;k++)cntc[pcells[p][k]]++;
  start[0]=0;for(int c=0;c<NC;c++)start[c+1]=start[c]+cntc[c];
  int pos[NC];memcpy(pos,start,sizeof(int)*NC);
  for(int p=0;p<NP;p++)for(int k=0;k<7;k++){int c=pcells[p][k];items[pos[c]++]=p;}
  memset(occ,0,sizeof occ);memset(owner,0,sizeof owner);
  // build lookup: cellset -> placement id
  static int cellhash[1<<16]; memset(cellhash,0,sizeof cellhash);
  for(int p=0;p<NP;p++){
    unsigned h=0;
    for(int k=0;k<7;k++){int c=pcells[p][k]; h=h*2654435761u+(unsigned)c;}
    h&=(1<<16)-1;
    while(cellhash[h]) h=(h+1)&((1<<16)-1);
    cellhash[h]=p+1;
  }
  int init=0;
  if(inf[0]){
    FILE*f=fopen(inf,"r");
    int v[14];
    while(1){
      int got=0;
      for(int i=0;i<14;i++){ if(fscanf(f,"%d",&v[i])!=1){got=0;break;} got=1;}
      if(!got)break;
      int cells[7];
      for(int i=0;i<7;i++)cells[i]=v[2*i+1]*N+v[2*i];
      // find placement
      int mn=cells[0]; for(int i=1;i<7;i++)if(cells[i]<mn)mn=cells[i];
      int found=-1;
      // brute via bycell
      for(int t=start[mn];t<start[mn+1];t++){
        int p=items[t];int ok=1;
        for(int j=0;j<7;j++){int a=pcells[p][j];int have=0;for(int q=0;q<7;q++)if(cells[q]==a){have=1;break;}if(!have){ok=0;break;}}
        if(ok){found=p;break;}
      }
      if(found<0){fprintf(stderr,"bad piece\n");continue;}
      for(int j=0;j<7;j++){occ[pcells[found][j]]=1;owner[pcells[found][j]]=found;}
      init++;
    }
    fclose(f);
  } else {
    // greedy init
    fsv++; dsv++;
    for(int c=0;c<NC;c++){freelist[c]=c;}
    nLocal=NC; for(int c=0;c<NC;c++)localCells[c]=c;
    nodeLimit=2000000; nodes=0; bestN=0; curN=0;
    dfsFill(0);
    for(int i=0;i<bestN;i++){int p=bestSol[i];for(int k=0;k<7;k++){occ[pcells[p][k]]=1;owner[pcells[p][k]]=p;}}
    init=bestN;
  }
  nplaced=init;
  int best=nplaced;
  fprintf(stderr,"init=%d unc=%d\n",best,NC-7*best);
  saveSol(outf);
  clock_t t0=clock();
  long long it=0;
  int rem[4000];
  int minw=6,maxw=16;
  while(1){
    if((it&31)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>tl)break;
    it++;
    int w=minw+rnd(maxw-minw+1),h=minw+rnd(maxw-minw+1);
    if(w>N)w=N;if(h>N)h=N;
    int x0=rnd(N-w+1),y0=rnd(N-h+1);
    memcpy(occB,occ,sizeof occ);memcpy(ownerB,owner,sizeof owner);
    int nrem=0; psv++;
    for(int y=y0;y<y0+h;y++)for(int x=x0;x<x0+w;x++){int c=y*N+x;if(occ[c]){int p=owner[c];if(pstamp[p]!=psv){pstamp[p]=psv;rem[nrem++]=p;}}}
    for(int i=0;i<nrem;i++){int p=rem[i];for(int k=0;k<7;k++)occ[pcells[p][k]]=0;}
    int nf=0; fsv++;
    for(int i=0;i<nrem;i++){int p=rem[i];for(int k=0;k<7;k++){int c=pcells[p][k];if(fstamp[c]!=fsv){fstamp[c]=fsv;freelist[nf++]=c;}}}
    for(int y=y0;y<y0+h;y++)for(int x=x0;x<x0+w;x++){int c=y*N+x;if(!occ[c]&&fstamp[c]!=fsv){fstamp[c]=fsv;freelist[nf++]=c;}}
    for(int i=0;i<nf;i++)localCells[i]=freelist[i];
    nLocal=nf; dsv++; nodes=0; bestN=0; curN=0;
    nodeLimit=3000+rnd(8000);
    dfsFill(0);
    if(bestN>=nrem){
      for(int i=0;i<bestN;i++){int p=bestSol[i];for(int k=0;k<7;k++){occ[pcells[p][k]]=1;owner[pcells[p][k]]=p;}}
      nplaced+=bestN-nrem;
      if(nplaced>best){best=nplaced;saveSol(outf);fprintf(stderr,"it %lld best=%d unc=%d\n",it,best,NC-7*best);}
    } else {
      memcpy(occ,occB,sizeof occ);memcpy(owner,ownerB,sizeof owner);
    }
  }
  fprintf(stderr,"done it=%lld best=%d unc=%d\n",it,best,NC-7*best);
  saveSol(outf);
  return 0;
}
