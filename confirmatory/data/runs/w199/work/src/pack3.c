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
static inline int rnd(int m){return (int)(xr()%(unsigned)m);}

static int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static int shapes[8][7][2]; static int nsh=0;
static void norm7(int c[7][2]){
  int mx=1000,my=1000;
  for(int i=0;i<7;i++){if(c[i][0]<mx)mx=c[i][0];if(c[i][1]<my)my=c[i][1];}
  for(int i=0;i<7;i++){c[i][0]-=mx;c[i][1]-=my;}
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
static int pcells[17000][7];
static int pbox[17000][4];
static int start[NC+1], items[130000];

static unsigned char occ[NC], occB[NC];
static int owner[NC], ownerB[NC];
static int nplaced=0;
static int dead[NC]; static int deadstamp[NC]; static int dsv=0;
static int cnt[NC];
static int freelist[6000]; static int fstamp[NC]; static int fsv=0;
static int plist[NC]; static int npl=0;

static int feasCount(int c){
  int n=0;
  for(int i=start[c];i<start[c+1];i++){
    int p=items[i]; int ok=1;
    for(int k=0;k<7;k++) if(occ[pcells[p][k]]){ok=0;break;}
    if(ok)n++;
  }
  return n;
}
static int qseen[17000],qsv=0;
static void decCounts(int p){
  qsv++;
  for(int k=0;k<7;k++){
    int d=pcells[p][k];
    for(int i=start[d];i<start[d+1];i++){
      int q=items[i];
      if(qseen[q]==qsv) continue;
      qseen[q]=qsv;
      for(int j=0;j<7;j++){int e=pcells[q][j]; if(fstamp[e]==fsv && !occ[e] && dead[e]!=dsv) cnt[e]--;}
    }
  }
}
static int fillLocal(int *cells,int n){
  for(int i=0;i<n;i++){
    int c=cells[i];
    if(occ[c]) continue;
    cnt[c]=feasCount(c);
  }
  int placed=0;
  while(1){
    int bc=-1,bv=1<<28;
    for(int i=0;i<n;i++){
      int c=cells[i];
      if(occ[c]) continue;
      if(dead[c]==dsv) continue;
      if(cnt[c]<bv){bv=cnt[c];bc=c; if(bv==0)break;}
    }
    if(bc<0) break;
    if(bv==0){ dead[bc]=dsv; continue; }
    int cand[80]; int cc=0;
    for(int i=start[bc];i<start[bc+1];i++){
      int p=items[i]; int ok=1;
      for(int k=0;k<7;k++) if(occ[pcells[p][k]]){ok=0;break;}
      if(ok){ if(cc<80) cand[cc]=p; cc++; }
    }
    if(cc==0){ dead[bc]=dsv; continue; }
    int p=cand[rnd(cc<80?cc:80)];
    for(int k=0;k<7;k++){occ[pcells[p][k]]=1;owner[pcells[p][k]]=p;}
    decCounts(p);
    placed++;
  }
  return placed;
}

static int *sol;
static int soln=0;

static void saveSol(const char*fn,int *occp){
  FILE*f=fopen(fn,"w");
  int st[17000]; memset(st,0,sizeof st);
  int cnt2=0;
  for(int c=0;c<NC;c++){
    if(!occ[c]) continue;
    int p=owner[c];
    if(st[p])continue; st[p]=1;
    for(int k=0;k<7;k++){int cc=pcells[p][k];fprintf(f,"%d %d ",cc%N,cc/N);}
    fprintf(f,"\n"); cnt2++;
  }
  fclose(f);
}

int main(int argc,char**argv){
  double tl=argc>1?atof(argv[1]):10.0;
  unsigned long long seed=argc>2?strtoull(argv[2],0,10):1;
  const char*outf=argc>3?argv[3]:"best2.txt";
  rs^=seed*0x9E3779B97F4A7C15ULL; if(!rs)rs=999;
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
  for(int s=0;s<nsh;s++){
    int w=0,h=0;
    for(int i=0;i<7;i++){if(shapes[s][i][0]+1>w)w=shapes[s][i][0]+1;if(shapes[s][i][1]+1>h)h=shapes[s][i][1]+1;}
    for(int ox=0;ox+w<=N;ox++)for(int oy=0;oy+h<=N;oy++){
      int mnx=99,mny=99,mxx=-1,mxy=-1;
      for(int i=0;i<7;i++){
        int x=ox+shapes[s][i][0],y=oy+shapes[s][i][1];
        pcells[NP][i]=y*N+x;
        if(x<mnx)mnx=x;if(x>mxx)mxx=x;if(y<mny)mny=y;if(y>mxy)mxy=y;
      }
      pbox[NP][0]=mnx;pbox[NP][1]=mny;pbox[NP][2]=mxx;pbox[NP][3]=mxy;
      NP++;
    }
  }
  int cntc[NC]; memset(cntc,0,sizeof cntc);
  for(int p=0;p<NP;p++)for(int k=0;k<7;k++)cntc[pcells[p][k]]++;
  start[0]=0; for(int c=0;c<NC;c++)start[c+1]=start[c]+cntc[c];
  int pos[NC]; memcpy(pos,start,sizeof(int)*NC);
  for(int p=0;p<NP;p++)for(int k=0;k<7;k++){int c=pcells[p][k];items[pos[c]++]=p;}
  memset(occ,0,sizeof occ); memset(owner,0,sizeof owner);
  memset(deadstamp,0,sizeof deadstamp); memset(fstamp,0,sizeof fstamp);
  // initial: full-board greedy
  fsv++; for(int c=0;c<NC;c++){freelist[c]=c;fstamp[c]=fsv;}
  dsv++;
  nplaced=fillLocal(freelist,NC);
  int best=nplaced;
  fprintf(stderr,"NP=%d init pieces=%d uncovered=%d\n",NP,best,NC-7*best);
  saveSol(outf,0);
  clock_t t0=clock();
  long long it=0, sinceImp=0;
  int rem[4000];
  while(1){
    if((it&63)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>tl) break;
    it++;
    int w=6+rnd(11),h=6+rnd(11);
    if(w>N)w=N; if(h>N)h=N;
    int x0=rnd(N-w+1),y0=rnd(N-h+1);
    memcpy(occB,occ,sizeof occ); memcpy(ownerB,owner,sizeof owner);
    int nrem=0;
    fsv++;
    // collect free cells in window
    for(int y=y0;y<y0+h;y++)for(int x=x0;x<x0+w;x++){
      int c=y*N+x;
      if(occ[c]){ int p=owner[c]; if(fstamp[p]!=-1){ } }
    }
    // use separate stamp for pieces
    static int pstamp[17000]; static int psv=0; psv++;
    for(int y=y0;y<y0+h;y++)for(int x=x0;x<x0+w;x++){
      int c=y*N+x;
      if(occ[c]){int p=owner[c]; if(pstamp[p]!=psv){pstamp[p]=psv;rem[nrem++]=p;}}
    }
    // free them
    for(int i=0;i<nrem;i++){int p=rem[i];for(int k=0;k<7;k++){int c=pcells[p][k];occ[c]=0;}}
    // build free list: cells of removed pieces + uncovered cells in window
    int nf=0;
    dsv++;
    for(int i=0;i<nrem;i++){int p=rem[i];for(int k=0;k<7;k++){int c=pcells[p][k]; if(fstamp[c]!=fsv){fstamp[c]=fsv;freelist[nf++]=c;}}}
    for(int y=y0;y<y0+h;y++)for(int x=x0;x<x0+w;x++){
      int c=y*N+x; if(!occ[c]&&fstamp[c]!=fsv){fstamp[c]=fsv;freelist[nf++]=c;}
    }
    int placed=fillLocal(freelist,nf);
    if(placed>=nrem){
      nplaced+=placed-nrem;
      if(nplaced>best){
        best=nplaced; sinceImp=0;
        saveSol(outf,0);
        fprintf(stderr,"it %lld best=%d unc=%d\n",it,best,NC-7*best);
      } else sinceImp++;
    } else {
      memcpy(occ,occB,sizeof occ); memcpy(owner,ownerB,sizeof owner);
      sinceImp++;
    }
    if(sinceImp>20000){
      // kick: random big window
      sinceImp=0;
      memcpy(occB,occ,sizeof occ); memcpy(ownerB,owner,sizeof owner);
      int w2=20+rnd(20),h2=20+rnd(20); if(w2>N)w2=N;if(h2>N)h2=N;
      int X=rnd(N-w2+1),Y=rnd(N-h2+1);
      int nrem2=0; psv++;
      for(int y=Y;y<Y+h2;y++)for(int x=X;x<X+w2;x++){int c=y*N+x;if(occ[c]){int p=owner[c];if(pstamp[p]!=psv){pstamp[p]=psv;rem[nrem2++]=p;}}}
      for(int i=0;i<nrem2;i++){int p=rem[i];for(int k=0;k<7;k++)occ[pcells[p][k]]=0;}
      int nf2=0; fsv++;
      for(int i=0;i<nrem2;i++){int p=rem[i];for(int k=0;k<7;k++){int c=pcells[p][k];if(fstamp[c]!=fsv){fstamp[c]=fsv;freelist[nf2++]=c;}}}
      for(int y=Y;y<Y+h2;y++)for(int x=X;x<X+w2;x++){int c=y*N+x;if(!occ[c]&&fstamp[c]!=fsv){fstamp[c]=fsv;freelist[nf2++]=c;}}
      int pl2=fillLocal(freelist,nf2);
      if(pl2>=nrem2){ nplaced+=pl2-nrem2; if(nplaced>best){best=nplaced;saveSol(outf,0);fprintf(stderr,"KICK it %lld best=%d\n",it,best);} }
      else {memcpy(occ,occB,sizeof occ);memcpy(owner,ownerB,sizeof owner);}
    }
  }
  fprintf(stderr,"done it=%lld best=%d unc=%d\n",it,best,NC-7*best);
  saveSol(outf,0);
  return 0;
}
